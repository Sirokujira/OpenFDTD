# -*- coding: utf-8 -*-
"""
gpu_emu_check.py : GPU 版 (sol_cuda/) を代用層 (cuda_emu.py) で走らせ、CPU 版と比べる (CI 用)

使い方 : python python/tests/gpu_emu_check.py <作業ディレクトリ>

全機能を入れた小さい入力 (座標は、最も近い格子点が 1 つに決まる値にする) を、給電 / 平面波、Mur / PML / 周期境界、ベクトル化、倍精度、
2 プロセス (x, y, z の分割) の組み合わせで解く。合格の条件:
  - ofd.npz のすべての配列 (時間波形と電磁界) が、同じ条件の CPU 版と一致する
  - 番地を逆順に回しても結果が変わらない
  - sol_cuda/ のすべてのカーネルが 1 回以上起動されている (足したカーネルの試験漏れを防ぐ)
"""

import concurrent.futures
import os
import re
import shutil
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PYDIR = os.path.dirname(HERE)

INPUT = '''OpenFDTD 4 2
title = gpu emulation
xmesh = -0.04 6 -0.01 5 0.01 5 0.04
ymesh = -0.04 5 -0.01 4 0.01 6 0.04
zmesh = -0.04 5 -0.01 6 0.01 4 0.04
material = 1 2.5 0.05 1 0
material = 2 2 0 2e10 1e10
geometry = 2 1 0.01 0.03 -0.03 0.03 -0.03 0.03
geometry = 3 1 -0.03 -0.01 -0.03 0.03 -0.03 -0.01
geometry = 1 1 -0.01 -0.01 -0.01 -0.01 -0.03 0.03
load = X 0 0 0.018 L 1e-9
load = Y 0 0.002 0.018 L 2e-9
load = Z 0.001 0.02 0.002 L 3e-9
load = Z 0.021 0 0.002 R 50
point = X 0.014 0 0 +X
point = Y 0.001 0.013 0 +Y
point = Z 0.001 0 0.014 +Z
frequency1 = 2e9 3e9 2
frequency2 = 2e9 3e9 1
solver = 120 20 1e-9
'''
FEED = '''feed = Z -0.01 -0.01 0.002 1 0 50
feed = X -0.013 0.02 0 1 1e-11 50
feed = Y 0.021 -0.014 0 1 0 50
rfeed = 10
'''
WAVE = 'planewave = 60 30 1\n'
PML = 'abc = 1 4 2 1e-5\n'
# y の端に置いた給電点・負荷・観測点
EDGE = '''feed = Z -0.021 0.04 0.001 1 0 50
load = Z 0.021 -0.04 -0.011 R 20
load = X 0.021 0.04 0.011 L 1e-9
point = X 0.013 0.04 0.011
'''
# C 版との比較 (compare_c.py) だけで使う入力 : H 偏波、C / R の負荷の各方向、薄い円柱、dt と Tw の指定
MISC = '''planewave = 70 200 2
geometry = 1 11 -0.022 -0.022 -0.02 0.02 -0.02 0.02
geometry = 1 12 -0.02 0.02 0.021 0.021 -0.02 0.02
geometry = 3 13 -0.02 0.02 -0.02 0.02 0.031 0.031
geometry = 1 2 0.02 0.02 0.001 0.02 -0.02 0.03
load = X 0.001 0 0.018 C 1e-12
load = Y 0 0.013 0.018 C 2e-12
load = Z 0.001 0 0.022 C 1e-13
load = X 0.014 0.011 0 R 100
load = Y -0.022 -0.013 0 R 20
abc = 1 5 3 1e-6
timestep = 5e-12
pulsewidth = 3e-10
'''

# 名前 : (入力, ofd.py の引数, プロセス数, 代用層の引数)
CASES = {
    'feed_mur':         (FEED, [], 1, []),
    'feed_pml_vector':  (FEED + PML, ['-vector'], 1, ['-reverse']),
    'wave_pml':         (WAVE + PML, [], 1, ['-reverse']),
    'wave_mur_vector':  (WAVE, ['-vector'], 1, []),
    'feed_pbc_double':  (FEED + 'pbc = 1 1 1\n', ['-double'], 1, []),
    'wave_mpi_x':       (WAVE + PML, ['-p', '2', '1', '1'], 2, []),
    'feed_mpi_x_pbc':   (FEED + 'pbc = 1 0 0\n', ['-p', '2', '1', '1'], 2, []),
    'feed_mpi_y_pbc':   (FEED + EDGE + 'pbc = 0 1 0\n', ['-p', '1', '2', '1'], 2, []),
    'feed_mpi_z_pbc':   (FEED + 'pbc = 0 0 1\n', ['-p', '1', '1', '2'], 2, []),
}
TOL = {'-single': 1e-5, '-double': 1e-10}


def all_kernels():
    names = set()
    for f in os.listdir(os.path.join(PYDIR, 'sol_cuda')):
        if f.endswith('.py'):
            with open(os.path.join(PYDIR, 'sol_cuda', f), encoding='utf-8') as fp:
                src = fp.read()
            for deco, name in re.findall(r'^@cuda\.jit(\(.*\))?\s*\n+def (\w+)', src, re.M):
                if 'device=True' not in deco:
                    names.add('sol_cuda.%s.%s' % (f[:-3], name))
    return names


def h_nodes(d, idir):
    """cHx / cHy / cHz (idir = 0/1/2) のうち計算領域の節点。CPU 版は後処理で使わない
    外側の 1 層 (法線方向の両端) も積算し、PML ではそこが 0 でないので比較から外す"""
    ni, nj, nk, n0, nn = (int(d['arr_%d' % i]) for i in range(5, 10))
    r = [np.arange(-1, len(d['arr_%d' % (10 + a)])) for a in range(3)]
    r[idir] = r[idir][1:]
    r = [x if a == idir else x[:-1] for a, x in enumerate(r)]
    n = (ni * r[0][:, None, None] + nj * r[1][:, None] + nk * r[2] + n0).ravel()
    return (n + nn * np.arange(d['arr_14'].size)[:, None]).ravel()


def compare(file1, file2):
    """全配列の最大の差 (配列ごとの最大値を基準)"""
    d1, d2 = np.load(file1, allow_pickle=True), np.load(file2, allow_pickle=True)
    if sorted(d1.files) != sorted(d2.files):
        return float('inf'), 'different arrays'
    worst, nonzero = (0, ''), 0
    for key in d1.files:
        a, b = d1[key], d2[key]
        if a.shape != b.shape:
            return float('inf'), key
        if key in ('arr_18', 'arr_19', 'arr_20') and a.size:
            n = h_nodes(d1, int(key[-2:]) - 18)
            a, b = a[n], b[n]
        if a.dtype.kind in 'iu' and not np.array_equal(a, b):   # 反復回数、時間ステップ
            return float('inf'), key
        if a.dtype.kind in 'fc' and a.size:
            scale = np.abs(a).max()
            nonzero += scale > 0
            diff = np.abs(a - b).max() / max(scale, 1e-30)
            worst = max(worst, (diff if np.isfinite(diff) else float('inf'), key))
    return worst if nonzero else (float('inf'), 'all zero')


def run(name, gpu, work):
    text, opt, nproc, emu = CASES[name]
    d = os.path.join(work, name, 'gpu' if gpu else 'cpu')
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    with open(os.path.join(d, 'in.ofd'), 'w', encoding='utf-8') as fp:
        fp.write(INPUT + text + 'end\n')
    cmd = [sys.executable] + ([os.path.join(HERE, 'cuda_emu.py')] + emu + ['-gpu'] if gpu
                              else [os.path.join(PYDIR, 'ofd.py')])
    if nproc > 1:
        cmd = os.environ.get('MPIEXEC', 'mpiexec').split() + ['-n', str(nproc)] + cmd
    ret = subprocess.run(cmd + ['-n', '1'] + opt + ['in.ofd'], cwd=d, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, text=True, timeout=600)
    return ret.returncode == 0, ret.stdout, os.path.join(d, 'ofd.npz')


def check(name, work):
    npz = []
    for gpu in (False, True):
        ok, out, file = run(name, gpu, work)
        if not ok:
            return False, '%s : %s failed\n%s' % (name, 'gpu' if gpu else 'cpu', out[-1500:]), set()
        npz.append(file)
    diff, key = compare(*npz)
    tol = TOL['-double' if '-double' in CASES[name][1] else '-single']
    return diff <= tol, '%s : max difference %.2e (%s)' % (name, diff, key), \
        set(re.findall(r'^cuda_emu kernel (\S+)', out, re.M))


def main():
    if len(sys.argv) != 2:
        sys.exit('Usage: gpu_emu_check.py <workdir>')
    work = os.path.abspath(sys.argv[1])
    bad, seen = 0, set()
    with concurrent.futures.ThreadPoolExecutor(os.cpu_count() or 2) as ex:
        for ok, msg, kernels in ex.map(lambda name: check(name, work), CASES):
            print(msg, '-> OK' if ok else '-> NG', flush=True)
            bad += not ok
            seen |= kernels
    want = all_kernels()
    missing = sorted(want - seen)
    print('kernels : %d of %d are launched %s' % (len(want & seen), len(want), ' '.join(missing)),
          '-> NG' if missing or not want else '-> OK')
    bad += bool(missing) or not want
    print('gpu_emu_check : %s' % ('passed' if bad == 0 else '%d FAILED' % bad))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
