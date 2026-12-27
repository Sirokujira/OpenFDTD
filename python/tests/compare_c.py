# -*- coding: utf-8 -*-
"""
compare_c.py : 同じ .ofd を C 版と Python 版で解き、ofd.log の数値を比べる (CI 用)

2 つは別々に書かれた実装なので、片方だけの誤りはここで食い違いになる。

使い方 : python python/tests/compare_c.py <C 版の ofd> <作業ディレクトリ>

比べるもの:
  - 収束履歴 (E と H の平均値) と、入力インピーダンス・S パラメーター・結合度・散乱断面積の表
    (列ごとの最大値を基準に 0.2%。実測は 0.08% 以下で、差は単精度の丸め)
  - Python 版の -vector、mpiexec があれば 2 プロセス (x 分割と z 分割) が、Python 版の
    通常の実行と同じ表になること
  - ofd_post.py が最後まで動くこと (図は画面に出さない)
  - 対応していない tpa / waveamp の入力が、エラーで止まること
"""

import concurrent.futures
import os
import re
import shutil
import subprocess
import sys

import gpu_emu_check

PYDIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SAMPLE = os.path.join(os.path.dirname(PYDIR), 'data', 'sample')

SAMPLES = [
    'dipole',             # 給電
    'dipole_couple',      # 観測点と結合度
    'loop_load',          # 集中定数
    'sphere',             # 平面波
    'cone', 'pyramid', 'cylinder', 'pillar',  # 形状
    'debye',              # 分散性媒質
    'pbc',                # 周期境界
    'pml_reflection',     # PML
    'msl',                # 誘電体基板と S パラメーター
    'vector_lossy_feed', 'vector_lossy_pw',   # 損失のある媒質
    'pec_plate',          # frequency1 の無い入力
    'feed_mur', 'feed_pbc_double', 'wave_pml',  # 全機能を入れた入力 (gpu_emu_check.py の CASES)
]
VECTOR = ['dipole', 'debye', 'vector_lossy_feed']
MPI = ['dipole_couple', 'pbc', 'vector_lossy_feed']
POST = ['dipole', 'dipole_couple', 'sphere', 'pec_plate']
REJECT = ['tpa_slab']

NUM = re.compile(r'^[-+]?\d+(\.\d*)?(e[-+]?\d+)?$', re.I)
TOL = 0.002


def tables(log):
    """数値だけの行を、続いている固まりごとに分ける"""
    blocks, prev = [], False
    with open(log, encoding='utf-8', errors='replace') as fp:
        for line in fp:
            w = line.split()
            if len(w) >= 2 and all(NUM.match(x) for x in w):
                if not prev or len(blocks[-1][-1]) != len(w):
                    blocks.append([])
                blocks[-1].append([float(x) for x in w])
                prev = True
            else:
                prev = False
    return blocks


def compare(log1, log2):
    """(最大の差, 説明)。表の形が違えば差は inf"""
    t1, t2 = tables(log1), tables(log2)
    shape1, shape2 = ([(len(b), len(b[0])) for b in t] for t in (t1, t2))
    if shape1 != shape2 or len(shape1) < 2:   # 収束履歴と結果の表で 2 つ以上あるはず
        return float('inf'), 'tables %s vs %s' % (shape1, shape2)
    worst = (0, '')
    for b1, b2 in zip(t1, t2):
        for c in range(len(b1[0])):
            scale = max(max(abs(r[c]) for r in b1), 1e-30)
            for r1, r2 in zip(b1, b2):
                worst = max(worst, (abs(r1[c] - r2[c]) / scale, '%s vs %s' % (r1, r2)))
    return worst


def run(cmd, d, sample):
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    if sample in gpu_emu_check.CASES:
        with open(os.path.join(d, 'in.ofd'), 'w', encoding='utf-8') as fp:
            fp.write(gpu_emu_check.INPUT + gpu_emu_check.CASES[sample][0] + 'end\n')
    else:
        shutil.copy(os.path.join(SAMPLE, sample + '.ofd'), os.path.join(d, 'in.ofd'))
    with open(os.path.join(d, 'out.txt'), 'w') as fp:
        ret = subprocess.run(cmd + ['in.ofd'], cwd=d, stdout=fp, stderr=subprocess.STDOUT, timeout=300)
    log = os.path.join(d, 'ofd.log')
    end = os.path.exists(log) and 'normal end' in open(log, encoding='utf-8', errors='replace').read()
    return ret.returncode, end


def check(job, ofd, work):
    kind, sample = job
    base = os.path.join(work, sample)
    py = [sys.executable, os.path.join(PYDIR, 'ofd.py'), '-n', '1']
    if kind == 'c':
        for tag, cmd in (('c', [ofd, '-n', '1']), ('py', py)):
            if run(cmd, os.path.join(base, tag), sample) != (0, True):
                return False, '%s : %s failed' % (sample, tag)
        ref, tag = 'c', 'py'
    elif kind == 'reject':
        ret, end = run(py, os.path.join(base, 'py'), sample)
        return ret != 0 and not end, '%s : rejected' % sample
    elif kind == 'post':
        d = os.path.join(base, 'py')
        ret = subprocess.run([sys.executable, os.path.join(PYDIR, 'ofd_post.py'), 'in.ofd'], cwd=d,
                             env=dict(os.environ, MPLBACKEND='Agg'), capture_output=True, text=True, timeout=300)
        return ret.returncode == 0, '%s : ofd_post.py %s' % (sample, ret.stderr[-500:] if ret.returncode else '')
    else:
        opt = ['-vector'] if kind == 'vector' else ['-p'] + kind.split()[1:]
        launcher = [] if kind == 'vector' else os.environ.get('MPIEXEC', 'mpiexec').split() + ['-n', '2']
        ref, tag = 'py', kind.replace(' ', '')
        if run(launcher + py + opt, os.path.join(base, tag), sample) != (0, True):
            return False, '%s : %s failed' % (sample, kind)
    diff, where = compare(os.path.join(base, ref, 'ofd.log'), os.path.join(base, tag, 'ofd.log'))
    return diff <= TOL, '%s : %s vs %s, max difference %.2e%s' % (
        sample, ref, tag, diff, '' if diff <= TOL else ' at ' + where)


def main():
    if len(sys.argv) != 3:
        sys.exit('Usage: compare_c.py <ofd> <workdir>')
    ofd, work = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    os.makedirs(work, exist_ok=True)

    # 1 段目の結果を 2 段目が使う
    stage1 = [('c', s) for s in SAMPLES] + [('reject', s) for s in REJECT]
    stage2 = [('vector', s) for s in VECTOR] + [('post', s) for s in POST]
    if shutil.which(os.environ.get('MPIEXEC', 'mpiexec').split()[0]):
        stage2 += [(p, s) for s in MPI for p in ('mpi 2 1 1', 'mpi 1 1 2')]
    else:
        print('mpiexec not found : 2 process runs are skipped')

    bad = 0
    for stage in (stage1, stage2):
        with concurrent.futures.ThreadPoolExecutor(os.cpu_count() or 2) as ex:
            for ok, msg in ex.map(lambda j: check(j, ofd, work), stage):
                print(msg, '-> OK' if ok else '-> NG', flush=True)
                bad += not ok
    print('compare_c : %s' % ('passed' if bad == 0 else '%d FAILED' % bad))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
