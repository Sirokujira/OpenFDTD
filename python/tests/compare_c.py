# -*- coding: utf-8 -*-
"""
compare_c.py : 同じ .ofd を C 版と Python 版で解き、ofd.log の数値を比べる (CI 用)

2 つは別々に書かれた実装なので、片方だけの誤りはここで食い違いになる。

使い方 : python python/tests/compare_c.py <C 版の ofd> <作業ディレクトリ>

比べるもの:
  - 収束履歴 (E と H の平均値) と、入力インピーダンス・S パラメーター・結合度・散乱断面積の表
    (列ごとの最大値を基準に 0.2%。実測は 0.08% 以下で、差は単精度の丸め)
  - Python 版の -vector、4 スレッド、mpiexec があれば 2 / 4 / 8 プロセス (x, y, z の分割) が、
    Python 版の通常の実行と同じ表と、同じ ofd.npz (近傍界など) になること
  - ofd_post.py の feed / point / far0d / far1d / far2d / near1d / near2d.log が、C 版の ofd_post と同じこと
    (図は画面に出さない。図の中身は test_post_plot.py)
  - 対応していない tpa / waveamp の入力が、エラーで止まること
"""

import concurrent.futures
import os
import re
import shutil
import subprocess
import sys

import numpy as np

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
    'feed_mur', 'feed_pbc_double', 'wave_pml', 'misc',  # 全機能を入れた入力 (gpu_emu_check.py の CASES)
    'no_frequency2',      # frequency2 を省略した入力
    'edge',               # 領域の端に置いた給電点・観測点・負荷、行の順番、R = 0、電圧 0 の給電点
    'edge_x',             # 同じく x の端と、端の外側にはみ出す観測点 1+ / 1-
    'no_frequency1',      # frequency1 を省略した入力 (観測点あり)
]
# このファイルだけで使う入力 (2 つの格子点のちょうど中間の座標は、選ぶ側が決まらないので使わない)
EXTRA = {
    'edge': '''# 見出しの前のコメント

OpenFDTD 4 2
xmesh = -0.04 6 -0.01 5 0.01 5 0.04
ymesh = -0.04 5 -0.01 4 0.01 6 0.04
zmesh = -0.04 5 -0.01 6 0.01 4 0.04
load = X -0.013 0.04 0.02 R 50
load = Z 0.01 0.003 -0.02 R 0
material = 1 4 0.05 1 0
load = Z -0.03 -0.04 0.02 C 1e-13
geometry = 2 1 0.01 0.03 -0.03 0.03 -0.03 0
geometry = 1 1 -0.04 0.04 -0.04 0.04 -0.04 -0.04
load = Z 0.021 0.001 -0.011 R 20
load = X 0.021 -0.04 0.02 L 1e-9
feed = Z -0.021 0.04 0.001 1 0 50
feed = X -0.013 0.001 -0.04 1 1e-11 50
feed = Z 0.021 -0.04 0.02 0 0 50
point = Z 0.001 -0.04 0.001 +X
point = X 0.013 0.04 0.01
pbc = 0 1 0
frequency1 = 2e9 3e9 2
frequency2 = 2e9 3e9 1
solver = 120 20 1e-9
''',
    'edge_x': '''OpenFDTD 4 2
xmesh = -0.04 6 -0.01 5 0.01 5 0.04
ymesh = -0.04 5 -0.01 4 0.01 6 0.04
zmesh = -0.04 5 -0.01 6 0.01 4 0.04
geometry = 1 1 0.027 0.027 -0.04 0.04 -0.04 0.04
feed = Z -0.04 0.003 0.001 1 0 50
feed = Y 0.04 0.003 0.01 1 0 50
point = Z 0.04 -0.013 0.001 -X
point = Y -0.04 -0.013 0.01
load = Z 0.04 0.013 0.01 R 50
pbc = 1 0 0
frequency1 = 2e9 3e9 2
frequency2 = 2e9 3e9 1
solver = 120 20 1e-9
''',
    'no_frequency1': re.sub(r'frequency1.*\n', '', gpu_emu_check.INPUT) + gpu_emu_check.WAVE,
    'misc': gpu_emu_check.INPUT + gpu_emu_check.MISC,
}
VECTOR = ['dipole', 'debye', 'vector_lossy_feed']
MPI = [(s, p) for s in ('dipole_couple', 'pbc', 'vector_lossy_feed') for p in ('mpi 2 1 1', 'mpi 1 1 2')] + \
    [('feed_mur', 'mpi 1 2 1'), ('wave_pml', 'mpi 1 2 1'), ('no_frequency2', 'mpi 2 1 1'),
     ('edge', 'mpi 1 2 1'), ('edge', 'mpi 1 1 2'), ('edge_x', 'mpi 2 1 1'), ('edge_x', 'mpi 1 2 1'),
     ('feed_mur', 'mpi 2 2 2'), ('wave_pml', 'mpi 1 2 2')]   # 分割面が交わる線
THREAD = ['debye', 'feed_mur', 'feed_pbc_double', 'wave_pml']   # Disp, Mur, Pbc, Pml, Near3d を複数スレッドで
POST = ['dipole_couple', 'feed_mur', 'wave_pml', 'misc', 'pec_plate',  # 給電、平面波、1 周波数、物体なし
        'edge', 'no_frequency1']                                      # 周期境界、frequency1 の無い入力
# 後処理で比べる入力 : 元の入力から plot の行を除き、これを足す
POSTKEYS = '''plotiter = 1
plotfeed = 1
plotpoint = 1
plotsmith = 1
plotzin = 1
plotyin = 1
plotref = 1
plotspara = 1
plotcoupling = 1
plotfar0d = 60 40 1
plotfar1d = X 36
plotfar1d = Y 24
plotfar1d = Z 36
plotfar1d = V 24 35
plotfar1d = H 36 50
far1dcomponent = 1 0 0
plotfar2d = 12 24
plotnear1d = E X 0.001 0.002
plotnear1d = Hy Y 0.002 0.001
plotnear1d = Ez Z 0.001 0.002
plotnear2d = E X 0.001
plotnear2d = Hx Y 0.001
plotnear2d = H Z 0.001
'''
# 入力ごとに足す、数値が変わる指定
POSTOPTS = {
    'dipole_couple': 'matchingloss = 1\nfar1dstyle = 1\nfar1dnorm = 1\nfar1dscale = -40 0 4\nfar1dcomponent = 1 1 1\n',
    # C 版が受け付ける書き方 : 行末の注釈、値の足りない行、1 点だけの範囲、分割数 1
    'no_frequency1': 'plotzin = 1 # auto\nplotfar0d = 60 40\nplotfar1d = X 12 # plane\nplotfar2d = 12 1\n'
                     'near2dscale = 0 10 # auto\nnear2dobj = 2\nnear2dzoom = -0.03 0.03 0.011 0.012\n',
    'misc': 'near1dnoinc = 1\nnear2dnoinc = 1\nnear2dzoom = -0.021 0.021 -0.03 0.011\nnear1ddb = 1\nnear2ddb = 1\n'
            'near1dscale = -60 0 6\nnear2dscale = -60 0\nnear2dcontour = 1\nfar1ddb = 0\nfar2ddb = 0\n',
}
LOGS = ['far0d.log', 'far1d.log', 'far2d.log', 'near1d.log', 'near2d.log']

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


def columns(log):
    """ログを [見出し, {列名: 値の並び}] の並びにする"""
    out = []
    with open(log, encoding='utf-8', errors='replace') as fp:
        for line in fp:
            w = line.split()
            if w and w[0] == 'No.':
                names = [x for x in w if x != 'No.']
                out.append((prev, {x: [] for x in names}))
            elif w and out and all(NUM.match(x) for x in w):
                for x, v in zip(names, w[len(w) - len(names):]):
                    out[-1][1][x].append(float(v))
                for n, v in enumerate(w[:len(w) - len(names)]):    # 番号の列
                    out[-1][1].setdefault('No.%d' % n, []).append(float(v))
            prev = ' '.join(w)
    return out


def by_position(c):
    n = sorted(range(len(c['X[m]'])), key=lambda i: [round(c[x][i], 6) for x in ('X[m]', 'Y[m]', 'Z[m]')])
    return {key: [v[i] for i in n] for key, v in c.items()}


def compare_post(d1, d2, pbc):
    """後処理のログを列名で比べる (Python 版の遠方界には位相の列が無い)。食い違いの説明を返す。
    周期境界の面を、C 版の遠方界は含め Python 版は除くので、周期境界では近傍界だけを比べる"""
    for name in LOGS[3:] if pbc else LOGS:
        t1, t2 = columns(os.path.join(d1, name)), columns(os.path.join(d2, name))
        if len(t1) != len(t2) or not t1:
            return '%s : %d vs %d tables' % (name, len(t1), len(t2))
        near = name.startswith('near')
        peak = {q: max([0] + [v for _, c in t1 for v in c.get(q + u, [])]) for q, u in (('E', '[V/m]'), ('H', '[A/m]'))}
        for (h1, c1), (h2, c2) in zip(t1, t2):
            far = max(c1.get('E-abs[dB]', [0]))
            if near:    # 面の中の行の並び順は 2 つの版で違うので、座標の順にする
                c1, c2 = by_position(c1), by_position(c2)
            if h1 != h2:
                return '%s : %s vs %s' % (name, h1, h2)
            for key, v2 in c2.items():
                v1 = c1.get(key, [])
                if len(v1) != len(v2) or not v1:
                    return '%s : %s %d vs %d rows' % (name, key, len(v1), len(v2))
                for n, (a, b) in enumerate(zip(v1, v2)):
                    if 'm]' in key and key[0] in 'EH':    # 近傍界の振幅
                        ok = abs(a - b) <= TOL * peak[key[0]]
                    elif near and 'deg' in key:           # 位相 : 振幅が小さい所は決まらない
                        amp = c1[key.replace('deg', 'V/m' if 'E' in key else 'A/m')][n]
                        ok = amp < 0.01 * peak[key[0]] or abs((a - b + 180) % 360 - 180) < 0.5
                    elif 'dB' in key:                     # 最大値に比べて小さい値は丸めで揺れる
                        small = c1['E-minor[dB]'][n] < far - 40 if 'Axial' in key else \
                            abs(10**(a / 20) - 10**(b / 20)) < 1e-3 * 10**(far / 20)
                        ok = abs(a - b) < 0.02 or small
                    else:                                 # 座標、角度
                        ok = abs(a - b) <= 1e-6 + 1e-3 * abs(a)
                    if not ok:
                        return '%s : %s, %s, row %d : %g vs %g' % (name, h1, key, n, a, b)
    return ''


def compare_wave(d1, d2):
    """feed.log / point.log (波形とスペクトル) を行ごとに比べる"""
    for name in ('feed.log', 'point.log'):
        text = []
        for d in (d1, d2):
            fn = os.path.join(d, name)
            text.append(open(fn, encoding='utf-8').read().split('\n') if os.path.exists(fn) else [])
        if len(text[0]) != len(text[1]):
            return '%s : %d vs %d lines' % (name, len(text[0]), len(text[1]))
        rows = []
        for s1, s2 in zip(*text):
            t1, t2 = s1.split(), s2.split()
            if t1 and NUM.match(t1[0]):
                rows.append(([float(v) for v in t1], [float(v) for v in t2]))
                continue
            if t1 != t2:
                return '%s : %s vs %s' % (name, s1, s2)
            msg, rows = _wave_table(rows), []
            if msg:
                return '%s : %s' % (name, msg)
    return ''


def _wave_table(rows):
    if not rows:
        return ''
    a, b = (np.array([r[i] for r in rows]) for i in (0, 1))
    if a.shape != b.shape:
        return 'different columns'
    for m in range(a.shape[1]):
        diff = abs(a[:, m] - b[:, m])
        if a[:, m].min() < 0 or a[:, m].max() > 2 and m == 3:    # 位相 [deg]
            diff = abs((diff + 180) % 360 - 180) * (a[:, 2] > 1e-2)
            tol = 0.5
        else:
            tol = TOL * abs(a[:, m]).max()
        if diff.max() > tol:
            return 'column %d : %g vs %g' % (m, a[diff.argmax(), m], b[diff.argmax(), m])
    return ''


def run(cmd, d, sample):
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    if sample in EXTRA:
        with open(os.path.join(d, 'in.ofd'), 'w', encoding='utf-8') as fp:
            fp.write(EXTRA[sample] + 'end\n')
    elif sample == 'no_frequency2':
        with open(os.path.join(SAMPLE, 'dipole.ofd'), encoding='utf-8') as fp:
            text = [s for s in fp if not s.startswith('frequency2')]
        with open(os.path.join(d, 'in.ofd'), 'w', encoding='utf-8') as fp:
            fp.writelines(text)
    elif sample in gpu_emu_check.CASES:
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
    elif kind == 'abort':
        # 1 プロセスだけが例外で落ちても、残りが待ち続けないこと (ログを書けなくする)
        d = os.path.join(base, 'abort')
        os.makedirs(os.path.join(d, 'ofd.log'), exist_ok=True)
        shutil.copy(os.path.join(base, 'py', 'in.ofd'), d)
        cmd = os.environ.get('MPIEXEC', 'mpiexec').split() + ['-n', '2'] + py + ['-p', '2', '1', '1', 'in.ofd']
        try:
            ret = subprocess.run(cmd, cwd=d, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=60)
        except subprocess.TimeoutExpired:
            return False, '%s : other process hangs after an exception' % sample
        return ret.returncode != 0, '%s : all processes stop after an exception' % sample
    elif kind == 'post':
        post_c = os.path.join(os.path.dirname(ofd), 'ofd_post')
        for tag, cmd in (('c', [post_c]), ('py', [sys.executable, os.path.join(PYDIR, 'ofd_post.py')])):
            d = os.path.join(base, tag)
            with open(os.path.join(d, 'in.ofd'), encoding='utf-8') as fp:
                text = [s for s in fp if not re.match(r'plot|far\dd|near\dd|matchingloss|end', s)]
            with open(os.path.join(d, 'post.ofd'), 'w', encoding='utf-8') as fp:
                fp.write(''.join(text) + POSTKEYS + POSTOPTS.get(sample, '') + 'end\n')
            ret = subprocess.run(cmd + ['post.ofd'], cwd=d, env=dict(os.environ, MPLBACKEND='Agg'),
                                 capture_output=True, text=True, timeout=300)
            if ret.returncode:
                return False, '%s : %s post failed %s' % (sample, tag, ret.stderr[-500:])
        msg = compare_post(os.path.join(base, 'c'), os.path.join(base, 'py'),
                           any(re.match(r'pbc\s*=.*1', s) for s in text)) or \
            compare_wave(os.path.join(base, 'c'), os.path.join(base, 'py'))
        return not msg, '%s : c vs py post logs %s' % (sample, msg)
    else:
        opt = {'vector': ['-vector'], 'thread': ['-n', '4']}.get(kind) or ['-p'] + kind.split()[1:]
        launcher = [] if kind in ('vector', 'thread') else os.environ.get('MPIEXEC', 'mpiexec').split() + \
            ['-n', str(np.prod([int(n) for n in kind.split()[1:]]))]
        ref, tag = 'py', kind.replace(' ', '')
        if run(launcher + py + opt, os.path.join(base, tag), sample) != (0, True):
            return False, '%s : %s failed' % (sample, kind)
    diff, where = compare(os.path.join(base, ref, 'ofd.log'), os.path.join(base, tag, 'ofd.log'))
    if kind.startswith('mpi') and sample != 'no_frequency2':    # 集めた近傍界など、後処理に渡す全配列
        diff, where = max((diff, where), gpu_emu_check.compare(
            *(os.path.join(base, t, 'ofd.npz') for t in (ref, tag))))
    return diff <= TOL, '%s : %s vs %s, max difference %.2e%s' % (
        sample, ref, tag, diff, '' if diff <= TOL else ' at ' + where)


def main():
    if len(sys.argv) != 3:
        sys.exit('Usage: compare_c.py <ofd> <workdir>')
    ofd, work = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    os.makedirs(work, exist_ok=True)

    # 1 段目の結果を 2 段目が使う
    stage1 = [('c', s) for s in SAMPLES] + [('reject', s) for s in REJECT]
    stage2 = [('vector', s) for s in VECTOR] + [('thread', s) for s in THREAD] + [('post', s) for s in POST]
    if shutil.which(os.environ.get('MPIEXEC', 'mpiexec').split()[0]):
        stage2 += [(p, s) for s, p in MPI] + [('abort', MPI[0][0])]
    else:
        print('mpiexec not found : MPI runs are skipped')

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
