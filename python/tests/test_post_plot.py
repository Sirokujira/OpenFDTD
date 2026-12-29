# -*- coding: utf-8 -*-
"""
post/plot_*.py : 図の中身

作り物の計算結果を渡し、matplotlib の図 (画面には出さない) から線・面・題名を取り出して、
期待値 (渡した配列から別に計算した値) と比べる。ログの数値は compare_c.py が C 版と比べる。
"""

import cmath
import math
import re

import numpy as np
import pytest

matplotlib = pytest.importorskip('matplotlib')
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import post.plot_far1d
import post.plot_far2d
import post.plot_fchar
import post.plot_iter
import post.plot_near1d
import post.plot_near2d
import post.post_data as post_data

ETA0 = 2.99792458e8 * 4 * math.pi * 1e-7
F1 = np.array([1e9, 2e9, 3e9])


@pytest.fixture(autouse=True)
def work(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    yield
    plt.close('all')


def setup_post(tmp_path, keys, freq1=F1, freq2=F1, source=0):
    fn = tmp_path / 'a.ofd'
    fn.write_text('OpenFDTD 4 2\n' + keys + 'end\n')
    p = post_data.read(str(fn))
    p.update(title='t', dt=1e-12, source=source, z0=[50.0], w2d=[6, 4], w3d=[5, 5, 60, 30])
    return post_data.setup(p, freq1, freq2)


def axes():
    return [ax for n in plt.get_fignums() for ax in plt.figure(n).axes]


def ydata(ax):
    return [line.get_ydata() for line in ax.lines]


def test_frequency_characteristics(tmp_path):
    zin = np.array([[30 + 10j, 50 + 0j, 80 - 40j]])
    ref = (zin - 50) / (zin + 50)
    spara = np.array([[0.1, 0.2j, 0.5], [1, -0.5, 0.25]], complex)
    coup = np.array([[[0.3, 0.2, 0.1], [0.01, 0.02, 0.03]]], complex)
    p = setup_post(tmp_path, 'plotsmith = 1\nplotzin = 1\nplotyin = 1\nplotref = 1\n'
                             'plotspara = 1\nplotcoupling = 2 -60 0 6\n')
    post.plot_fchar.plot(p, F1, F1, zin, ref, None, spara, coup, None, None)
    smith, z, y, r, s, c = axes()
    curve = smith.lines[-1]
    assert np.allclose(curve.get_xdata() + 1j * curve.get_ydata(), ref[0])
    assert np.allclose(z.lines[0].get_xdata(), [1, 2, 3])    # GHz
    assert np.allclose(ydata(z)[:2], [zin[0].real, zin[0].imag])
    assert np.allclose(ydata(y)[:2], [(1e3 / zin[0]).real, (1e3 / zin[0]).imag])
    assert np.allclose(ydata(r)[0][[0, 2]], 20 * np.log10(abs(ref[0][[0, 2]])))
    assert np.allclose(ydata(s)[:2], 20 * np.log10(abs(spara)))
    assert np.allclose(ydata(c)[:2], 20 * np.log10(abs(coup[0])))
    assert c.get_ylim() == (-60, 0)


def test_waveform_and_spectrum(tmp_path):
    n = 400
    t = np.arange(n) * 1e-12
    v = np.array([np.sin(2 * math.pi * 2e9 * t) * np.exp(-((t - 2e-10) / 1e-10)**2)])
    p = setup_post(tmp_path, 'plotiter = 1\nplotfeed = 1\nplotpoint = 1\n')
    points = np.vstack([v, 2 * v, 3 * v])    # 観測点 1 個 + 内部で足す 2 個
    post.plot_iter.plot(p, F1, np.array([1, .1, 9]), np.array([2, .2, 9]), np.array([0, 50, 99]), 2,
                        v, 0.1 * v, points, n)
    average, wv, wi, sf, wp, sp = axes()
    assert np.allclose(ydata(average), [[1, .1], [2, .2]])   # Niter 個だけ
    assert np.allclose(ydata(wv)[0], abs(v[0]))
    assert np.allclose(ydata(wi)[0], abs(0.1 * v[0]))
    assert np.allclose(ydata(wp)[0], abs(v[0]))
    spec = np.array([abs(np.sum(v[0] * np.exp(-2j * math.pi * f * t))) for f in F1])
    for ax in (sf, sp):
        assert np.allclose(ydata(ax)[0], spec / spec.max(), atol=1e-6)


def small_box():
    """原点の x 方向微小電流だけからなる境界面 : E-phi, E-theta が解析的に決まる"""
    fs = np.zeros((7, 1), 'f8')
    fs[2, 0], fs[6, 0] = 1, 1e-6            # n = z, 面積
    cs = np.zeros((6, 1, 1), 'c8')
    cs[4, 0, 0] = -1                        # Hy = -1 -> J = n x H = +x
    return fs, cs


def test_far1d(tmp_path):
    fs, cs = small_box()
    p = setup_post(tmp_path, 'plotfar1d = Z 36\nplotfar1d = V 36 0\nfar1dstyle = 1\n'
                             'far1dcomponent = 1 0 0\nfar1ddb = 0\nfar1dnorm = 1\n', source=1)
    post.plot_far1d.plot(p, F1[:1], np.zeros((1, 0, 2)), fs, cs)
    hplane, eplane = axes()
    deg = np.arange(0, 361, 10)
    # x 向きの電流 : z = 0 面では sin^2(phi)、y = 0 面では cos^2(theta)
    assert np.allclose(ydata(hplane)[0], np.sin(np.deg2rad(deg))**2, atol=1e-5)
    assert np.allclose(ydata(eplane)[0], np.cos(np.deg2rad(deg))**2, atol=1e-5)
    # 題名の角度は E-abs の最大の方向 (以前は最後の成分 LHCP の最大だった)
    assert re.search(r'@ (90|270)deg', hplane.get_title())
    assert re.search(r'@ (0|180|360)deg', eplane.get_title())


def test_far1d_title_uses_e_abs(tmp_path):
    # 円偏波の波源 : +z 側に強く、-z 側に弱く (逆回りで) 放射する。片方の符号では
    # LHCP の最大が 180 度、E-abs の最大が 0 度に分かれる
    fs, cs = small_box()
    p = setup_post(tmp_path, 'plotfar1d = X 36\nfar1dstyle = 1\nfar1dcomponent = 1 1 1\n', source=1)
    for sign in (1, -1):
        cs[0:2, 0, 0] = 0.5, 0.5j * sign
        cs[3:5, 0, 0] = -1.5j * sign, 1.5
        plt.close('all')
        post.plot_far1d.plot(p, F1[:1], np.zeros((1, 0, 2)), fs, cs)
        for ax in axes():
            angle = float(re.search(r'@ ([\d.]+)deg', ax.get_title()).group(1))
            eabs = ydata(ax)[0]
            assert eabs[int(angle / 10)] == pytest.approx(eabs.max(), abs=1e-6)


@pytest.mark.parametrize('gline', [np.zeros((0, 2, 3)), np.zeros((1, 2, 3)), np.array([[[0, 0, 0], [0, 0, 1.]]])])
def test_far2d_surface(tmp_path, gline):
    fs, cs = small_box()
    p = setup_post(tmp_path, 'plotfar2d = 18 36\nfar2dcomponent = 1 0 0 0 0 0 0\nfar2ddb = 0\n', source=1)
    post.plot_far2d.plot(p, F1[:1], np.zeros((1, 0, 2)), fs, cs, gline)   # 物体が無いと以前は例外
    ax, = axes()
    # 最大は x 軸に垂直な方向。全断面積は微小ダイポールの 4 pi 平均 = 最大値の 2/3
    m = re.search(r'section = ([\d.e+-]+)m\^2\nmax = ([\d.e+-]+)', ax.get_title())
    assert float(m.group(1)) / float(m.group(2)) == pytest.approx(2 / 3, rel=0.01)


@pytest.mark.parametrize('scale, radius', [
    ('', lambda db: (db - db.max() + 40) / 40),
    ('far2dscale = -80 -20\n', lambda db: (db + 80) / 60),
])
def test_far2d_scale_and_object(tmp_path, scale, radius):
    fs, cs = small_box()
    p = setup_post(tmp_path, 'plotfar2d = 18 36\n' + scale, source=1)
    surf = []
    import mpl_toolkits.mplot3d.axes3d as axes3d
    plot_surface = axes3d.Axes3D.plot_surface
    axes3d.Axes3D.plot_surface = lambda ax, x, y, z, **k: surf.append(np.sqrt(x**2 + y**2 + z**2))
    try:
        post.plot_far2d.plot(p, F1[:1], np.zeros((1, 0, 2)), fs, cs, np.array([[[0, 0, 0], [0, 0, 1.]]]))
    finally:
        axes3d.Axes3D.plot_surface = plot_surface
    rows = [r.split() for r in (tmp_path / 'far2d.log').read_text().split('\n') if r.strip()[:1].isdigit()]
    db = np.array([float(r[-8]) for r in rows]).reshape(19, 37)
    assert np.allclose(surf[0], np.maximum(radius(db), 0), atol=1e-4)
    # 物体は、外接する直方体の対角線の半分が far2dobj (既定 0.5) になる大きさ
    z = axes()[0].lines[0].get_data_3d()[2]
    assert np.allclose(z, [-0.5, 0.5])


@pytest.mark.parametrize('nfreq, figures', [(1, 0), (3, 1)])
def test_far0d_log_is_written_for_single_frequency(tmp_path, nfreq, figures):
    fs, cs = small_box()
    freq = F1[:nfreq]
    p = setup_post(tmp_path, 'plotfar0d = 90 90 1\n', source=1)
    post.plot_fchar.plot(p, F1, freq, np.zeros((0, 3)), None, np.zeros((nfreq, 0, 2)), np.zeros((0, 3)), None,
                         fs, np.repeat(cs, nfreq, axis=2))
    assert len(axes()) == figures
    rows = (tmp_path / 'far0d.log').read_text().split('\n')[2:-1]
    assert [int(r.split()[0]) for r in rows] == list(range(1, nfreq + 1))


# ---- 近傍界 : 電磁界は入射平面波だけにする (散乱界 0) ので、全点で解析値が決まる

def near_args():
    n = np.linspace(-0.05, 0.05, 11)
    nx = len(n) - 1
    ni, nj, nk = (nx + 3)**2, nx + 3, 1
    nn = (nx + 3)**3
    zero = [np.zeros(nn, 'c8') for _ in range(6)]
    plane = np.zeros(15)
    plane[0], plane[4], plane[8] = 1, -1, -1          # Ex, Hy = -1 (Z0 * H), -z 方向
    return n, (plane, n, n, n, F1[2:]) + tuple(zero) + (ni, nj, nk, ni + nj + nk, nn), \
        dict(Ni=ni, Nj=nj, Nk=nk, N0=ni + nj + nk, NN=nn)


def test_near1d(tmp_path):
    z, args, index = near_args()
    p = setup_post(tmp_path, 'plotnear1d = Ex Z 0.004 0\nplotnear1d = Hy Z 0 0\nplotnear1d = E x 0 0\n', source=1)
    p.update(index)
    post.plot_near1d.plot(p, *args)
    ex, ex_deg, hy, hy_deg, e = axes()
    phase = np.array([math.degrees(cmath.phase(cmath.exp(2j * math.pi * 3e9 / 2.99792458e8 * v))) for v in z])
    assert np.allclose(ydata(ex)[0], 1) and np.allclose(ydata(ex_deg)[0], phase)
    assert np.allclose(ydata(hy)[0], 1 / ETA0)         # A/m (以前は Z0 * H のまま)
    assert np.allclose(np.exp(1j * np.deg2rad(ydata(hy_deg)[0])), -np.exp(1j * np.deg2rad(phase)))
    assert np.allclose(ydata(e)[0], 1)
    assert 'X = 0m' in ex.get_xlabel()                 # 0.004 に最も近い節点


def test_near2d_phase_is_not_clipped(tmp_path):
    z, args, index = near_args()
    p = setup_post(tmp_path, 'plotnear2d = Ex Y 0.004\nnear2dscale = 0 2 36\n', source=1)
    p.update(index)
    p['n2dobj'] = 0
    drawn = []
    original = matplotlib.axes.Axes.contourf
    try:
        matplotlib.axes.Axes.contourf = lambda ax, x, y, f, *a, **k: drawn.append(f.copy()) or original(ax, x, y, f, *a, **k)
        post.plot_near2d.plot(p, *args, None)
    finally:
        matplotlib.axes.Axes.contourf = original
    amp, phase = drawn
    assert np.allclose(amp, 1)
    want = np.degrees(2 * math.pi * 3e9 / 2.99792458e8 * z)
    assert np.allclose(phase, (want + 180) % 360 - 180)     # 横軸 = Z。以前は負の位相が 0 になった
    assert phase.min() < -90
    assert 'Y = 0[m]' in plt.figure(plt.get_fignums()[0]).axes[0].get_title()


def test_near2d_values_over_scale_are_filled(tmp_path):
    z, args, index = near_args()
    p = setup_post(tmp_path, 'plotnear2d = EX y 0\nnear2dscale = 0 0.5\nnear2dzoom = 0\n', source=1)
    p.update(index)
    p['n2dobj'] = 0
    post.plot_near2d.plot(p, *args, None)       # 成分の大文字、値の足りない zoom も C 版と同じに扱う
    fig = plt.figure(plt.get_fignums()[0])
    fig.canvas.draw()
    ax = fig.axes[0]
    x, y = (int(v) for v in ax.transAxes.transform((0.5, 0.5)))
    rgb = np.asarray(fig.canvas.buffer_rgba())[-y, x, :3]
    assert tuple(rgb) != (255, 255, 255)        # 以前は最大値を超えた所が白いままだった


def test_options_like_c(tmp_path):
    p = setup_post(tmp_path, 'matchingloss = 2\nfar1dnorm = 3\nplotnear1d = EX X 0 0\nplotcoupling = 1\n')
    assert (p['mloss'], p['f1dnorm'], p['n1dcompo'], p['f2dobj']) == (1, 1, ['Ex'], 0.5)
    # 観測点が無ければ結合度は描かない (以前は例外で、後の出力も無くなった)
    post.plot_fchar.plot(p, F1, F1, np.ones((1, 3)), np.ones((1, 3)) / 2, np.ones((3, 1, 2)), np.zeros((0, 3)),
                         np.zeros((1, 0, 3)), None, None)
    assert axes() == []


def test_near2d_single_line(tmp_path):
    """範囲が 1 点の幅でもログは書き、図だけ省く。番号は全体の格子の番号で、Y 面は (X, Z) の順"""
    z, args, index = near_args()
    p = setup_post(tmp_path, 'plotnear2d = ex Y 0\nnear2dzoom = -0.03 0.03 0.011 0.012\n', source=1)
    p.update(index)
    p['n2dobj'] = 0
    post.plot_near2d.plot(p, *args, None)
    rows = [r.split() for r in (tmp_path / 'near2d.log').read_text().split('\n') if r.strip()[:1].isdigit()]
    assert [(int(r[0]), int(r[1])) for r in rows] == [(i, 6) for i in range(2, 9)]
    assert axes() == []


@pytest.mark.parametrize('key', ['zin', 'yin', 'ref', 'spara', 'coupling'])
def test_freq_scale_like_c(tmp_path, key):
    def f(value):
        return setup_post(tmp_path, 'plot%s = %s\n' % (key, value))[key]
    assert f('1 # auto scale here')[0] == 1
    assert f('2 -10 20 3') == [2, -10, 20, 3]
    assert f('2 -10')[0] == 0 and f('3')[0] == 0


def test_near2d_object_like_c(tmp_path):
    """near2dobj は 0 以外なら物体を描く"""
    z, args, index = near_args()
    gline = np.array([[[-0.02, 0, -0.02], [0.02, 0, 0.02]]])
    n = []
    for value in (0, 1, 2):
        p = setup_post(tmp_path, 'plotnear2d = Ex Y 0\nnear2dobj = %d\n' % value, source=1)
        p.update(index)
        post.plot_near2d.plot(p, *args, gline)
        n.append(len(axes()[0].lines))
        plt.close('all')
    assert n[0] == 0 and n[1] == n[2] > 0


def test_admittance_of_zero_impedance(tmp_path):
    p = setup_post(tmp_path, 'plotyin = 1\n')
    post.plot_fchar.plot(p, F1, F1, np.array([[0, 50, 0]], 'c16'), None, None, np.zeros((0, 3)), None, None, None)
    assert np.allclose(ydata(axes()[0])[:2], [[0, 20, 0], [0, 0, 0]])


# 1 : 直方体の 12 辺と給電点、2 : 1 セルの直方体にある Ex, Ey, Ez が 4 本ずつ
@pytest.mark.parametrize('mode, lines', [(1, 12 + 1), (2, 12)])
def test_ofd_shows_geometry_and_exits(tmp_path, monkeypatch, mode, lines):
    """plot3dgeom : 図を描いて表示し、計算せずに終わる"""
    import ofd
    import sol.solve
    (tmp_path / 'a.ofd').write_text(
        'OpenFDTD 4 2\nxmesh = 0 3 3\nymesh = 0 4 4\nzmesh = 0 5 5\ngeometry = 1 1 1 2 1 2 1 2\n'
        'feed = Z 2 2 2.5 1 0 50\nfrequency1 = 1e6 1e6 0\nplot3dgeom = %d\nend\n' % mode)
    shown = []
    monkeypatch.setattr(plt, 'show', lambda: shown.append(len(axes()[0].lines)))
    monkeypatch.setattr(sol.solve, 'iteration', lambda *a: pytest.fail('solver is called'))
    with pytest.raises(SystemExit) as e:
        ofd.main(['ofd.py', '-n', '1', 'a.ofd'])
    assert not e.value.code
    assert shown == [(4 + 5 + 6) + lines]


def test_ofd_post_shows_figures(tmp_path, monkeypatch):
    """ofd.py の出力を ofd_post.py が読み、図を表示する"""
    import ofd
    import ofd_post
    (tmp_path / 'a.ofd').write_text(
        'OpenFDTD 4 2\nxmesh = 0 6 6\nymesh = 0 6 6\nzmesh = 0 6 6\nfeed = Z 3 3 2.5 1 0 50\n'
        'frequency1 = 1e7 2e7 2\nsolver = 10 5 1e-3\nplotiter = 1\nplotzin = 1\nend\n')
    ofd.main(['ofd.py', '-n', '1', 'a.ofd'])
    shown = []
    monkeypatch.setattr(plt, 'show', lambda: shown.append(len(plt.get_fignums())))
    ofd_post.main(['ofd_post.py', 'a.ofd'])
    assert shown == [2]
