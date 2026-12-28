# -*- coding: utf-8 -*-
"""
sol/geometry.py : 物体の内外判定 (inside) と線分 (lines)

C 版の sol/ingeometry.c と sol/geomlines.c をその場でコンパイルして呼び、全 14 形状で比べる。
C コンパイラーが無ければ飛ばす。
"""

import ctypes
import os
import shutil
import subprocess

import numpy as np
import pytest

import sol.geometry as geometry
import sol.input_data as input_data

CSRC = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), 'sol')
EPS = 1e-9


@pytest.fixture(scope='module')
def clib(tmp_path_factory):
    cc = shutil.which('cc') or shutil.which('gcc') or shutil.which('clang')
    if cc is None or not os.path.exists(os.path.join(CSRC, 'ingeometry.c')):
        pytest.skip('no C compiler or C sources')
    so = str(tmp_path_factory.mktemp('c') / 'geometry.so')
    subprocess.run([cc, '-O1', '-shared', '-fPIC', '-I', os.path.join(CSRC, '..', 'include'), '-o', so,
                    os.path.join(CSRC, 'ingeometry.c'), os.path.join(CSRC, 'geomlines.c'), '-lm'], check=True)
    lib = ctypes.CDLL(so)
    lib.ingeometry.argtypes = [ctypes.c_double] * 3 + [ctypes.c_int, ctypes.c_void_p, ctypes.c_double]
    lib.geomlines.argtypes = [ctypes.c_int] * 2 + [ctypes.c_void_p] * 5 + [ctypes.c_double]
    return lib


def random_shape(rng, shape, flat=False):
    if shape < 30:
        p = np.sort(rng.uniform(-1, 1, (3, 2)), axis=1).ravel()
        if flat and shape != 2:                # 厚さ 0 : 円柱は軸方向だけ
            a = 2 * (shape - 11 if shape > 10 else rng.integers(3))
            p[a + 1] = p[a]
        return np.append(p, [0, 0])
    span = np.sort(rng.uniform(-1, 1, 2))
    if flat:
        span[1] = span[0]
    rest = rng.uniform(-1, 1, 6)
    if shape > 40:
        rest[0:2] /= 4
        rest[2:] = np.abs(rest[2:]) + 0.1
    return np.concatenate([span, rest])


@pytest.mark.parametrize('flat', [False, True])
@pytest.mark.parametrize('shape', input_data._SHAPES)
def test_inside(clib, shape, flat):
    rng = np.random.default_rng(shape)
    count = 0
    for _ in range(30):
        g = random_shape(rng, shape, flat)
        points = rng.uniform(-1, 1, (300, 3))
        if flat:    # 面の上の点
            thin = {1: None, 2: None}.get(shape, shape % 10 - 1)
            if thin is None:
                thin = int(np.argmin(np.diff(g[:6].reshape(3, 2))[:, 0]))
            points[:200, thin] = g[2 * thin] if shape < 30 else g[0]
        for x, y, z in points:
            c = bool(clib.ingeometry(x, y, z, shape, g.ctypes.data, EPS))
            assert bool(geometry.inside(x, y, z, shape, g, EPS)) == c, (shape, g, (x, y, z))
            count += c
    assert count > 0


@pytest.mark.parametrize('shape, g', [
    (51, [-1, 1, 0, 0, 1, 1, 0, 0]), (52, [-1, 1, 0, 0, 1, 1, 0, 0]), (53, [-1, 1, 0, 0, 1, 1, 0, 0]),
    (41, [-1, 1, 0, 0, 1, 1, 0, 0]), (2, [0, 0, -1, 1, -1, 1, 0, 0]), (11, [-1, 1, 0, 0, -1, 1, 0, 0])])
def test_inside_zero_size(clib, shape, g):
    # 先の尖った円錐の先端など、断面の大きさが 0 になる点 (以前は ZeroDivisionError)
    g = np.array(g, 'f8')
    axis = np.linspace(-1, 1, 5)
    for x in axis:
        for y in axis:
            for z in axis:
                c = bool(clib.ingeometry(x, y, z, shape, g.ctypes.data, EPS))
                assert bool(geometry.inside(x, y, z, shape, g, EPS)) == c


@pytest.mark.parametrize('shape', input_data._SHAPES)
def test_lines(clib, shape):
    rng = np.random.default_rng(100 + shape)
    g = np.array([random_shape(rng, shape, n % 2 == 1) for n in range(6)])
    ig = np.array([[n + 2, shape] for n in range(6)], 'i4')
    gline, mline = geometry.lines(ig, g)

    shapes, ids = ig[:, 1].copy(), ig[:, 0].copy()
    args = [6, shapes.ctypes.data, ids.ctypes.data, g.ctypes.data]
    n = clib.geomlines(0, *args, None, None, EPS)
    cg, cm = np.zeros((n, 2, 3)), np.zeros(n, 'i4')
    clib.geomlines(1, *args, cg.ctypes.data, cm.ctypes.data, EPS)

    if shape in (2, 11, 12, 13, 51, 52, 53):
        # 円の分割数が違う (C 版 72、Python 版 36) ので、Python 版の線分の両端が、
        # C 版では 1 本または続いた 2 本の線分で結ばれていることを見る
        for m in range(2, 8):
            py, c = gline[mline == m].reshape(-1, 3), cg[cm == m].reshape(-1, 3)
            node = [int(np.argmax(np.abs(c - v).max(axis=1) < 1e-9)) for v in np.concatenate((c, py))]
            near = np.eye(len(c), dtype=int)
            for a, b in zip(node[0:len(c):2], node[1:len(c):2]):
                near[a, b] = near[b, a] = 1
            near = near @ near
            assert all(near[a, b] for a, b in zip(node[len(c)::2], node[len(c) + 1::2]))
            assert len(py) > 0
            assert max(np.abs(c - v).max(axis=1).min() for v in py) < 1e-9
            assert np.allclose(py.min(axis=0), c.min(axis=0)) and np.allclose(py.max(axis=0), c.max(axis=0))
        return

    def as_set(lines, ids):
        ends = [sorted(tuple(np.round(p, 9) + 0.0) for p in line) for line in lines]
        return sorted({(int(m), tuple(e)) for e, m in zip(ends, ids) if e[0] != e[1]})
    assert as_set(gline, mline) == as_set(cg, cm)
