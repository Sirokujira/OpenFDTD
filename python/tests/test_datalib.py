# -*- coding: utf-8 -*-
"""
datalib/ofd_datalib.py : .ofd を作る Python API

書いた .ofd を本物の読み手 (sol/input_data.py と post/post_data.py) に通し、
API に渡した値がそのまま戻ることを確かめる。
"""

import importlib.util
import os

import numpy as np
import pytest

import sol.input_data as input_data

pytest.importorskip('matplotlib').use('Agg')
import post.post_data as post_data

PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'datalib', 'ofd_datalib.py')


@pytest.fixture
def ofd():
    # 設定をモジュール変数に持つので、テストごとに読み直す
    spec = importlib.util.spec_from_file_location('ofd_datalib_test', PATH)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.xsection(-0.05, 10, -0.0125, 6, 0.0125)
    mod.ysection(-0.04, 8, 0.04)
    mod.zsection(0.0, 5, 0.02)
    mod.solver(300, 25, 2.5e-4)
    return mod


def test_solver_keys(ofd, tmp_path):
    ofd.title('datalib')
    ofd.material(2.34567891, 0.0123456789, 1.5, 0.25)
    ofd.material_dispersion(5.5, -1.25e16, 2.5e14, -3.75e15)
    ofd.geometry(2, 1, -0.031, -0.011, -0.021, 0.022, 0.003, 0.013)
    ofd.geometry_array(3, 43, [0.001, 0.016, -0.012, 0.011, 0.004, 0.005, 0.006, 0.007])
    ofd.feed('Z', -0.0125, 0.01, 0.006, 1.5, 2.5e-10, 75)
    ofd.load('Y', 0.0, 0.0, 0.004, 'L', 1.25e-8)
    ofd.point('Z', -0.0125, 0.02, 0.01, '-Y')
    ofd.rfeed(12.5)
    ofd.pml(7, 2.5, 1e-6)
    ofd.pbc(0, 0, 0)
    ofd.frequency1(1.93414489e9, 2.5e9, 4)
    ofd.frequency2(2.12345678e9, 2.2e9, 2)
    ofd.timestep(1.23456789e-12)
    ofd.pulsewidth(3.45678912e-10)
    fn = str(tmp_path / 'a.ofd')
    ofd.output(fn)

    P = input_data.const()
    (Nx, Ny, Nz, _, _, _, iM, fM, iG, fG, iF, fF, iP, fP, iL, fL, F1, F2) = input_data.read(fn, P)
    assert (Nx, Ny, Nz) == (16, 8, 5)
    assert P['title'] == 'datalib'
    assert P['solver'] == [300, 25, 2.5e-4]
    assert P['abc'] == [1, 7, 2.5, 1e-6]
    assert P['prop'] == 3
    # 9桁の値が丸まらない (以前は %g で 6 桁)
    tight = dict(rtol=1e-11, atol=0)
    assert np.allclose([P['rfeed'], P['dt'], P['tw']], [12.5, 1.23456789e-12, 3.45678912e-10], **tight)
    assert np.allclose(fM[2, :4], [2.34567891, 0.0123456789, 1.5, 0.25], **tight)
    assert np.allclose(fM[3, 4:8], [5.5, -1.25e16, 2.5e14, -3.75e15], **tight)
    assert iG.tolist() == [[2, 1], [3, 43]]
    assert np.allclose(fG[0, :6], [-0.031, -0.011, -0.021, 0.022, 0.003, 0.013], **tight)
    assert np.allclose(fG[1], [0.001, 0.016, -0.012, 0.011, 0.004, 0.005, 0.006, 0.007], **tight)
    assert np.allclose(fF[0, :6], [-0.0125, 0.01, 0.006, 1.5, 2.5e-10, 75], **tight)
    assert (iF[0, 0], iP[0, 0], iL[0, 0]) == (2, 2, 1)
    assert np.allclose(fP[0, :3], [-0.0125, 0.02, 0.01], **tight)
    assert np.allclose(fL[0, [0, 1, 2, 6]], [0, 0, 0.004, 1.25e-8], **tight)
    assert np.allclose(F1[[0, -1]], [1.93414489e9, 2.5e9], **tight)
    assert np.allclose(F2[[0, -1]], [2.12345678e9, 2.2e9], **tight)


def test_post_keys(ofd, tmp_path):
    ofd.plotyin(2, -11, 12, 3)
    ofd.plotfar0d(61.5, 62.5, 2, -51, 52, 8)    # 以前は角度が整数に切り捨てられていた
    ofd.plotfar1d('X', 72)
    ofd.plotfar1d('V', 36, 0)                   # 以前は 0 度の角度を書かず、C 版で入力エラー
    ofd.plotfar1d('H', 18, 44.5)
    ofd.far1dscale(-61, 62, 9)
    ofd.plotfar2d(18, 36)
    ofd.far2dscale(-71.5, 72.5, 4)
    ofd.plotnear1d('Ex', 'Y', 0.011, 0.012)
    ofd.plotnear2d('Hz', 'X', 0.015)
    ofd.near2dscale(-91, 92)                    # 以前は読み手が分割数も要求し、無視していた
    ofd.near2dzoom(0.21, 0.22, 0.23, 0.24)
    fn = str(tmp_path / 'a.ofd')
    ofd.output(fn)
    lines = open(fn, encoding='utf-8').read().split('\n')
    assert 'plotfar1d = V 36 0' in lines
    assert 'plotfar0d = 61.5 62.5 2 -51 52 8' in lines

    p = post_data.read(fn)
    assert p['yin'] == [2, -11, 12, 3]
    assert p['f0d'] == [61.5, 62.5, 2, -51, 52, 8]
    assert (p['f1ddir'], p['f1ddiv'], p['f1dangle']) == (['X', 'V', 'H'], [72, 36, 18], [0, 0, 44.5])
    assert p['f1dscale'] == [1, -61, 62, 9]
    assert p['f2d'] == [1, 18, 36]
    assert p['f2dscale'][:3] == [1, -71.5, 72.5]
    assert (p['n1dcompo'], p['n1ddir'], p['n1dpos']) == (['Ex'], [1], [[0.011, 0.012]])
    assert (p['n2dcompo'], p['n2ddir'], p['n2dpos']) == (['Hz'], [0], [0.015])
    assert p['n2dscale'] == [1, -91, 92, 20]
    assert p['n2dzoom'] == [1, 0.21, 0.22, 0.23, 0.24]


@pytest.mark.parametrize('f1, f2, funit', [
    ([2e9, 3e9], [], '[GHz]'), ([], [2e14], '[THz]'), ([], [], '[Hz]')])
def test_post_setup_without_frequency(tmp_path, f1, f2, funit):
    fn = tmp_path / 'b.ofd'
    fn.write_text('OpenFDTD 4 2\n\nplotiter = 1\nend\n')     # 空行も読み飛ばす
    p = post_data.read(str(fn))
    assert p['iter'] == 1
    p['source'] = 0
    assert post_data.setup(p, np.array(f1), np.array(f2))['funit'] == funit
