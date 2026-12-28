# -*- coding: utf-8 -*-
"""
sol/input_data.py : 入力データの解釈

C 版の input_data() (sol/input_data.c) と同じ約束を確かめる。期待値は書いた .ofd の値と、
C 版のテスト (tests/test_input.c) が固定している約束から取る。
  - 空行・コメント・CRLF・小文字の方向を受け付ける (空行では以前 IndexError)
  - frequency1 / frequency2 は省略できる (以前は None のまま進んで TypeError)
  - 最大反復回数は nout の倍数に切り上げる (以前は切り捨て)
  - 対応していない tpa / waveamp と入力の誤りは ValueError
    (以前は無視して、TPA の無い別の計算を最後まで走らせていた)
  - キーと = の間の空白、`end` の後の行、項目の足りない solver / frequency の行、UTF-8 以外の
    文字のコメントは、C 版と同じに扱う
"""

import glob
import os

import numpy as np
import pytest

import sol.input_data as input_data

BASE = [
    'OpenFDTD 4 2',
    'title = base case',
    'xmesh = -0.05 10 -0.0125 6 0.0125',
    'ymesh = -0.04 8 0.04',
    'zmesh = 0 5 0.02',
    'feed = Z 0 0 0.01 1.5 2e-10 75',
    'frequency1 = 2e9 3e9 10',
    'frequency2 = 2.5e9 2.5e9 0',
    'solver = 100 10 1e-3',
]

NAMES = ('Nx', 'Ny', 'Nz', 'Xn', 'Yn', 'Zn', 'iMaterial', 'fMaterial', 'iGeometry', 'fGeometry',
         'iFeed', 'fFeed', 'iPoint', 'fPoint', 'iInductor', 'fInductor', 'Freq1', 'Freq2')


def parse(tmp_path, lines, eol='\n'):
    fn = tmp_path / 'a.ofd'
    fn.write_bytes((eol.join(lines + ['end']) + eol).encode('utf-8'))
    Parm = input_data.const()
    return Parm, dict(zip(NAMES, input_data.read(str(fn), Parm)))


def without(key):
    return [s for s in BASE if not s.startswith(key)]


def test_base(tmp_path):
    Parm, d = parse(tmp_path, BASE)
    assert Parm['title'] == 'base case'
    assert (d['Nx'], d['Ny'], d['Nz']) == (16, 8, 5)
    assert np.allclose(d['Xn'][[0, 10, 16]], [-0.05, -0.0125, 0.0125], atol=1e-15)
    assert d['iFeed'][0, 0] == 2
    assert np.allclose(d['fFeed'][0, :6], [0, 0, 0.01, 1.5, 2e-10, 75])
    assert np.allclose(d['Freq1'], np.linspace(2e9, 3e9, 11))
    assert list(d['Freq2']) == [2.5e9]
    assert Parm['solver'] == [100, 10, 1e-3]


@pytest.mark.parametrize('eol', ['\n', '\r\n'])
def test_blank_and_comment_lines(tmp_path, eol):
    lines = [BASE[0], ''] + BASE[1:3] + ['   ', '# xmesh = 0 1 1'] + BASE[3:]
    _, d = parse(tmp_path, lines, eol)
    assert (d['Nx'], d['Ny'], d['Nz']) == (16, 8, 5)


def test_lower_case_direction(tmp_path):
    _, d = parse(tmp_path, without('feed') + ['feed = y 0 0 0.01 1 0 50', 'point = x 0 0 0.01 +Y'])
    assert d['iFeed'][0, 0] == 1
    assert d['iPoint'][0, 0] == 0


@pytest.mark.parametrize('key, name', [('frequency1', 'Freq1'), ('frequency2', 'Freq2')])
def test_frequency_is_optional(tmp_path, key, name):
    _, d = parse(tmp_path, without(key))
    assert len(d[name]) == 0


@pytest.mark.parametrize('solver, maxiter', [('95 10', 100), ('100 10', 100), ('5 50', 50)])
def test_maxiter_is_rounded_up(tmp_path, solver, maxiter):
    Parm, _ = parse(tmp_path, without('solver') + ['solver = %s 1e-3' % solver])
    assert Parm['solver'][0] == maxiter


def test_material_geometry_load(tmp_path):
    _, d = parse(tmp_path, BASE + [
        'material = 1 2.5 0.01 1.5 0.02',
        'material = 2 5.5 1.1 2.2 3.3',
        'geometry = 2 1 0 1 2 3 4 5',
        'geometry = 3 53 0 1 2 3 4 5 6 7',
        'load = X 0 0 0.01 R 50',
        'load = Z 0 0 0.01 L 1e-9'])
    assert list(d['iMaterial'][2:4]) == [1, 2]
    assert np.allclose(d['fMaterial'][2, :4], [2.5, 0.01, 1.5, 0.02])
    assert np.allclose(d['fMaterial'][3, 4:8], [5.5, 1.1, 2.2, 3.3])
    assert d['iGeometry'][:2].tolist() == [[2, 1], [3, 53]]
    assert np.allclose(d['fGeometry'][0, :6], range(6))
    assert np.allclose(d['fGeometry'][1], range(8))
    # R は等価な物体、L はインダクターになる
    assert d['iGeometry'][2].tolist() == [4, 90]
    assert len(d['iInductor']) == 1


@pytest.mark.parametrize('lines', [
    BASE + ['tpa = 1 424'],
    BASE + ['waveamp = 1e8'],
    BASE + ['geometry = 1 61 0 1 0 1 0 1'],
    BASE + ['geometry = 9 1 0 1 0 1 0 1'],
    BASE + ['planewave = 90 0 1'],
    BASE[:2] + ['planewave = 90 0 1'] + BASE[2:],     # 順番によらない
    BASE + ['load = Z 0 0 0.01 Q 50'],
    BASE + ['load = Z 0 0 0.01 C 0'],
    BASE + ['load = Z 0 0 0.01 L 0'],
    BASE + ['geometry = 2 1 0 1 2 3 4 5', 'load = Z 0 0 0.01 R 50'],     # 負荷の分の番号は使えない
    without('feed') + ['planewave = 90 0 3'],
    BASE + ['material = 1 -2 0 1 0'],
    BASE + ['material = 1 2 0 1 -1'],
    BASE + ['material = 2 0 0 1 1'],
    BASE + ['geometry = 1 51 0 1 2 3 4 5'],
    BASE + ['geometry = 1 1 0 1 2 3 4'],
    BASE + ['frequency1 = 2e9 3e9 -1'],
    without('feed'),
    without('xmesh'),
    without('xmesh') + ['xmesh = 0 0 1'],
    without('solver') + ['solver = 100 0 1e-3'],
    [s for s in BASE if not s.startswith(('feed', 'frequency'))] + ['planewave = 90 0 1'],
    ['OpenTHFD 4 2'] + BASE[1:],
    ['OpenFDTD 3 0'] + BASE[1:],
])
def test_invalid_input_raises(tmp_path, lines):
    with pytest.raises(ValueError):
        parse(tmp_path, lines)


def test_spaces_and_lines_after_end(tmp_path):
    extra = ['geometry = 1 1 0 1 2 3 4 5', 'point = X 0 0 0.01 +Y', 'load = z 0 0 0.01 r 50']
    _, d = parse(tmp_path, BASE + extra)
    lines = [s.replace(' = ', '\t=  ') for s in BASE + extra] + ['end'] + extra + ['feed = Z 0 0 0 1 0 50']
    _, e = parse(tmp_path, lines)
    for name in NAMES:
        assert np.array_equal(d[name], e[name]), name
    assert (len(d['iGeometry']), len(d['iPoint']), len(d['iFeed'])) == (2, 3, 1)


@pytest.mark.parametrize('rcl', ['r', 'c', 'l'])
def test_lower_case_load(tmp_path, rcl):
    _, d = parse(tmp_path, BASE + ['load = z 0 0 0.01 %s 1e-9' % rcl])
    _, e = parse(tmp_path, BASE + ['load = Z 0 0 0.01 %s 1e-9' % rcl.upper()])
    assert len(d['iGeometry']) + len(d['iInductor']) == 1
    assert all(np.array_equal(d[name], e[name]) for name in NAMES)


def test_load_order(tmp_path):
    """負荷 (R / C) は、書いた順番によらず、物性値と物体の後に並ぶ"""
    load = ['load = Z 0 0 0.01 R 0']
    rest = ['material = 1 4 0.1 1 0', 'geometry = 2 1 0 1 2 3 4 5']
    _, d = parse(tmp_path, BASE + rest + load)
    _, e = parse(tmp_path, BASE[:2] + ['', '# comment'] + load + BASE[2:] + rest)
    assert all(np.array_equal(d[name], e[name]) for name in NAMES)
    assert d['iGeometry'].tolist() == [[2, 1], [3, 92]]


def test_comment_before_header(tmp_path):
    _, d = parse(tmp_path, BASE)
    _, e = parse(tmp_path, ['# comment', ''] + BASE)
    assert all(np.array_equal(d[name], e[name]) for name in NAMES)


def test_short_lines_are_ignored(tmp_path):
    Parm, d = parse(tmp_path, without(('solver', 'frequency')) + ['solver = 100 50', 'frequency1 = 2e9 3e9'])
    assert Parm['solver'] == [3000, 50, 1e-3]       # 既定値は C 版と同じ
    assert len(d['Freq1']) == 0


def test_material_type_and_extra_values(tmp_path):
    _, d = parse(tmp_path, BASE + ['material = 3 2 0 1 0', 'geometry = 2 1 0 1 2 3 4 5 6'])
    assert d['iMaterial'][2] == 1 and list(d['fMaterial'][2, :4]) == [1, 0, 1, 0]
    assert list(d['fGeometry'][0]) == [0, 1, 2, 3, 4, 5, 0, 0]


def test_non_utf8_text(tmp_path):
    fn = tmp_path / 'a.ofd'
    fn.write_bytes('\n'.join([BASE[0], '# 平面'] + BASE[1:] + ['end']).encode('cp932'))
    assert input_data.read(str(fn), input_data.const())[0] == 16


DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data')


def test_all_samples_are_readable():
    """data/ の全 .ofd (benchmark を含む) を読む。tpa を使うものだけがエラーになる"""
    files = sorted(glob.glob(os.path.join(DATA, '*', '*.ofd')))
    assert len(files) > 30
    for fn in files:
        with open(fn, encoding='utf-8') as fp:
            tpa = any(s.startswith(('tpa', 'waveamp')) for s in fp)
        try:
            Nx, Ny, Nz = input_data.read(fn, input_data.const())[:3]
        except ValueError:
            assert tpa, fn
        else:
            assert not tpa and min(Nx, Ny, Nz) > 0, fn
