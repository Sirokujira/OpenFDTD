# -*- coding: utf-8 -*-
"""S パラメーター・結合度・入力インピーダンスの 0 割り : C 版 (d_div) と同じく、分母が 0 のときだけ 0 にする"""

import cmath

import numpy as np

import sol.dft
import sol.feed
import sol.input_setup
import sol.point

DT = 1e-11
NT = 100
FREQ = np.array([1e9, 2e9])
RNG = np.random.default_rng(1)


def spectrum(v, f):
    return sum(v[n] * cmath.exp(-2j * cmath.pi * f * n * DT) for n in range(NT))


def test_spara_with_zero_neighbour():
    """観測点 1 の隣 (1+) が導体の中でも S11, S21 は決まる (以前は 0 と出力していた)"""
    v = RNG.standard_normal((4, NT))
    v[2] = 0                                                # 1+
    s = sol.point.calcSpara({'dt': DT}, np.zeros((4, 4), 'i4'), FREQ, v, NT)
    for m, f in enumerate(FREQ):
        v1, vm = spectrum(v[0], f), spectrum(v[3], f)
        g = (vm / v1 + cmath.sqrt((vm / v1)**2 - 4)) / 2    # exp(+gd) : g + 1/g = (V1+ + V1-) / V1
        if g.imag < 0:
            g = 1 / g
        # V1+ = E+ / g + E- g = 0,  V1- = E+ g + E- / g
        ep = vm / (g - g**-3)
        assert np.allclose(s[:, m], [-g**-2, spectrum(v[1], f) / ep])


def test_zero_denominator():
    v = RNG.standard_normal((3, NT))
    zero = np.zeros((1, NT))
    c = sol.point.calcCoupling({'dt': DT}, np.zeros((1, 4)), np.zeros((3, 4)), FREQ, zero, v, NT)
    z, _ = sol.feed.calcZin({'dt': DT}, np.full((1, 9), 50.0), FREQ, v[:1], zero, NT)
    assert not c.any() and not z.any()


def test_no_frequency1():
    """空の配列を返す (None を返すと ofd.npz が読めなくなる)"""
    v, none = np.zeros((3, NT)), np.empty(0)
    assert sol.point.calcSpara({'dt': DT}, np.zeros((3, 4)), none, v, NT).shape == (0, 0)
    assert sol.point.calcCoupling({'dt': DT}, np.zeros((1, 4)), np.zeros((3, 4)), none, v[:1], v, NT).shape == (0, 0, 0)


def test_index_on_boundary():
    """端の節点を選び、幅は端のセルの幅にする (以前は 1 セル内側にずれていた)"""
    n = [np.array([0, 1, 3, 6.]) * s for s in (1, 10, 100)]
    c = [(a[1:] + a[:-1]) / 2 for a in n]
    for idir in range(3):
        for end, width in ((0, 1), (3, 3)):
            ijk, d = sol.input_setup._index_length(idir, [a[end] for a in n], *n, *c)
            cell = min(end, 2)
            assert ijk == [cell if m == idir else end for m in range(3)]
            assert np.allclose(d, [width, 10 * width, 100 * width])
