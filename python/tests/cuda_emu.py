# -*- coding: utf-8 -*-
"""
cuda_emu.py : GPU の無い環境で sol_cuda/ のカーネルを走らせる numba.cuda の代用層

使い方 : python python/tests/cuda_emu.py [-reverse] <ofd.py の引数 (-gpu を付ける)>

カーネル関数の本体をそのまま取り出し、cuda.grid() を番地のループに置き換えて CPU 用に
コンパイルする。C 版の tests/gpu_emu/ と同じ考えで、次のものはエラーで止まる。
  - host の配列をカーネルに渡す、device の配列を host 側で読み書きする
  - 配列の範囲外の参照 (負の添字の回り込みは numba の仕様どおり通る)
  - 大きさが 0 の起動 (実機では cuLaunchKernel が失敗する)
-reverse は番地を逆順に回す。各番地が独立なら結果は変わらない。

実機の丸め・同時実行の競合・ドライバは見られないので、実機での確認の代わりにはならない。
"""

import ast
import inspect
import os
import runpy
import sys
import textwrap
import types

import numba
import numpy as np

REVERSE = False
launched = set()   # 起動したカーネル


class DeviceArray:
    """device メモリ。host 側からは形しか見えない"""

    def __init__(self, src):
        self._data = np.array(src)   # 0 次元の None も実機と同じく作れるが、カーネルには渡せない
        self.shape, self.dtype, self.size = self._data.shape, self._data.dtype, self._data.size

    def copy_to_host(self, ary=None):
        if ary is None:
            return self._data.copy()
        if ary.shape != self.shape or ary.dtype != self.dtype:
            raise ValueError('copy_to_host : %s %s -> %s %s' % (self.shape, self.dtype, ary.shape, ary.dtype))
        ary[...] = self._data
        return ary

    def _denied(self, *_):
        raise RuntimeError('device array is accessed from host')

    __getitem__ = __setitem__ = __array__ = __iter__ = __len__ = _denied


class _Grid(ast.NodeTransformer):
    """x, y, z = cuda.grid(n) を x, y, z = (_g0, _g1, _g2) にする"""

    ndim = 0

    def visit_Call(self, node):
        self.generic_visit(node)
        if ast.unparse(node.func) == 'cuda.grid':
            self.ndim = node.args[0].value
            g = [ast.Name('_g%d' % i, ast.Load()) for i in range(self.ndim)]
            return g[0] if self.ndim == 1 else ast.Tuple(g, ast.Load())
        return node


class Kernel:
    def __init__(self, func):
        self.func, self.driver = func, None
        self.name = '%s.%s' % (func.__module__, func.__name__)

    def _compile(self):
        tree = ast.parse(textwrap.dedent(inspect.getsource(self.func)))
        body = tree.body[0]
        body.decorator_list = []
        grid = _Grid()
        grid.visit(body)
        args = [a.arg for a in body.args.args]
        body.args.args = [ast.arg('_g%d' % i) for i in range(grid.ndim)] + body.args.args
        ast.fix_missing_locations(tree)
        # カーネルと同じ名前空間 (math, sol_cuda.planewave, _volt など) で評価する
        ns = dict(self.func.__globals__)
        exec(compile(tree, inspect.getsourcefile(self.func), 'exec'), ns)
        ns['_kernel'] = numba.njit(boundscheck=True)(ns[self.func.__name__])
        src = 'def _driver(_n, _r, %s):\n' % ', '.join(args)
        for i in reversed(range(grid.ndim)):
            pad = '    ' * (grid.ndim - i)
            src += '%sfor _i%d in range(_n[%d]):\n' % (pad, i, i)
            src += '%s    _g%d = _n[%d] - 1 - _i%d if _r else _i%d\n' % (pad, i, i, i, i)
        src += '%s_kernel(%s)\n' % ('    ' * (grid.ndim + 1),
                                    ', '.join(['_g%d' % i for i in range(grid.ndim)] + args))
        exec(src, ns)
        self.ndim, self.driver = grid.ndim, numba.njit(ns['_driver'])

    def __getitem__(self, config):
        grid, block = (c if isinstance(c, tuple) else (c,) for c in config)

        def launch(*args):
            if self.driver is None:
                self._compile()
            if len(grid) != self.ndim or len(block) != self.ndim or min(grid + block) < 1:
                raise ValueError('%s : invalid launch %s %s' % (self.name, grid, block))
            for a in args:
                if isinstance(a, np.ndarray) and a.ndim > 0:
                    raise RuntimeError('%s : host array is passed to kernel' % self.name)
            launched.add(self.name)
            self.driver(tuple(g * b for g, b in zip(grid, block)), REVERSE,
                        *[a._data if isinstance(a, DeviceArray) else a for a in args])
        return launch


def jit(func=None, device=False, **_):
    def deco(f):
        return numba.njit(f) if device else Kernel(f)
    return deco if func is None else deco(func)


def reduce(func):
    def call(ary):
        data, total = ary._data, ary._data.dtype.type(0)
        # 実機と同じく単精度のまま足す。桁落ちを避けるため 2 つずつ畳む
        while data.size > 1:
            if data.size % 2:
                total, data = func(total, data[-1]), data[:-1]
            data = func(data[0::2], data[1::2])
        return func(total, data[0]) if data.size else total
    return call


def grid(_):
    raise RuntimeError('cuda.grid is called from host')


def install():
    mod = types.ModuleType('numba.cuda')
    mod.jit, mod.reduce, mod.grid = jit, reduce, grid
    mod.to_device, mod.synchronize = DeviceArray, lambda: None
    numba.cuda = sys.modules['numba.cuda'] = mod


if __name__ == '__main__':
    argv = sys.argv[1:]
    if argv[:1] == ['-reverse']:
        REVERSE = True
        argv = argv[1:]
    install()
    ofd = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'ofd.py')
    sys.path.insert(0, os.path.dirname(ofd))
    sys.argv = [ofd] + argv
    runpy.run_path(ofd, run_name='__main__')
    print('cuda_emu : %d kernels' % len(launched))
    for name in sorted(launched):
        print('cuda_emu kernel', name)
