"""在整段耦合的中点用严格相似变换逐一隔离低谱的复分支。"""

from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb

prior = run_path(str(Path(__file__).with_name("ch39-shell-joint-holdouts.py")))
model = prior["model"]
center = arb(1)/200
radius = arb(1)/20


def transformed_pencil(scale, zero, far):
    base, diagonal = model["density_kernel"](scale, zero, far)
    a = acb_mat(base)
    size = a.nrows()
    d = acb_mat(size, size)
    for i, value in enumerate(diagonal):
        d[i, i] = value
        a[i, i] += center*value
    # 浮点本征向量只用于选择基。区间求逆和两个矩阵乘积认证实际变换。
    approx = np.array([[complex(a[i, j]) for j in range(size)] for i in range(size)])
    _, vectors = np.linalg.eigh(approx)
    basis = acb_mat([[acb(complex(v)) for v in row] for row in vectors])
    inverse = basis.inv()
    return inverse*a*basis, inverse*d*basis


def discs(matrix):
    return [(matrix[i, i], sum(abs(matrix[i, j]).upper() for j in range(matrix.ncols()) if j != i))
            for i in range(matrix.nrows())]


def verify():
    margin = arb(1)
    shift = arb(0)
    for scale, grids in zip((37257, 78597), prior["options"]):
        for grid, zero in product(grids, range(35, 44)):
            t, v = map(discs, transformed_pencil(scale, zero, grid))
            for i, ((a, ea), (b, eb)) in enumerate(zip(t[:9], v[:9])):
                assert a.real-ea > 1 and a.real+ea < 16
                if i < 8:
                    assert a.real+ea < t[i+1][0].real-t[i+1][1]
                delta = 2*ea+radius*(abs(b)+eb)
                shift = max(shift, delta.upper())
                for j in range(i+1, len(t)):
                    aj, ej = t[j]
                    bj, fj = v[j]
                    distance = abs(a-aj)-ea-ej-radius*(abs(b-bj)+eb+fj)
                    margin = min(margin, distance.lower())
            assert all(a.real-e > 100000 for a, e in t[9:])
    assert margin > arb(".00005") and shift < arb(".008")
    print("复圆盘半径、低根 Gershgorin 圆盘与其余圆盘的共同分隔", radius, margin)
    print("每支低根相对实中心值的最大位移上界", shift)


if __name__ == "__main__":
    verify()
