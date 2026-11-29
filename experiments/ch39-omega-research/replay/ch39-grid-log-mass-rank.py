"""十二张细分网格在第35至46枚零点上的九层对数质量漂移秩。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, ctx

base = run_path(str(Path(__file__).with_name("ch39-six-moving-thresholds.py")))


def distance_to_singularity(matrix):
    size = matrix.nrows()
    middle = arb_mat([[matrix[i,j].mid() for j in range(size)] for i in range(size)])
    inverse = middle.inv()
    identity = inverse*matrix
    residual = max(sum(abs(identity[i,j]-int(i==j)) for j in range(size)).upper()
                   for i in range(size))
    assert residual < 1
    # 逐元素最大范数下到奇异集合的距离是 Lipschitz 常数一的函数。
    deviations = [abs(a-b).upper() for a,b in zip(matrix.entries(), middle.entries())]
    error = max(deviations)
    norms = []
    for signs in product((-1,1), repeat=size-1):
        vertex = arb_mat([[s] for s in (1,)+signs])
        norms.append(sum(abs(x) for x in (inverse*vertex).entries()))
    lower = 1/max(v.upper() for v in norms)-error
    upper = 1/max(v.lower() for v in norms)+error
    return lower, upper, residual


def verify():
    grids = base["grids"](37257,(632,804)) + base["grids"](78597,(632,724,804))
    totals = {}
    for grid, h in product(grids,range(35,47)):
        levels = base["spectrum"](grid[0],h,grid[1])
        assert all(0 < v < 1024 for v in levels[:9]) and all(v > 1024 for v in levels[9:])
        totals[grid,h] = sum(v.log() for v in levels[:9])/2
    ref = grids[0]
    drift = [[totals[g,h]-totals[g,35]-totals[ref,h]+totals[ref,35]
              for h in range(36,47)] for g in grids[1:]]
    with ctx.workprec(768):
        for size in (2,3,6,11):
            matrix = arb_mat([row[:size] for row in drift[:size]])
            lower, upper, residual = distance_to_singularity(matrix)
            assert lower > 0
            print("子阵阶数、距离下上界、预条件残差上界", size,
                  lower.lower().str(9), upper.upper().str(9), residual.str(5))


if __name__ == "__main__":
    verify()
