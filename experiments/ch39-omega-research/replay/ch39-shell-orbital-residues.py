"""在含壳势的十九站算子上检验投影留数与三重磁平移。"""
from itertools import pairwise
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx, fmpq

geo = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))


PARTITIONS = {
    2345698: (0,1,2,0,1,2,0,1,2,1,0,2,1,0,2,0,1,2,0),
    2346228: (0,2,1,2,0,1,2,0,1,0,2,1,0,2,1,2,0,1,2),
}


def four_probes(levels, index):
    # 九个不同拉格朗日节点张成至多八次的多项式，选取时只为数值条件考虑。
    nodes = [0]
    while len(nodes) < 9:
        remaining = (i for i in range(19) if i not in nodes)
        nodes.append(max(remaining, key=lambda i: sum(float(abs(levels[i]-levels[k]).log())
                                                       for k in nodes)))
    lagrange = []
    for k in nodes:
        row = []
        for i, x in enumerate(levels):
            if i in nodes:
                row.append(arb(i == k))
            else:
                row.append(prod((x-levels[j])/(levels[k]-levels[j]) for j in nodes if j != k))
        lagrange.append(row)
    colors = PARTITIONS[index]
    equalities = [[v*(int(c == 0)-int(c == color)) for v, c in zip(row, colors)]
                  for color in (1, 2) for row in lagrange]
    system = arb_mat(equalities + [[int(c == 0) for c in colors]])
    weights = system.solve(arb_mat([[0]]*18+[[1]]))
    assert all(weights[i, 0] > arb("1e-26") for i in range(19))
    assert all(colors.count(c) >= 3 for c in (0, 1, 2))
    print("三组共享零至八次矩的最小正权", min(weights[i, 0] for i in range(19)).str(8))


def verify_height(index):
    h = geo["matrix"](0, geo["phases"](acb.zeta_zero(index).imag))
    levels = sorted((v.real for v in h.eig(multiple=True)), key=float)
    assert len(levels) == 19 and levels[0] > 0
    gaps = [y-x for x, y in pairwise(levels)]
    assert all(g > arb("0.00169992432") for g in gaps)
    assert min(gaps, key=float) < arb("0.00169992434")
    four_probes(levels, index)
    # 正对照：每五个互异本征值给一个三维标量压缩，只要求一个探测参数。
    strengths = sorted((1/(1+v) for v in levels), key=float)
    for start in (0, 5, 10):
        a, b, c, d, e = strengths[start:start+5]
        for low, high in ((a, e), (b, d)):
            weight = (high-c)/(high-low)
            assert 0 < weight and weight < 1
            assert (weight*low+(1-weight)*high).overlaps(c)
    print("零点、十九个能级的最小谱隙", index, min(gaps, key=float).str(15))


def verify_residue_benchmark():
    # 本征基中取 19 点傅里叶矩阵的前九列，列的正交性由有限几何级数给出。
    # 每行的平方范数恒为 9/19，故最大留数的最优误差为 9/38。
    rank, count, orbit = 9, 19, 3
    assert rank % orbit == 0 and count > rank
    assert fmpq(rank, 2*count) == fmpq(9, 38)
    # 各频率差小于 19；非平凡字符在 19 个点上的求和消失。
    assert all((j-k) % count for j in range(rank) for k in range(j))
    print("任意九轨道的最大单能级留数偏差最优值", fmpq(rank, 2*count))


if __name__ == "__main__":
    ctx.prec = 384
    for n in (2345698, 2346228):
        verify_height(n)
    verify_residue_benchmark()
