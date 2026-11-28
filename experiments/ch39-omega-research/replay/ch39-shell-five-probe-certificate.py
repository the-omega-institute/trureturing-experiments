"""十个九次实多项式排除共享到九阶矩的三维标量编码。"""
from itertools import pairwise
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

geo = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
# 正整数系数、归一站的谱序号、九个多项式根的谱序号。均从零编号。
CERTIFICATES = {
    2345698: (
        (68462, 17, (0, 1, 2, 7, 8, 11, 12, 15, 18)),
        (141393, 13, (0, 1, 2, 7, 8, 11, 14, 17, 18)),
        (198456, 14, (0, 2, 3, 6, 7, 9, 10, 13, 16)),
        (191279, 11, (0, 2, 3, 6, 7, 9, 12, 15, 16)),
        (54076, 2, (0, 3, 7, 8, 11, 12, 15, 16, 18)),
        (34593, 8, (1, 4, 5, 7, 9, 11, 12, 15, 16)),
        (57772, 0, (1, 4, 6, 8, 9, 11, 12, 15, 16)),
        (171726, 18, (2, 3, 5, 6, 8, 10, 13, 14, 17)),
        (36892, 6, (2, 3, 5, 8, 11, 12, 15, 16, 18)),
        (45350, 3, (2, 5, 7, 8, 11, 12, 15, 16, 18)),
    ),
    2346228: (
        (38689, 17, (0, 1, 2, 3, 4, 11, 12, 15, 18)),
        (76931, 13, (0, 1, 2, 3, 4, 11, 14, 17, 18)),
        (130193, 14, (0, 2, 3, 6, 7, 9, 10, 13, 16)),
        (115604, 11, (0, 2, 3, 6, 7, 9, 12, 15, 16)),
        (38830, 8, (0, 2, 3, 6, 9, 11, 12, 15, 16)),
        (200687, 2, (0, 3, 6, 7, 11, 12, 15, 16, 18)),
        (189259, 2, (1, 4, 6, 8, 9, 11, 12, 15, 16)),
        (156721, 18, (2, 3, 5, 6, 8, 10, 13, 14, 17)),
        (11645, 6, (2, 3, 5, 8, 11, 12, 15, 16, 18)),
        (41441, 3, (2, 5, 7, 8, 11, 12, 15, 16, 18)),
    ),
}


def verify(index, lower):
    h = geo["matrix"](0, geo["phases"](acb.zeta_zero(index).imag))
    levels = sorted((z.real for z in h.eig(multiple=True)), key=float)
    assert len(levels) == 19 and all(x < y for x, y in pairwise(levels))
    gaps = [[x-y for y in levels] for x in levels]
    scale = [1/abs(prod(row[j] for j in range(19) if j != i)).sqrt()
             for i, row in enumerate(gaps)]
    total = [arb(0) for _ in levels]
    for weight, pivot, roots in CERTIFICATES[index]:
        assert weight > 0 and len(set(roots)) == 9 and pivot not in roots
        values = [arb(0) if i in roots else prod(gaps[i][j] for j in roots)
                  for i in range(19)]
        assert all(values[i] > 0 or values[i] < 0 for i in range(19) if i not in roots)
        if sum(x > 0 for x in values) > 2:
            values = [-x for x in values]
        assert sum(x > 0 for x in values) <= 2
        norm = scale[pivot]*abs(values[pivot])
        for i, value in enumerate(values):
            total[i] += weight*value*scale[i]/(10**6*norm)
    assert all(x > arb(lower) for x in total)
    print("零点、九次多项式数、加权谱点上的严格正下界", index, len(CERTIFICATES[index]), lower)


if __name__ == "__main__":
    ctx.prec = 384
    verify(2345698, "0.03459")
    verify(2346228, "0.01142")
