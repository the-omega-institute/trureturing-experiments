"""八层反周期 Higgs 的闭路谱隙、单元估计及试探场证书。"""
from collections import Counter
from itertools import combinations_with_replacement, permutations, product
from math import factorial, prod

import sympy as sp


def lattice_certificate():
    # 八层周期商的局部平行标架在高度跨缝时以 -I 过渡。
    def vertex(x):
        turns, h = divmod(x[0] - x[1], 8)
        return h, (x[1] + 4*turns) % 4, x[2] % 4, x[3] % 4

    starts = Counter()
    for h, b, c, d in product(range(8), range(4), range(4), range(4)):
        for order in permutations(range(4)):
            x = [h + b, b, c, d]
            heights = [h]
            for axis in order:
                if axis == 0:
                    starts[vertex(x)] += 1
                x[axis] += 1
                heights.append(x[0] - x[1])
            assert max(heights) - min(heights) == 1
    assert len(starts) == 512 and set(starts.values()) == {24}
    shift = sp.zeros(8)
    for i in range(7):
        shift[i, i + 1] = 1
    shift[7, 0] = -1
    assert shift**8 == -sp.eye(8)
    gap = 2*sp.eye(8) - shift - shift.T - sp.Rational(3, 20)*sp.eye(8)
    assert all(gap[:j, :j].det() > 0 for j in range(1, 9))


def cell_certificate():
    # 齐次二次重心单项式在四单纯形归一体积测度下的 Gram 矩阵。
    basis = list(combinations_with_replacement(range(5), 2))

    def entry(i, j):
        indices = basis[i] + basis[j]
        numerator = factorial(4) * prod(factorial(indices.count(k)) for k in range(5))
        return sp.Rational(numerator, factorial(8))

    def evaluation(point):
        return sp.Matrix([point[i]*point[j] for i, j in basis])

    inverse = sp.Matrix(15, 15, entry).inv()
    p = evaluation((1, 0, 0, 0, 0))
    q = evaluation((0, 1, 0, 0, 0))
    mid = evaluation((sp.S.Half, sp.S.Half, 0, 0, 0))
    difference = 2*p + 2*q - 4*mid
    test = sp.Rational(20, 3)*difference - p
    assert (test.T*inverse*test)[0] == 106625

    # cos(π/8)>47/51 等价于正数的两次有理平方比较。
    cosine_lower = sp.Rational(47, 51)
    radical_lower = 4*cosine_lower**2 - 2
    assert radical_lower > 0 and radical_lower**2 < 2
    assert (1 - cosine_lower)/(3 + cosine_lower) == sp.Rational(1, 50)


if __name__ == "__main__":
    lattice_certificate()
    cell_certificate()
    print("每个顶点作为所选边起点恰有 24 次。反周期平方差谱隙大于 3/20。")
    print("单元对偶范数平方为 106625，旋转试探场的相对势代价小于 1/2500。")
