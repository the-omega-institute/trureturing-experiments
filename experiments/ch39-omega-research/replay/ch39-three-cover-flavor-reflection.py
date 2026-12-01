"""三盖反射的除子、归一化常数、群关系及三字符质量简并。"""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


def verify_functions():
    curve = run_path(str(Path(__file__).with_name("ch39-three-cover-spin-fourier-support.py")))
    add, neg = curve["add"], curve["negate"]
    q = (Q(0), Q(1))
    p = neg(add(q, q))
    shift = add(p, q)
    assert shift == neg(q)
    points = (p, q, None, shift)
    perm = [points.index(add(shift, neg(v))) for v in points]
    assert perm == [1, 0, 3, 2]
    div_f, div_x = (1, 2, -3, 0), (0, 1, -2, 1)
    div_g = tuple(a-b for a, b in zip(div_f, div_x))
    assert div_g == tuple(div_g[j] for j in perm)
    assert all(div_f[i]+div_f[j] == 3*div_g[i] for i,j in enumerate(perm))
    r = (Q(1), Q(1))
    other = add(shift, neg(r))
    assert other == (-1, 1)
    def f(point):
        x, y = point
        return y - 1 + x/2
    assert f(r)/r[0] == f(other)/other[0] == Q(1, 2)
    assert f(r)*f(other) / (f(r)/r[0])**3 == -2
    print("ι(R) =", curve["format_point"](other), "，g 不变，f·ι*f/g³ = −2")


def verify_actions():
    # 用每个未分歧纤维上的三个标签实现二面体关系。反射提升有三个可能。
    for c in range(3):
        reflection = lambda j: (c - j) % 3
        for j in range(3):
            assert reflection(reflection(j)) == j
            assert reflection((reflection(j)+1) % 3) == (j-1) % 3
        assert sum(reflection(j) == j for j in range(3)) == 1
    # 反射商的四个固定点上用局部符号分类，度数零要求偶数负号。
    masks = [a for a in product((0, 1), repeat=4) if sum(a) % 2 == 0]
    assert len({min(a, tuple(1-v for v in a)) for a in masks}) == 4
    # 三个 C3 权各一；R 不变厄米算子对角，与反射对易再令正负权本征值相等。
    for masses in product(range(3), repeat=3):
        swapped = (masses[0], masses[2], masses[1])
        assert (swapped == masses) == (masses[1] == masses[2])
    print("σ²=1，σρσ=ρ⁻¹；反射固定平坦线有四个连通分支，两个非平凡旋转权质量相等")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("请去掉 -O 以启用断言。")
    verify_functions()
    verify_actions()
