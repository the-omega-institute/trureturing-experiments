"""单场 Kähler Einstein–Maxwell 代数、分歧三盖杯积、剪切鞍点与零模的精确复算。"""

from fractions import Fraction as Q
from itertools import combinations


def wedge_two(left, right):
    """坐标次序为 (h*dx,h*dy,du,dv)，在 X 上的最高次积分需乘盖度 3。"""
    pairs = tuple(combinations(range(4), 2))
    total = 0
    for first, a in zip(pairs, left):
        for second, b in zip(pairs, right):
            indices = first + second
            if len(set(indices)) == 4:
                inversions = sum(i > j for i, j in combinations(indices, 2))
                total += (-1) ** inversions * a * b
    return total


def exterior_one(left, right):
    return tuple(left[i] * right[j] - left[j] * right[i] for i, j in combinations(range(4), 2))


def check_shear_classes():
    alpha = (Q(1, 3), 0, 0, 0, 0, 0)
    beta = (0, 0, 0, 0, 0, 1)
    mixed = (0, 0, 1, -1, 0, 0)
    basis = (alpha, beta, mixed)
    intersection = [[3 * wedge_two(x, y) for y in basis] for x in basis]
    assert intersection == [[0, 1, 0], [1, 0, 0], [0, 0, -6]]
    # 截面两个坐标的系数只含 n 的一次项，面积拉回至多为二次多项式。
    for n in (-3, -1, 1, 2, 4):
        pullback = exterior_one((1, 0, n, 0), (0, 1, 0, n))
        assert pullback == tuple(3 * a + n * c + n * n * b for a, b, c in zip(*basis))
        delta = tuple(Q(x, n * n) for x in pullback)
        assert 3 * wedge_two(alpha, delta) == 1 and wedge_two(delta, delta) == 0
        for m in (-2, 0, 5):
            horizontal = m - Q(3, n)
            flux = tuple(m * a + n * b + c for a, b, c in zip(*basis))
            assert tuple(horizontal * a + n * d for a, d in zip(alpha, delta)) == flux
            assert 3 * wedge_two(flux, flux) == 2 * m * n - 6
    print("交配对基 α,β,c", [[int(x) for x in row] for row in intersection], "，归一化剪切类 δ²=0，α·δ=1")


def check_pointwise_identity():
    # 酉对角化后的应力、Ricci 形式恒等式都是 (s,t) 的齐次二次式（扣掉 Λ 项后）。
    for s, t in ((1, 0), (0, 1), (1, 1), (-3, 5), (4, -4)):
        a = Q(s + t, 2)
        local_stress = (Q(s*s - t*t, 2), Q(t*t - s*s, 2))
        assert local_stress == (2 * a * (s - a), 2 * a * (t - a))
    print("两个复平面上的应力系数均满足 T(J·,·)=2a(F−aω)")


def check_area_and_spectrum():
    # 面积以 2π 为单位。取 u=1, v=1/5，负曲率 −4，κ=1/4。
    u, v, kappa, lam = Q(1), Q(1, 5), Q(1, 4), Q(-2)
    for n in (-1, 1):
        m = 0
        horizontal = m - Q(3, n)
        s, t = horizontal / u, n / v
        assert 2 * lam == -4 / u == kappa * (s*s - t*t)
        pressure = (s*s - t*t) / 2
        assert (lam + kappa * pressure, lam - kappa * pressure) == (-4 / u, 0)
        a = (s + t) / 2
        coefficient_a, coefficient_b = lam - 2 * kappa * a*a, 2 * kappa * a
        assert coefficient_a * u + coefficient_b * horizontal == -4
        assert coefficient_a * v + coefficient_b * n == 0
        assert 1 / v**2 == 9 / u**2 + 4 / (kappa * u)
        degrees = (2 + horizontal, n)
        if degrees == (-1, 1):
            base, fiber = (0, 3), (1, 0)
        else:
            assert degrees == (5, -1)
            base, fiber = (3, 0), (0, 1)
        assert base[0] - base[1] == degrees[0] + 1 - 3
        assert fiber[0] - fiber[1] == degrees[1]
        dolbeault = (base[0] * fiber[0], base[0] * fiber[1] + base[1] * fiber[0], base[1] * fiber[1])
        assert dolbeault == (0, 3, 0)
        print(f"n={n}, (p,q)=({s},{t}), Λ={lam}, κ={kappa}, Dolbeault={dolbeault}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("精确断言需要启用，请去掉 -O。")
    check_shear_classes()
    check_pointwise_identity()
    check_area_and_spectrum()
