"""精确复算乘积 Weyl 范数、自由场系数与积分迹方程的符号。"""

from fractions import Fraction
from itertools import combinations, product


def check_product_curvature():
    indices = range(4)
    pairs = tuple(combinations(indices, 2))
    # 每一行配对的两个基向量互为 Hodge 对偶（差一个可能的符号）。
    complementary_pairs = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
    for k1, k2 in ((-1, 0), (-3, 2), (2, -2), (2, 5), (0, 0)):
        ricci = (k1, k1, k2, k2)
        scalar = sum(ricci)
        sectional = dict.fromkeys(pairs, 0)
        sectional[(0, 1)] = k1
        sectional[(2, 3)] = k2
        weyl = {
            (i, j): sectional[(i, j)] - Fraction(ricci[i] + ricci[j], 2) + Fraction(scalar, 6)
            for i, j in pairs
        }

        riemann_full = 0
        weyl_full = Fraction(0)
        for i, j, k, l in product(indices, repeat=4):
            if i == j or (i, j) not in ((k, l), (l, k)):
                continue
            pair = (min(i, j), max(i, j))
            sign = 1 if (i, j) == (k, l) else -1
            riemann_full += (sign * sectional[pair]) ** 2
            weyl_full += (sign * weyl[pair]) ** 2

        # 每对互补基向量的对角元相等，故 Hodge 的正负线有同一特征值。
        assert all(weyl[first] == weyl[second] for first, second in complementary_pairs)
        eigenvalues = tuple(weyl[first] for first, _ in complementary_pairs)
        assert eigenvalues == (Fraction(scalar, 6), -Fraction(scalar, 12), -Fraction(scalar, 12))
        half_operator_norm = sum(value**2 for value in eigenvalues)
        assert half_operator_norm == Fraction(scalar**2, 24)
        assert weyl_full == 8 * half_operator_norm == Fraction(scalar**2, 3)
        assert weyl_full == riemann_full - 2 * sum(value**2 for value in ricci) + Fraction(scalar**2, 3)
        euler = riemann_full - 4 * sum(value**2 for value in ricci) + scalar**2
        assert euler == 8 * k1 * k2
        print(f"(k1,k2)=({k1},{k2})  W_full²={weyl_full}  |W±|_HS²={half_operator_norm}  E4={euler}")


def check_constant_scalar_threshold():
    counts = (4, 45, 12)
    c_by_spin = (Fraction(1, 120), Fraction(1, 40), Fraction(1, 10))
    a_by_spin = (Fraction(1, 360), Fraction(11, 720), Fraction(31, 180))
    c = sum(count * coefficient for count, coefficient in zip(counts, c_by_spin))
    a = sum(count * coefficient for count, coefficient in zip(counts, a_by_spin))
    assert c == Fraction(283, 120)
    assert a == Fraction(1991, 720)
    threshold_over_pi_squared = 3 * 16 / c
    assert threshold_over_pi_squared == Fraction(5760, 283)
    print(f"c={c}  a={a}  8πG S*/π²={threshold_over_pi_squared}")

    for scalar, expected in ((Fraction(-1, 2), Fraction(-1, 4)), (-1, 0), (-2, 2)):
        # u=s/S*，常标量的积分给 4Λ/S*=u+u²。
        trace = scalar + scalar**2
        assert trace == expected
        print(f"cscK u={scalar}  4Λ/S*={trace}")


def check_variable_scalar_moments():
    for n in (2, 10, 100, 1000):
        weight = Fraction(n**3, 2)
        epsilon = Fraction(1, n)
        scalars = (epsilon - epsilon**3, -epsilon - epsilon**3)
        volume = 2 * weight
        total = sum(weight * value for value in scalars)
        square_total = sum(weight * value**2 for value in scalars)
        trace = (total + square_total) / volume
        mean = total / volume
        variance = sum(weight * (value - mean)**2 for value in scalars) / volume

        assert total == -1 and square_total == n + epsilon**3
        assert trace == epsilon**2 - epsilon**3 + epsilon**6 > 0
        assert variance == epsilon**2 and trace == variance - (-mean) * (1 + mean)
        assert mean + mean**2 < 0
        max_scalar = max(map(abs, scalars))
        assert max_scalar == epsilon + epsilon**3 < 1
        print(f"n={n}  max|u|={max_scalar}  平均 u={mean}  4Λ_av/S*={trace}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("精确复算需要启用断言，请去掉 -O。")
    check_product_curvature()
    check_constant_scalar_threshold()
    check_variable_scalar_moments()
