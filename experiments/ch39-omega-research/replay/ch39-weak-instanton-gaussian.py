"""精确复算圆球 BPST 曲率和两个实非零模的高斯权之比。"""

from fractions import Fraction
from itertools import combinations
from math import isqrt


def verify_curvature():
    cyclic = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
    symbols = [[[0] * 4 for _ in range(4)] for _ in range(3)]
    for a, b, c in cyclic:
        symbols[a][a][3], symbols[a][3][a] = 1, -1
        symbols[a][b][c], symbols[a][c][b] = 1, -1

    # 曲率恒等式清分母后，R² 项抵消，余项至多二次。
    # 原点、带符号基向量及两两基向量和确定这些系数。
    points = [(0, 0, 0, 0)]
    points.extend(
        tuple(sign if i == j else 0 for i in range(4))
        for j in range(4)
        for sign in (-1, 1)
    )
    pairs = tuple(combinations(range(4), 2))
    points.extend(tuple(int(i in pair) for i in range(4)) for pair in pairs)
    radius = Fraction(3, 2)

    for point in points:
        denom = radius**2 + sum(coord**2 for coord in point)
        conformal = 2 * radius**2 / denom
        linear = [
            [sum(s * x for s, x in zip(row, point)) for row in symbol]
            for symbol in symbols
        ]
        potential = [[2 * component / denom for component in row] for row in linear]
        round_norm = Fraction(0)
        for a, b, c in cyclic:
            for mu, nu in pairs:
                symbol = symbols[a][mu][nu]
                antisym = point[mu] * linear[a][nu] - point[nu] * linear[a][mu]
                derivative = -4 * symbol / denom - 4 * antisym / denom**2
                bracket = (
                    potential[b][mu] * potential[c][nu]
                    - potential[c][mu] * potential[b][nu]
                )
                curvature = derivative + bracket
                assert curvature * denom**2 == -4 * radius**2 * symbol
                round_norm += (curvature / conformal**2)**2
        assert round_norm == 6 / radius**4
    coefficient = (round_norm * radius**4)**3
    assert coefficient == 216
    return coefficient


def gaussian_weight(diagonal_x, off_diagonal, diagonal_y):
    # 实二维高斯用 dx dy/(2π)，本例的行列式平方根为有理数。
    determinant = diagonal_x * diagonal_y - off_diagonal**2
    assert diagonal_x > 0 and determinant > 0
    root = Fraction(isqrt(determinant.numerator), isqrt(determinant.denominator))
    assert root**2 == determinant
    return 1 / root


def verify():
    coefficient = verify_curvature()
    hessian = (4, 2, 10)
    original_weight = gaussian_weight(*hessian)
    assert original_weight == Fraction(1, 6)
    scale = Fraction(2)
    expected = Fraction(512, 539)
    target = Fraction(3, 10)
    target_eta = scale**12 * (1 / target - 1) / coefficient
    for eta, ratio in ((1, expected), (0, 1), (target_eta, target)):
        multiplier = 1 + coefficient * eta / scale**12
        changed_weight = gaussian_weight(*(multiplier * entry for entry in hessian))
        assert changed_weight / original_weight == ratio
    print(f"R^4 |F_+|^2 = 6, curvature coefficient = {coefficient}, N=2 ratio = {expected}")


if __name__ == "__main__":
    verify()
