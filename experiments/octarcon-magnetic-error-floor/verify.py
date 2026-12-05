"""Exact finite checks for the cube reference's two spin budgets."""

from fractions import Fraction as Q
from math import comb, isqrt

import sympy as sp


def check_septic_multiplication():
    coefficients = {1: Q(2), 4: -Q(7, 4), 7: -Q(1, 4)}

    def weight(degree, position):
        return Q(2**position, comb(degree, position))

    for degree in range(3, 16, 2):
        size = degree + 1
        gram = []
        for i in range(size):
            row = []
            for j in range(size):
                value = sum(coefficient * coefficients.get(i + k - j, 0)
                            * weight(degree + 7, i + k)
                            for k, coefficient in coefficients.items())
                if i == j:
                    value -= Q(369, 1120) * weight(degree, i)
                row.append(value)
            gram.append(row)

        pivots = []
        for i in range(size):
            pivot = gram[i][i]
            assert pivot > 0
            pivots.append(pivot / weight(degree, i))
            for j in range(i + 1, size):
                for k in range(i + 1, size):
                    gram[j][k] -= gram[j][i] * gram[i][k] / pivot
        print(f"degree {degree}, least normalized pivot {min(pivots)}")


def check_cube_octic():
    coefficients = {1: 2*sp.sqrt(2), 4: -7, 7: -2*sp.sqrt(2)}
    expected = [
        {sp.Rational(1, 2): 2}, {sp.Rational(1, 3): 3},
        {sp.Rational(1, 4): 4}, {sp.Rational(3, 10): 2, sp.Rational(2, 15): 3},
    ]
    for cut, spectrum in enumerate(expected, start=1):
        def entry(i, j):
            factor = sp.sqrt(comb(cut, i) * comb(8-cut, j))
            return coefficients.get(i+j, 0) * factor / (
                comb(8, i+j) * sp.sqrt(sp.Rational(27, 10)))

        matrix = sp.Matrix(cut+1, 9-cut, entry)
        actual = (matrix * matrix.T).eigenvals()
        assert actual == spectrum
        print(f"cut {cut}, squared Schmidt spectrum {actual}")

    polynomial = [2*Q(6*j, 7) - (1-Q(j, 8))*Q(6*j, 7)**2 for j in range(9)]
    assert all(polynomial[j] <= Q(8, 8-j) for j in range(8))
    assert min(polynomial) == 0 and max(polynomial) == Q(96, 7)
    assert sum(polynomial)/9 == Q(24, 7)


def sqrt_down(value):
    """Round a nonnegative rational square root down on a fixed decimal grid."""
    scale = 10**15
    return Q(isqrt(value.numerator * scale**2 // value.denominator), scale)


def sqrt_up(value):
    return sqrt_down(value) + Q(1, 10**15)


def check_tradeoff():
    g, t, antipodal = Q(280, 369), Q(21, 82), Q(285, 328)
    small_error, correct = Q(1, 10**8), Q(24, 1000)
    residual = sqrt_up(56*small_error/g)
    high_weight = 32 * residual**2
    low_weight = 8*correct/g - high_weight
    coherence = 3*Q(2, 3)**4 + 3*Q(1, 3)**4
    denominator = (sqrt_down(t/80) - residual) * sqrt_down(1-coherence)
    assert denominator > 0
    distance = residual/denominator
    assert distance < Q("0.0254")
    cap = max(1/(Q(24, 7)-Q(96, 7)*distance), 1/(3*(1-distance**2)))
    top_amplitude = sqrt_down(t*low_weight) - residual
    assert top_amplitude > 0
    high_high = Q(9, 2)*top_amplitude**2 / cap
    assert Q("0.8679") < high_high < 1

    perpendicular = (residual + distance*sqrt_up(Q(2, 9)))/sqrt_down(antipodal)
    deviation = residual + perpendicular
    row_cost = sqrt_down(Q(7, 2)*(1-t)) + sqrt_down(Q(9, 2)*t)
    max_label = ((1+sqrt_up(Q(8))*deviation)/row_cost)**2
    gram_gap = Q(7, 2)*(1-2*t)
    energy_low = gram_gap * (low_weight - perpendicular**2 - max_label)
    energy_high = (sqrt_up(1-high_high) + sqrt_up(Q(7, 2))*deviation)**2
    assert energy_low > Q("0.174") and energy_high < Q("0.154")

    single = g/8 * (((1+3*residual)/Q(5, 2))**2 + 4*residual**2
                    + Q(7, 80) + high_weight)
    assert single < correct
    zero_error = g/8 * (1+gram_gap/row_cost**2)/(Q(9, 2)*t/Q(3, 10)+gram_gap)
    assert zero_error < Q("0.02114")
    # Beyond the small-error branch, sum the two magnetic row budgets.
    unrestricted = g/8 * ((1+sqrt_up(Q(9, 2))*residual)**2/(Q(7, 2)+t)
                           + high_weight)
    assert Q(5, 198) > correct
    assert (unrestricted-correct)/small_error < 135000
    floor = (Q(1, 40)-correct)/135000
    assert floor == Q(1, 135000000)
    print("spin-three energy > 0.174 and < 0.154 under the contrary assumption")
    print(f"all-cut wrong probability at correct 1/40 >= {floor}")


if __name__ == "__main__":
    check_septic_multiplication()
    check_cube_octic()
    check_tradeoff()
