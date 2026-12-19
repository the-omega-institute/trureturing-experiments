"""Exact arithmetic for the moving-cutoff estimates."""

from fractions import Fraction as F
from math import factorial


def check_analytic_inputs():
    # Endpoint substitution into affine inequalities, plus monotonicity of ell/r.
    for ell in (F(0), F(1, 12)):
        r = 1 - ell / 2
        assert 1 - 3 * ell / 2 >= F(7, 8)
        # (L^2-S^2)/L^2, multiplied by 2/3.
        assert F(2, 3) * (1 - (1 - 3 * ell / 2) ** 2) == ell * (2 - 3 * ell / 2)
        assert r >= F(23, 24) and r - ell >= ell and ell / r <= F(2, 23)
        assert min(F(2, 3) - ell, 2 * r - ell, 2 - ell) >= F(7, 12)
        powers = (r / 4, F(1, 2), 2 - (2 - 2 * r) / 4,
                  F(2, 3) - (r + F(2, 3)) / 4, 2 - (2 - r) / 4)
        assert min(powers) > F(1, 5)
        assert 3 * ell / r - 2 <= F(-40, 23)

    moments = [F(factorial(n), 2 ** (n + 1)) for n in range(2)]
    assert [2 * moment for moment in moments] == [F(1), F(1, 2)]

    # The real-radius lower count follows from the floor/ceiling bounds in the appendix.
    assert F(3, 4) ** 2 + 2 * F(1, 4) ** 2 == F(11, 16) < 1
    assert 2 * F(1, 8) * F(1, 4) ** 2 == F(1, 64)
    for radius in (F(8), F(67, 8), F(69, 8), F(123, 10), F(256)):
        longitudinal = int(3 * radius // 4) + int(-radius // 2) + 1
        transverse = 2 * int(radius // 4) + 1
        assert 2 * longitudinal * transverse ** 2 >= radius ** 3 / 64

    # The terms of the alternating J0 series decrease from n=1 for z=2 and z=3.
    def partial_j0(z, last):
        return sum((-z * z / 4) ** n / factorial(n) ** 2 for n in range(last + 1))

    lower, upper = partial_j0(F(2), 3), partial_j0(F(3), 4)
    assert F(1, 4) < 1 and F(9, 16) < 1
    assert lower == F(2, 9) and lower > 0 > upper
    return lower, upper



if __name__ == "__main__":
    lower, upper = check_analytic_inputs()
    print("PASS exact charge identity, parameter endpoints, matching powers, tail moments, and box checks")
    print(f"PASS exact Bessel bounds J0(2) >= {lower} > 0 > {upper} >= J0(3)")
