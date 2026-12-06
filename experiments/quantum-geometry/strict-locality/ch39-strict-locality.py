"""Replay the complex-shell witnesses using exact rational surds."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import product


@dataclass(frozen=True)
class Surd:
    """Coefficients in the basis 1, sqrt(3), sqrt(5), sqrt(15)."""

    coefficients: tuple[Fraction, ...]

    def __add__(self, other):
        return Surd(tuple(a + b for a, b in zip(self.coefficients, other.coefficients)))

    def __sub__(self, other):
        return self + other.scale(-1)

    def scale(self, factor):
        return Surd(tuple(factor * entry for entry in self.coefficients))

    def __mul__(self, other):
        result = [Fraction(0) for _ in range(4)]
        for i, a in enumerate(self.coefficients):
            for j, b in enumerate(other.coefficients):
                # Each index records the roots present in its basis term.
                repeated_roots = (1, 3, 5, 15)[i & j]
                result[i ^ j] += repeated_roots * a * b
        return Surd(tuple(result))

    def square(self):
        return self * self


def surd(rational=0, root3=0, root5=0, root15=0):
    return Surd(tuple(map(Fraction, (rational, root3, root5, root15))))


ZERO = surd()
ONE = surd(1)
SPACINGS = (1, 2, 4, 4)
SIN_RHO = surd(Fraction(1, 2))
COS_RHO = surd(root3=Fraction(1, 2))


def shell_residuals(sin_2u, cos_2u, sin_2v, cos_2v):
    """Compute both shell residuals using cos(rho ± 2u) and cos(s ± 2v)."""
    sin_s, cos_s = ONE, ZERO
    assert sin_2u.square() + cos_2u.square() == ONE
    assert sin_2v.square() + cos_2v.square() == ONE

    def half_angle_squares(sign):
        cos_time = COS_RHO * cos_2u - (SIN_RHO * sin_2u).scale(sign)
        cos_x = cos_s * cos_2v - (sin_s * sin_2v).scale(sign)
        return (ONE - cos_time).scale(Fraction(1, 2)), (ONE - cos_x).scale(
            Fraction(1, 2)
        )

    a_t, a_x, a_y, _ = SPACINGS
    pt, px = half_angle_squares(1)
    qt, qx = half_angle_squares(-1)
    p_tx = pt.scale(Fraction(1, a_t**2)) - px.scale(Fraction(1, a_x**2))
    q_tx = qt.scale(Fraction(1, a_t**2)) - qx.scale(Fraction(1, a_x**2))
    sin_beta_sq = p_tx.scale(a_y**2)
    y_term = sin_beta_sq.scale(Fraction(1, a_y**2))
    p_residual = p_tx - y_term
    q_residual = q_tx - y_term
    return p_residual, q_residual, sin_beta_sq


def check_witness(
    label, sin_2u, cos_2u, sin_2v, cos_2v, root_coefficient, radicand, expected_screen
):
    a_t, a_x, a_y, _ = SPACINGS
    p_residual, q_residual, sin_beta_sq = shell_residuals(
        sin_2u, cos_2u, sin_2v, cos_2v
    )
    assert p_residual == q_residual == ZERO
    root = surd(root3=1) if radicand == 3 else surd(root5=1)
    assert sin_beta_sq == surd(6) - root.scale(root_coefficient)
    assert root_coefficient**2 * radicand > 6**2

    # sin(rho) = 1/2 and sin(s) = 1. The bilocal time and x components
    # match after spacing factors, so both are in the direction of R.
    output = (Fraction(1, a_t), Fraction(2, a_x), 0, 0)
    assert output == (1, 1, 0, 0)
    assert -output[0] ** 2 + sum(x * x for x in output[1:]) == 0
    assert sin_2u.scale(Fraction(1, a_t)) == sin_2v.scale(Fraction(1, a_x))

    # d = sin(2 beta) / a_y. The improvement has zero yy and zz entries.
    screen = (sin_beta_sq * (ONE - sin_beta_sq)).scale(Fraction(4, a_y**2))
    assert screen == expected_screen
    assert screen != ZERO

    # The two full time angles are rho ± 2u. Return the coefficient of i
    # in the sum of their translation symbols.
    plus = (SIN_RHO * cos_2u + COS_RHO * sin_2u).scale(Fraction(1, a_t))
    minus = (SIN_RHO * cos_2u - COS_RHO * sin_2u).scale(Fraction(1, a_t))
    print(f"{label}: both shells and nonzero screen verified")
    return plus + minus


def check_interpolation():
    """Check the same character orthogonality in F_5, with a fourth root."""
    modulus, root, period = 5, 2, 4
    exponents = list(product(range(-1, 2), repeat=2))
    coefficients = dict(zip(exponents, (1, 2, 0, 3, 4, 1, 0, 2, 3)))
    samples = {
        (j, k): sum(
            c * pow(root, j * a + k * b, modulus)
            for (a, b), c in coefficients.items()
        ) % modulus
        for j, k in product(range(period), repeat=2)
    }
    for (a, b), expected in coefficients.items():
        recovered = pow(period**2, -1, modulus) * sum(
            value * pow(root, -j * a - k * b, modulus)
            for (j, k), value in samples.items()
        ) % modulus
        assert recovered == expected

    # At N = 2B the exponents -B and B alias. For B = 1 the polynomial
    # z - z^(-1) vanishes at both second roots even over the rationals.
    for second_root in (-1, 1):
        assert second_root - Fraction(1, second_root) == 0
    print("interpolation: recovered all nine coefficients, verified the boundary alias")


def main():
    assert sum(Fraction(SPACINGS[0], a) ** 2 for a in SPACINGS[1:]) == Fraction(3, 8)
    first = check_witness(
        "u = v = 0", ZERO, ONE, ZERO, ONE, 4, 3, surd(Fraction(-39, 2), root3=11)
    )
    second = check_witness(
        "v = pi/12",
        surd(Fraction(1, 4)),
        surd(root15=Fraction(1, 4)),
        surd(Fraction(1, 2)),
        surd(root3=Fraction(1, 2)),
        3,
        5,
        surd(Fraction(-75, 4), root5=Fraction(33, 4)),
    )
    assert first == ONE
    assert second == surd(root15=Fraction(1, 4))
    assert first.square() - second.square() == surd(Fraction(1, 16))
    print("pair translation multipliers: i and i sqrt(15)/4")
    check_interpolation()


if __name__ == "__main__":
    main()
