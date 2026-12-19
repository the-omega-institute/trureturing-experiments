"""Check ordering, occupation and interaction identities in the Wick expansion."""

from fractions import Fraction as Q
from math import comb, factorial, prod


def heat(coefficients, scale):
    """Apply exp(scale * d²/dx²) to a polynomial in ascending order."""
    result = [Q(0) for _ in coefficients]
    for degree, coefficient in enumerate(coefficients):
        for contractions in range(degree // 2 + 1):
            target = degree - 2 * contractions
            factor = factorial(degree) // factorial(target)
            result[target] += coefficient * Q(factor, factorial(contractions)) * scale**contractions
    return result


def check_ordering():
    for degree in range(5):
        polynomial = [Q(0)] * degree + [Q(1)]
        for variance in (Q(1, 3), Q(1), Q(3), Q(7, 2)):
            corrected = heat(polynomial, -(1 + variance) / 4)
            assert heat(corrected, Q(1, 4)) == heat(polynomial, -variance / 4)
    return 20


def check_occupation():
    for occupation in range(16):
        shape = occupation + 4
        moment = prod(range(shape, shape + 5))
        assert moment == factorial(shape + 4) // factorial(shape - 1)
        assert comb(occupation + 3, 3) == prod(range(occupation + 1, occupation + 4)) // 6
    return 16


def check_interaction():
    # Exact coefficients for the constant-scalar time-ordered fixture.
    for first in (Q(-4, 3), Q(0), Q(7, 2)):
        for second in (Q(-3, 7), Q(0), Q(2)):
            for time in (Q(-2), Q(0), Q(1, 3), Q(3)):
                step_one = -first * time
                step_two = -second * time + first**2 * time**2 / 2
                assert -first == -first * 1
                assert -second + first**2 * time == -first * step_one - second
                first_remainder = first * step_two + second * step_one
                assert first_remainder == -2 * first * second * time + first**3 * time**2 / 2
    return 36


if __name__ == "__main__":
    print(f"{check_ordering()} exact Gaussian ordering checks passed")
    print(f"{check_occupation()} exact four-mode occupation moments passed")
    print(f"{check_interaction()} exact time-ordered coefficient checks passed")
