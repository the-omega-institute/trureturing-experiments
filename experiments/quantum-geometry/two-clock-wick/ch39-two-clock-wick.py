#!/usr/bin/env python3
"""Check calibrated clock shear and its centered Wick variance with rationals."""

from fractions import Fraction


def joint_cost(c, k, x, y, z):
    """Sum the two centered Wick variances."""
    total = Fraction(0)
    for sign in (-1, 1):
        a = x + sign * 2 * k * z + k**2 * y
        cross = z + sign * k * y
        total += 2 * (a**2 + y**2 + 2 * cross**2) - c**2
    return total


def check_variance_identity():
    c = Fraction(5, 2)
    for k in (Fraction(0), Fraction(3, 4), Fraction(-4, 3)):
        for y, z, slack in [(Fraction(2, 3), Fraction(1, 7), Fraction(3, 5)),
                            (Fraction(5), Fraction(-3, 4), Fraction(0))]:
            x = (z**2 + c**2 / 4 + slack) / y
            d = -2 * c * k
            gap = (4 * (x - (1 + k**2) * y)**2
                   + 8 * (1 + 2 * k**2) * slack
                   + 16 * (1 + 2 * k**2) * z**2)
            assert joint_cost(c, k, x, y, z) == d**2 + gap
            assert gap >= 0

    # k = 3/4 makes the square root of 1+k² rational.
    k = Fraction(3, 4)
    y = c / (2 * Fraction(5, 4))
    x = (1 + k**2) * y
    assert x * y == c**2 / 4
    assert joint_cost(c, k, x, y, 0) == (2 * c * k)**2
    print("Exact positive Wick gap and sharp equality verified.")


def moments(atoms):
    """Clock moments for the model primitives F(t)=t and G(t)=t²/2."""
    assert sum(weight for _, weight in atoms) == 1
    linear = sum(time * weight for time, weight in atoms)
    quadratic = sum(time**2 * weight / 2 for time, weight in atoms)
    return linear, quadratic


def check_clock_growth():
    unit = Fraction(1)
    half = Fraction(1, 2)
    reference = [(2 * unit, unit)]
    later = [(3 * unit, unit)]
    symmetric = [(unit, half), (3 * unit, half)]
    c0, k0 = moments(reference)
    c1, k1 = moments(later)
    c2, k2 = moments(symmetric)
    assert (c1 - c0, k1 - k0) == (1, Fraction(5, 2))
    assert (c2 - c0, k2 - k0) == (0, Fraction(1, 2))

    for cutoff in (1, 4, 16, 64):
        n = cutoff
        sum_n2 = Fraction(n * (n + 1) * (2 * n + 1), 6)
        sum_n4 = Fraction(n * (n + 1) * (2 * n + 1) * (3 * n * n + 3 * n - 1), 30)
        for c, correction in [(c1 - c0, k1 - k0), (c2 - c0, k2 - k0)]:
            spectral = 2 * sum((c * mode**2 + correction)**2 for mode in range(1, n + 1))
            expanded = 2 * (c**2 * sum_n4 + 2 * c * correction * sum_n2 + correction**2 * n)
            assert spectral == expanded
            if c == 0:
                assert spectral == Fraction(n, 2)
    print("Ordered clocks give fifth-power variance. Matching leading moments give linear variance for this fixture.")


if __name__ == "__main__":
    check_variance_identity()
    check_clock_growth()
