"""Exact initial-time and fast-time coefficients for an impulse."""

from fractions import Fraction
from itertools import product


ORIGIN = (0, 0, 0)
ALPHA = Fraction(1, 4)
IMPULSE = {ORIGIN: Fraction(1)}
ZERO = Fraction(0)


def neighbors(site):
    for axis, direction in product(range(3), (-1, 1)):
        moved = list(site)
        moved[axis] += direction
        yield tuple(moved)


def apply_schrodinger(field, diagonal):
    support = set(field)
    for site in field:
        support.update(neighbors(site))
    result = {}
    for site in support:
        kinetic = 6 * ALPHA * field.get(site, ZERO)
        kinetic -= ALPHA * sum(field.get(neighbor, ZERO) for neighbor in neighbors(site))
        value = kinetic + diagonal.get(site, ZERO) * field.get(site, ZERO)
        if value:
            result[site] = value
    return result


def density_second_derivative(diagonal):
    # The initial amplitude is real and its first derivative is purely imaginary.
    derivative_imaginary = apply_schrodinger(IMPULSE, diagonal)
    second_negative = apply_schrodinger(derivative_imaginary, diagonal)
    support = set(derivative_imaginary).union(IMPULSE)
    return {
        site: 2 * derivative_imaginary.get(site, ZERO)**2 -
        2 * IMPULSE.get(site, ZERO) * second_negative.get(site, ZERO)
        for site in support
    }


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the exact checks.")

    pulse_laplacian = apply_schrodinger(IMPULSE, {})
    expected = {site: -2 * ALPHA * value for site, value in pulse_laplacian.items()}
    for diagonal in (
        {},
        {ORIGIN: Fraction(-17, 5), (1, 0, 0): Fraction(4, 7)},
        {ORIGIN: Fraction(-3, 2)},
    ):
        assert density_second_derivative(diagonal) == expected
    assert expected[ORIGIN] == Fraction(-3, 4)
    assert all(expected[site] == Fraction(1, 8) for site in neighbors(ORIGIN))
    assert sum(expected.values()) == 0

    # The matched wave field has zero acceleration; U_P'' is the decaying inverse of rho''.
    poisson_second = {ORIGIN: -2 * ALPHA}
    assert apply_schrodinger(poisson_second, {}) == expected
    for speed in (2, 4, 8):
        wave_fourth_origin = speed**2 * expected[ORIGIN]
        assert wave_fourth_origin == -Fraction(3, 4) * speed**2
        print(f"c = {speed}, wave fourth time derivative at the origin = {wave_fourth_origin}.")

    # The mean of the symbol is the on-site entry of L delta.
    mean_symbol = pulse_laplacian[ORIGIN]
    fast_time_coefficient_lower = 2 * ALPHA * (Fraction(1, 2) - mean_symbol / 24)
    assert fast_time_coefficient_lower == Fraction(7, 32)
    print("The leading fast-time potential coefficient at the origin is at least 7/32.")


if __name__ == "__main__":
    main()
