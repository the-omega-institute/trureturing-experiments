#!/usr/bin/env python3
"""Exact checks of the fixed marked-density spectral formulas."""

from fractions import Fraction


def check_shell(planck, normalization_square_root, density_cube_root):
    density = density_cube_root ** 3
    wave_number = normalization_square_root * density_cube_root ** 2 / planck
    radicand = (planck * wave_number / normalization_square_root) ** 2
    assert radicand ** 3 == density ** 4

    shell_weight = 2 * wave_number / (3 * density)
    # Differentiate d(k)^4 = (planck*k/sqrt(K))^6 at the shell.
    derivative = 6 * (planck / normalization_square_root) ** 6 * wave_number ** 5 / (
        4 * density ** 3
    )
    assert derivative * shell_weight == 1


def check_regular_bessel_profile(order):
    aether_trace = Fraction(25, 6)
    shape_momentum_squared = (Fraction(1, 4) - order ** 2) / (9 * aether_trace)
    assert 0 <= shape_momentum_squared <= Fraction(1, 150)
    potential = -9 * aether_trace * shape_momentum_squared

    initial_exponent = order + Fraction(1, 2)
    assert potential == initial_exponent * (initial_exponent - 1)
    coefficient = Fraction(1)
    for j in range(1, 9):
        next_coefficient = -coefficient / (4 * j * (order + j))
        exponent = initial_exponent + 2 * j
        # Equate the powers in (-d_z^2 + potential/z^2) f = f.
        assert (potential - exponent * (exponent - 1)) * next_coefficient == coefficient
        coefficient = next_coefficient


if __name__ == '__main__':
    for hbar, root_k in ((Fraction(1), Fraction(1)), (Fraction(3, 5), Fraction(7, 2))):
        for cube_root in (Fraction(1, 2), Fraction(1), Fraction(2), Fraction(3, 7)):
            check_shell(hbar, root_k, cube_root)
    for nu in (Fraction(0), Fraction(1, 4), Fraction(1, 2)):
        check_regular_bessel_profile(nu)
    print('fixed density shell, averaging Jacobian, and regular radial equation verified')
