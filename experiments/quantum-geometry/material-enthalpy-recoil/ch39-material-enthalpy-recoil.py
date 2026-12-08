#!/usr/bin/env python3
"""Rational radiation recoil, stress energy and conformal-time controls."""

from fractions import Fraction


def radiation_recoil(root):
    speed_squared = 1 - root**3
    normalized_charge_squared = Fraction(16, 9) * speed_squared / root**2
    normalized_energy = (1 + speed_squared / 3) / root
    return speed_squared, normalized_charge_squared, normalized_energy


def check_legendre(root, scale):
    speed_squared, normalized_charge_squared, normalized_energy = radiation_recoil(root)
    rest_energy = 1 / scale  # Set M_* to one for this comparison.
    charge_velocity = Fraction(4, 3) * rest_energy * speed_squared / root
    lagrangian = -rest_energy * root**2
    assert charge_velocity - lagrangian == rest_energy * normalized_energy

    normalized_rest_density = root**2
    stress_energy = (Fraction(4, 3) * normalized_rest_density / (1 - speed_squared)
                     - normalized_rest_density / 3)
    assert stress_energy == normalized_energy
    assert normalized_charge_squared == scale**2 * (
        (Fraction(4, 3) * rest_energy) ** 2 * speed_squared / root**2
    )

    charge_derivative = Fraction(16, 9) * (-2 / root**3 - 1)
    energy_derivative = -Fraction(4, 3) / root**2 - Fraction(2, 3) * root
    assert 4 * normalized_charge_squared * energy_derivative**2 / charge_derivative**2 == speed_squared


def check_expansion():
    for denominator in (32, 64, 128, 256):
        root = 1 - Fraction(1, denominator)
        _, charge_squared, energy = radiation_recoil(root)
        quadratic = Fraction(3, 8) * charge_squared
        quartic = -Fraction(9, 256) * charge_squared**2
        remainder = energy - 1 - quadratic - quartic
        assert abs(remainder) <= charge_squared**3 / 20
        assert abs((energy - 1 - quadratic) / charge_squared**2 + Fraction(9, 256)) < charge_squared / 20


def check_phase():
    _, normalized_charge_squared, normalized_energy = radiation_recoil(Fraction(1, 2))
    assert normalized_charge_squared == Fraction(56, 9)
    # Take |Q|=1 and M_*²=9/56. The zero sector has no excess energy.
    normalized_energy_gap = normalized_energy - 1
    assert normalized_energy_gap == Fraction(19, 12)
    scales = (Fraction(1), Fraction(3, 2), Fraction(2))
    phases = tuple(2 * (end - start) * normalized_energy_gap
                   for start, end in ((scales[0], scales[1]), (scales[1], scales[2]), (scales[0], scales[2])))
    assert phases[0] + phases[1] == phases[2] == Fraction(19, 6)


if __name__ == '__main__':
    for radial_root in (Fraction(1, 5), Fraction(1, 2), Fraction(3, 4), Fraction(9, 10)):
        for scale_factor in (Fraction(1, 3), Fraction(1), Fraction(5, 2)):
            check_legendre(radial_root, scale_factor)
    check_expansion()
    check_phase()
    print('exact enthalpy Legendre transform, redshift and conformal phase verified')
