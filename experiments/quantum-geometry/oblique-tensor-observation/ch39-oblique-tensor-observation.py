#!/usr/bin/env python3
"""Check the local strain-derivative identity with exact Fourier data."""

from fractions import Fraction
from itertools import product


def check_identity():
    inverse_x = Fraction(2, 3)
    inverse_z = Fraction(5, 7)
    gamma_yy = 1 / inverse_x
    expansion_x = Fraction(-3, 5)
    expansion_z = Fraction(7, 6)
    density = Fraction(4, 3)
    enthalpy = Fraction(5, 4)
    mass_volume = Fraction(7, 2)
    q = Fraction(5, 8)
    p = Fraction(-7, 11)
    for kx, kz in product(range(-3, 4), repeat=2):
        if kx == kz == 0:
            continue
        upper_x = inverse_x * kx
        upper_z = inverse_z * kz
        rho = kx * upper_x + kz * upper_z
        rho_dot = -2 * (expansion_x * kx * upper_x + expansion_z * kz * upper_z)
        tensor_xy, tensor_zy = upper_z, -upper_x
        curl_coefficient = kz * tensor_xy - kx * tensor_zy
        forcing = expansion_x * upper_x * tensor_xy + expansion_z * upper_z * tensor_zy
        velocity_real = p * (1 / (density * enthalpy * gamma_yy)
                             + 2 / (mass_volume * gamma_yy * rho))
        velocity_imaginary = -2 * forcing / (gamma_yy * rho)
        strain_value = kx * rho * q
        strain_derivative_real = -kx * rho * velocity_imaginary
        strain_derivative_imaginary = kx * (rho_dot * q + rho * velocity_real)
        vorticity_value = -kx * p / density
        left_real = rho * strain_derivative_real
        left_imaginary = (rho * strain_derivative_imaginary - rho_dot * strain_value
                          + (rho**2 / (enthalpy * gamma_yy)
                             + 2 * density * rho / (mass_volume * gamma_yy)) * vorticity_value)
        expected = (2 * (expansion_x - expansion_z) * inverse_x * inverse_z
                    * kx**2 * kz * curl_coefficient / gamma_yy)
        assert left_imaginary == 0
        assert left_real == expected
        assert bool(expected) == bool(kx * kz)

    # On a projective null line of rho_t², take kz²=1.
    null_x_squared = -inverse_z / inverse_x
    assert inverse_x * null_x_squared + inverse_z == 0
    null_derivative = -2 * (expansion_x * inverse_x * null_x_squared + expansion_z * inverse_z)
    assert null_derivative == 2 * (expansion_x - expansion_z) * inverse_z
    assert null_derivative != 0
    print("The local identity holds on 48 modes, and the two quadratic symbols are coprime.")


if __name__ == "__main__":
    check_identity()
