#!/usr/bin/env python3
"""Replay the oblique odd momentum row with exact rational mode data."""

from fractions import Fraction
from itertools import product


def test_shift_rows():
    horizontal_metric = Fraction(3, 2)
    vertical_metric = Fraction(5, 3)
    horizontal_rate = Fraction(-2, 7)
    vertical_rate = Fraction(5, 4)
    mass_volume = Fraction(6, 5)
    density = Fraction(4, 3)
    enthalpy = Fraction(7, 5)
    trial_momentum = Fraction(5, 8)
    for kx, kz in product(range(-3, 4), repeat=2):
        if kx == kz == 0:
            continue
        upper = (kx / horizontal_metric, kz / vertical_metric)
        rho_squared = kx * upper[0] + kz * upper[1]
        rates = (horizontal_rate, vertical_rate)
        tensor = (upper[1], -upper[0])
        assert sum(entry * value for entry, value in zip(upper, tensor)) == 0

        upper_derivative = tuple(-2 * rate * entry for rate, entry in zip(rates, upper))
        tensor_derivative = tuple(2 * rate * value for rate, value in zip(rates, tensor))
        assert sum(dk * h + k * dh for dk, k, h, dh
                   in zip(upper_derivative, upper, tensor, tensor_derivative)) == 0
        forcing = sum(rate * entry * value for rate, entry, value in zip(rates, upper, tensor))
        mixed_curvature = tuple((dh - 2 * horizontal_rate * h) / 2
                                for dh, h in zip(tensor_derivative, tensor))
        assert sum(entry * value for entry, value in zip(upper, mixed_curvature)) == forcing

        shift_coefficient = horizontal_metric * rho_squared / 2
        real_shift = trial_momentum / (mass_volume * shift_coefficient)
        imaginary_shift = -forcing / shift_coefficient
        assert mass_volume * shift_coefficient * real_shift == trial_momentum
        assert shift_coefficient * imaginary_shift + forcing == 0
        real_velocity = real_shift + trial_momentum / (density * enthalpy * horizontal_metric)
        assert density * enthalpy * horizontal_metric * (real_velocity - real_shift) == trial_momentum

        # For a pure tensor at p=q=0, the imaginary shift is the entire q derivative.
        strain_derivative = -kx * rho_squared * imaginary_shift
        assert strain_derivative == 2 * kx * forcing / horizontal_metric
        assert bool(strain_derivative) == bool(kx * kz)
        # A pure y displacement has nonzero strain coefficient and zero vorticity for kx != 0.
        pure_displacement = Fraction(2, 9)
        assert bool(kx * rho_squared * pure_displacement) == bool(kx)
    print("All 48 nonzero modes verify the differentiated gauge, shift equation and transport obstruction.")


if __name__ == "__main__":
    test_shift_rows()
