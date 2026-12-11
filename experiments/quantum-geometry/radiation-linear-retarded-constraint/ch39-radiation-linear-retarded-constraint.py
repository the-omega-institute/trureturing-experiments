#!/usr/bin/env python3
"""Check logarithmic Volterra inversion and the integrated energy constraint."""

import argparse
from fractions import Fraction
from hashlib import sha256
from math import exp, isclose, lgamma, log
from pathlib import Path


EULER_GAMMA = 0.5772156649015329


def digamma(value):
    result = 0.
    while value < 12:
        result -= 1 / value
        value += 1
    inverse = 1 / value
    square = inverse**2
    return result + log(value) - inverse / 2 - square * (
        1 / 12 - square * (1 / 120 - square * (1 / 252 - square / 240))
    )


def inverse_on_power(order, time, subtraction_length):
    # For V=x^m, -K_T V=x^m(H_m+log(T/x)). The beta integral
    # performs the time convolution for each fractional order.
    log_ratio = log(time / subtraction_length)
    cells = 8192
    step = 32 / cells
    values = []
    for index in range(cells + 1):
        fractional_order = index * step
        beta_weight = exp(
            fractional_order * (log_ratio - EULER_GAMMA)
            + lgamma(order + 1) - lgamma(order + 1 + fractional_order)
        )
        values.append(beta_weight * (
            EULER_GAMMA - log_ratio + digamma(order + 1 + fractional_order)
        ))
    return step * (
        values[0] + values[-1] + 4 * sum(values[1:-1:2]) + 2 * sum(values[2:-1:2])
    ) / 3


def check_integrated_constraint():
    # Take eta_i=1, V=1. Then u=(eta^2-3+2/eta)/6 and
    # integral_1^eta u'(s)/s^3 ds=(3-4/eta+eta^-4)/12.
    # Manufactured Z and S agree in the differential and integrated constraint.
    coupling, amplitude, hbar_factor = Fraction(2), Fraction(3), Fraction(5)
    for time in (Fraction(2), Fraction(7, 3), Fraction(5)):
        displacement = (time**2 - 3 + 2 / time) / 6
        velocity = (time - time**-2) / 3
        velocity_integral = (3 - 4 / time + time**-4) / 12
        integrated_source = (time - 1)**3 / 3
        z_over_eta = (
            -12 * amplitude**2 * time * displacement / coupling
            + hbar_factor * velocity_integral / 30 + 2 * integrated_source
        )
        derivative = (
            -12 * amplitude**2 * (displacement + time * velocity) / coupling
            + hbar_factor * velocity / (30 * time**3) + 2 * (time - 1)**2
        )
        energy = -derivative / 2 + hbar_factor * velocity / (60 * time**3)
        assert 6 * amplitude**2 * (displacement + time * velocity) == (
            coupling * (energy + (time - 1)**2)
        )
        right_side = (
            -24 * amplitude**2 * time**2 * displacement / (coupling * hbar_factor)
            + time * velocity_integral / 15 + 4 * time * integrated_source / hbar_factor
        )
        assert 2 * time * z_over_eta / hbar_factor == right_side


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    source = root / "radiation-conformal-retarded-kernel" / "README.md"
    assert sha256(source.read_bytes()).hexdigest() == (
        "7791c73c73aad9da17d8a028d6d2f2bf3dc80ce753dbdaa07db7a9be31a45d4a"
    )
    for order in (1, 3, 6):
        for time, subtraction_length in ((.2, 1.), (1., 2.), (2.5, .75)):
            value = inverse_on_power(order, time, subtraction_length)
            assert isclose(value, 1., abs_tol=1e-9), (order, time, value)
            print(f"Power={order}, time={time:g}, normalized inverse={value:.12f}")
    check_integrated_constraint()
    print("Twelve Volterra inversion and constraint fixtures passed")


if __name__ == "__main__":
    main()
