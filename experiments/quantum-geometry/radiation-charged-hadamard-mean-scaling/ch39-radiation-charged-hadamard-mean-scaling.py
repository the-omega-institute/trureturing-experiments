#!/usr/bin/env python3
"""Check the fourth-order oscillator energy against the curvature scale term."""

import argparse
from fractions import Fraction
from hashlib import sha256
from math import isclose
from pathlib import Path


def angular_average(expression):
    # Five exact interpolation nodes determine the quartic in direction.
    # Average each Lagrange basis polynomial under ν=n_x² on the unit sphere.
    nodes = tuple(Fraction(index, 4) for index in range(5))
    result = Fraction()
    for node in nodes:
        polynomial = [Fraction(1)]
        for other in nodes:
            if other == node:
                continue
            extended = [Fraction()] * (len(polynomial) + 1)
            for degree, coefficient in enumerate(polynomial):
                extended[degree] -= other * coefficient / (node - other)
                extended[degree + 1] += coefficient / (node - other)
            polynomial = extended
        result += expression(node) * sum(
            coefficient / (2 * degree + 1)
            for degree, coefficient in enumerate(polynomial)
        )
    return result


def fourth_symbol(delta, direction):
    transverse = 1 - delta
    gap = transverse - 2 * delta
    p = transverse - gap * direction
    first = 2 * gap**2 * direction * (1 - direction)
    second = -4 * gap**3 * direction * (1 - direction) * (1 - 2 * direction)
    adjustment = -first / 4 + p**2 / 8
    derivative = -second / 4 + p * first / 4
    return adjustment**2 / 2 + p * derivative / 4 - 5 * adjustment * p**2 / 8


def check_frequency_expansion():
    # Extract the w^-3 coefficient from the exact normalized WKB expression.
    w = Fraction(4096)
    for delta in (Fraction(1, 10), Fraction(1, 5), Fraction(1, 3)):
        for direction in (Fraction(0), Fraction(1, 4), Fraction(1)):
            gap = 1 - 3 * delta
            p = 1 - delta - gap * direction
            dp = 2 * gap**2 * direction * (1 - direction)
            ddp = -4 * gap**3 * direction * (1 - direction) * (1 - 2 * direction)
            adjustment = -dp / 4 + p**2 / 8
            derivative = -ddp / 4 + p * dp / 4
            omega = w + adjustment / w
            omega_derivative = p * w + (derivative - p * adjustment) / w
            energy = (omega**2 + w**2 + (omega_derivative / (2 * omega))**2) / (2 * omega)
            measured = (energy - w - p**2 / (8 * w)) * w**3
            expected = fourth_symbol(delta, direction)
            assert isclose(float(measured), float(expected), abs_tol=5e-9), (measured, expected)
    print("Nine fourth-order energy fixtures passed")


def check_diagonal_tensor_and_constraint():
    for delta in (Fraction(1, 20), Fraction(1, 10), Fraction(1, 5), Fraction(1, 4)):
        c = 4 * delta - 6 * delta**2
        h = 1 - 3 * delta
        powers = (1 - 2 * delta, delta, delta)
        energy = c / 15 - 3 * c**2 / 80
        pressures = [c * (1 + power) / 10 - c**2 / 80 for power in powers]
        assert sum(power * value for power, value in zip(powers, pressures)) == 3 * energy
        assert sum(pressures) - energy == c / 3
        pressure_gap = pressures[0] - pressures[1]
        assert pressure_gap == c * h / 10
        volume_response = 3 * energy - h * pressure_gap
        assert volume_response == c / 10 + 3 * c**2 / 80
        assert h * volume_response - pressure_gap == 3 * h * c**2 / 80
    print("Four exact diagonal tensor and volume response fixtures passed")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-charged-sharp-time-hadamard": "397b847f097d57fe4650c1ccd7098a0affd430ba6ec7f2bc48611092cc989cad",
        "radiation-charged-time-smeared-variance": "af1fbefe3ef5ac5f94eaaaffd4f89f74f932032f9e2137f1134691ed008fe25e",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest

    # The discrepancy is a polynomial of degree at most four in δ.
    for delta in (Fraction(1, 20), Fraction(1, 10), Fraction(1, 5),
                  Fraction(1, 4), Fraction(1, 3)):
        average = angular_average(lambda direction: fourth_symbol(delta, direction))
        c = 4 * delta - 6 * delta**2
        curvature = (4*c - 3*c**2/2) / 120 + (2*c - 3*c**2/2) / 60
        assert average == -curvature / 2
        assert curvature > 0
        print(f"delta={delta} angular average={average}")
    check_frequency_expansion()
    check_diagonal_tensor_and_constraint()


if __name__ == "__main__":
    main()
