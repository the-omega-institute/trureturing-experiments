#!/usr/bin/env python3
"""Check the pure stationary-mode and signed-radius algebra."""

import argparse
from fractions import Fraction
from hashlib import sha256
from math import cos, sin
from pathlib import Path


def gram_split(frequency, vacuum_scale, velocity_spectrum, root):
    assert root**2 == velocity_spectrum**2 + 4 * vacuum_scale**2 * frequency**6
    reduced_position = (
        2 * vacuum_scale**2 * frequency**3 / (root + velocity_spectrum)
    )
    return reduced_position - vacuum_scale


def check_phases():
    frequency, t, b, s = 1.25, 3.25, 2.5, 0.75
    projected_cosine, projected_sine = 0.45, -1.3
    lag = frequency * (b - s)
    d1_cos, d1_sin = (
        sin(lag) * coefficient / frequency for coefficient in (projected_cosine, projected_sine)
    )
    d2_cos, d2_sin = (
        cos(lag) * coefficient for coefficient in (projected_cosine, projected_sine)
    )
    current_phase, data_phase = frequency * t, frequency * (t - b)
    direct = 2 * (
        cos(current_phase) * (d1_cos * cos(data_phase) + d2_cos * sin(data_phase) / frequency)
        + sin(current_phase) * (d1_sin * cos(data_phase) + d2_sin * sin(data_phase) / frequency)
    )
    constant = (
        d1_cos * cos(frequency * b) - d2_cos * sin(frequency * b) / frequency
        + d1_sin * sin(frequency * b) + d2_sin * cos(frequency * b) / frequency
    )
    oscillatory = (
        1j * complex(projected_cosine, projected_sine)
        * complex(cos(frequency * s - 2 * current_phase), sin(frequency * s - 2 * current_phase))
        / frequency
    )
    assert abs(direct - constant - oscillatory.real) < 2e-15


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pure", type=Path)
    parser.add_argument("mixed", type=Path)
    args = parser.parse_args()
    for path, digest in (
        (args.pure, "0777df15a493aba458d0dd8c959eef519763e9279d74ea51f1fec9f03ef9232a"),
        (args.mixed, "2aa7afed295a3f0066e0cb090708784f571c0fd4b122dd919a106df5b1ef68a4"),
    ):
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected source version: {path}")

    # An explicit signed spectral fixture with rational square roots at ±r.
    h = Fraction(1)
    gamma = Fraction(7, 96)
    r = Fraction(1)
    even = Fraction(25, 12)
    positive, negative = even - 8 * gamma * r**3, even + 8 * gamma * r**3
    c_right = gram_split(r, h, positive, Fraction(5, 2))
    c_left = gram_split(-r, h, negative, Fraction(10, 3))
    assert positive == Fraction(3, 2) and negative == Fraction(8, 3)
    assert c_right == Fraction(-1, 2) and c_left == Fraction(-4, 3)

    q_right = h + c_right
    v_right = q_right + positive
    assert q_right * v_right == h**2
    h_plus = complex(2, 3)
    forward_coefficient = 4 * gamma
    backward_coefficient = h - forward_coefficient + (c_right + c_left) / 2
    h_minus = -backward_coefficient * h_plus / forward_coefficient
    assert abs((h - forward_coefficient + c_left) * h_plus.conjugate()
               + forward_coefficient * h_minus.conjugate()
               + ((h - forward_coefficient + c_right) * h_plus
                  + forward_coefficient * h_minus).conjugate()) < 2e-15

    check_phases()
    print("The signed stationary spectrum and the propagated cross phase agree.")


if __name__ == "__main__":
    main()
