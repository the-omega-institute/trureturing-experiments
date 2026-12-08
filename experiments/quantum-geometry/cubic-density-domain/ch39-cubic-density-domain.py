"""Replay the two-vector norm bound with the actual transverse pair weights."""

from fractions import Fraction
from math import pi
from pathlib import Path
from runpy import run_path


NEIGHBOR = Path(__file__).absolute().parent.parent / "marked-mediator-vacuum"
cutoff_weight = run_path(str(NEIGHBOR / "ch39-marked-mediator-vacuum.py"))["cutoff_weight"]


def squared(columns):
    return sum(sum(value**2 for value in vec) for vec in columns)


def verify_two_outputs():
    difference = (Fraction(4, 5), Fraction(-3, 7))
    bound = squared((difference,)) / 2
    for first in (
        (Fraction(0), Fraction(0)),
        (Fraction(19, 8), Fraction(-2, 9)),
        tuple(-value / 2 for value in difference),
    ):
        second = tuple(a + b for a, b in zip(first, difference))
        assert squared((first, second)) >= bound
    assert squared((first, second)) == bound


def main():
    verify_two_outputs()
    c_squared, mu_squared = 0.64, 1.7
    # Sum the two Fourier harmonics of f=2*cos(x), with h=hbar=sigma_f=1.
    predicted_slope = pi * c_squared / 30
    for radius in (24, 48, 80):
        weight = cutoff_weight((1, 0, 0), radius, c_squared, mu_squared)
        lower_bound = weight / 32
        normalized = lower_bound / (radius * predicted_slope)
        print(f"R={radius}, normalized lower bound slope={normalized:.6f}")
    assert abs(normalized - 1) < 0.04


if __name__ == "__main__":
    main()
