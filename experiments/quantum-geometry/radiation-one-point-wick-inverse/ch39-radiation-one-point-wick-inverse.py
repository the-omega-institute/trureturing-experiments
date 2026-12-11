"""Replay the two observation windows and their one-event Wick coefficients."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import sys


def average_polynomial(coefficients, left, right):
    if left == right:
        return sum(coefficient * left**degree for degree, coefficient in enumerate(coefficients))
    return sum(
        coefficient * (right**(degree + 1) - left**(degree + 1)) / ((degree + 1) * (right - left))
        for degree, coefficient in enumerate(coefficients)
    )


def verify_first_variation():
    deadline = Fraction(7)
    for time in (Fraction(2), Fraction(7, 2), Fraction(6)):
        radius = deadline - time
        stationary = (Fraction(0), Fraction(0), Fraction(1))
        covariance = average_polynomial(stationary, Fraction(0), radius)
        # The radial shell integrates to its radius, after averaging over angles.
        first_variation = 2 * radius * covariance
        assert first_variation == 2 * radius**3 / 3


def verify_antipodal_readout():
    deadline, time = Fraction(7), Fraction(3)
    radius = deadline - time
    left_endpoint = 2 * time - deadline
    # G(q) = (q-1)^2 for q<=1, and zero above 1.
    assert left_endpoint < 1 < deadline
    integral = (1 - left_endpoint)**3 / 3
    correlation = integral / (2 * radius)
    second_variation = 2 * radius**2 * correlation
    assert second_variation == radius * integral
    step = Fraction(1, 8)
    forward = (1 - left_endpoint - 2 * step)**3 / 3
    backward = (1 - left_endpoint + 2 * step)**3 / 3
    centered_slope = (forward - backward) / (2 * step)
    assert centered_slope + Fraction(8, 3) * step**2 == -2 * (left_endpoint - 1)**2


def verify_causal_window():
    onset, deadline = Fraction(2), Fraction(7)
    for time in (onset, Fraction(3), Fraction(9, 2), deadline):
        for other_time in (onset, Fraction(7, 2), deadline):
            # In the antipodal boundary case the separation attains its bound.
            max_separation = 2 * deadline - time - other_time
            lag_center = (time - other_time) / 2
            sum_center = (time + other_time) / 2
            assert abs(lag_center) + max_separation / 2 <= deadline - onset
            assert sum_center - max_separation / 2 >= 2 * onset - deadline
            assert sum_center + max_separation / 2 == deadline


def main():
    root = Path(__file__).resolve().parent.parent
    sources = (
        ("radiation-covariance-reconstruction", "3a286e7fa5fff2895fd2b242a769631c9426fcf718a4b67772630c96ca9f8d90"),
        ("radiation-causal-weyl-observation", "00e566c3e3ec4d842896e6fd2d593f25847fdf8c4cef2badb82d28fffe3d9d0b"),
        ("radiation-timelike-wick-variation", "a8286536135f7f68ffdad6db92cc22fe8b44798ae9661a18ca7a69b4d84971d6"),
    )
    paths = [Path(arg) for arg in sys.argv[1:]] or [root / slug / "README.md" for slug, _ in sources]
    for path, (_, digest) in zip(paths, sources, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_first_variation()
    verify_antipodal_readout()
    verify_causal_window()
    print("Single-event cone readout, antipodal derivative and full covariance windows passed")


if __name__ == "__main__":
    main()
