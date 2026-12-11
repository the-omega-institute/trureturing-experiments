"""Replay rational bounds for the shifted reflection-symmetric pure scaffold."""

from fractions import Fraction
from hashlib import sha256
from math import cos, isclose
from pathlib import Path
import sys


def verify_bulk_filter():
    eta0 = Fraction(1)
    shift = 16 * eta0
    half_width = shift / 16
    center = 9 * shift / 8
    left_weight, right_weight = Fraction(9, 8), -Fraction(1, 8)
    assert left_weight + right_weight == 1
    assert left_weight * center + right_weight * 3 * center == 27 * shift / 32
    assert center - half_width >= shift + eta0
    assert 3 * center - half_width - shift >= shift

    # The triple-angle formula gives the exact cubic coefficients.
    triple_angle = (Fraction(-3), Fraction(4))
    linear = left_weight + right_weight * triple_angle[0]
    cubic = right_weight * triple_angle[1]
    assert (linear, cubic) == (Fraction(3, 2), Fraction(-1, 2))
    for angle in (0, 0.37, 1.2, 2.8, 3.14):
        u = cos(angle)
        transform = float(left_weight) * u + float(right_weight) * cos(3 * angle)
        assert isclose(transform, float(linear) * u + float(cubic) * u**3, abs_tol=1e-15)
        assert abs(transform) <= 1


def triangle_energy_bound(half_width):
    cutoff = 1 / half_width
    below = cutoff**2 / 2
    above = 1 / (2 * cutoff**2 * half_width**4)
    return below + above


def verify_deadline_bound():
    eta0 = Fraction(1)
    shift = 16 * eta0
    edge_half_width = eta0 / 2
    edge_center = shift + 2 * eta0
    assert edge_center - edge_half_width >= shift + eta0
    assert 1 / (edge_center + edge_half_width - shift)**2 == 4 / (25 * eta0**2)
    assert triangle_energy_bound(shift / 16) == 256 / shift**2
    assert triangle_energy_bound(edge_half_width) == 4 / eta0**2

    anomaly_ratio = Fraction(1, 360)
    edge_weight = anomaly_ratio / 100
    assert 0 < edge_weight <= Fraction(1, 32)
    mean = (1 - edge_weight) * 27 * shift / 32 + edge_weight * edge_center
    assert mean <= shift

    coefficient = 4 * anomaly_ratio * edge_weight / 25 - 8 * edge_weight**2
    assert coefficient == Fraction(1, 162000000)
    threshold_squared = (512 + anomaly_ratio / 8) / coefficient
    assert 288000**2 < threshold_squared < 289000**2

    # At the claimed excluded delay, the anomaly lower bound exceeds the energy upper bound.
    shift = 289000 * eta0
    anomaly_lower = anomaly_ratio * (4 * edge_weight / (25 * eta0**2) - 1 / (8 * shift**2))
    energy_upper = 512 / shift**2 + 8 * edge_weight**2 / eta0**2
    assert anomaly_lower > energy_upper
    print(f"Exact contradiction at M/eta0 = {shift / eta0}: anomaly lower bound > energy upper bound")


def main():
    root = Path(__file__).resolve().parent.parent
    sources = (
        ("radiation-pure-covariance-delay", "8c383d1fd36a651603dac8d1e4e7837f94bc383e38b9c689062aae13be20e85e"),
        ("radiation-wick-square-stability", "67a48459d81d6695033b078a67804edd1d5c5c6db1eeab7217eb6f0ef756cd66"),
        ("radiation-covariance-reconstruction", "3a286e7fa5fff2895fd2b242a769631c9426fcf718a4b67772630c96ca9f8d90"),
    )
    paths = [Path(argument) for argument in sys.argv[1:]] or [root / slug / "README.md" for slug, _ in sources]
    for path, (_, digest) in zip(paths, sources, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_bulk_filter()
    verify_deadline_bound()


if __name__ == "__main__":
    main()
