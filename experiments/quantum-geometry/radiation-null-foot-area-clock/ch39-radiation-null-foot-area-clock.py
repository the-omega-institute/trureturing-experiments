"""Exact examples of null-foot clock bounds and integrated BV sources."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path


PINS = {
    "radiation-planar-marked-development":
        "9b049698ae319b37c5be83aeba44d78e52ecac502aa45199d1cbf85748efbe27",
    "radiation-curved-volume-clock-obstruction":
        "aabb4952f6f16e403afc0247ab12e3cbe68a5d7d42265be0b1dfee1cc24916b2",
}


def check_pins():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().sources
    for name, expected in PINS.items():
        path = root / name / "README.md"
        assert sha256(path.read_bytes()).hexdigest() == expected, path


def integrated_step(time, foot, speed, direction):
    """Integrate 1_{x >= speed*t} along x=foot-direction*t."""
    coefficient = speed + direction
    assert coefficient
    crossing = foot / coefficient
    bounded = max(Q(0), min(time, crossing))
    return bounded if coefficient > 0 else time - bounded


def check_transverse_source():
    checked = 0
    for speed, direction, time in product(
        (Q(-3, 4), Q(0), Q(4, 5)), (-1, 1), (Q(1, 8), Q(1, 2), Q(1))
    ):
        bound = 1 / abs(speed + direction)
        # The null integral of a timelike moving jump is continuous in its foot.
        feet = [Q(i, 16) for i in range(-32, 33)]
        values = [integrated_step(time, foot, speed, direction) for foot in feet]
        for left, right in zip(values, values[1:]):
            assert 0 <= left <= time and 0 <= right <= time
            assert abs(right - left) <= bound / 16
            checked += 1
    return checked


def check_null_clock():
    checked = 0
    minimum, maximum = Q(1), Q(4)
    for plus, minus, speed, density in product(
        (Q(1), Q(5, 2), Q(4)), (Q(1), Q(3), Q(4)),
        (Q(-4, 5), Q(0), Q(2, 3)), (Q(1, 4), Q(2))
    ):
        time_derivative = (plus + minus) / 2
        space_derivative = (plus - minus) / 2
        assert minimum <= time_derivative <= maximum
        assert time_derivative - abs(space_derivative) >= minimum
        assert time_derivative**2 - space_derivative**2 == plus * minus
        clock_time_derivative = 1 / time_derivative
        slope = -space_derivative / time_derivative
        assert 1 / maximum <= clock_time_derivative <= 1 / minimum
        assert abs(slope) <= 1 - minimum / maximum
        assert density * (1 - speed * slope) >= density * minimum / maximum
        checked += 1
    return checked


if __name__ == "__main__":
    check_pins()
    print(f"{check_transverse_source()} null-integral cases, "
          f"{check_null_clock()} exact clock cases passed")
