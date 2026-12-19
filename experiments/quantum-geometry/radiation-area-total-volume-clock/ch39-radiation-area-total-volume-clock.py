"""Exact interval and slope bounds for the total-volume clock."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path


PINS = {
    "radiation-planar-marked-development":
        "9b049698ae319b37c5be83aeba44d78e52ecac502aa45199d1cbf85748efbe27",
    "radiation-null-foot-area-clock":
        "2bef4f15f3bac4b32633d53e354d0cbe652ab6f70fcfd9ce8cf6d3f91c93002c",
}


def check_pins():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().sources
    for name, digest in PINS.items():
        path = root / name / "README.md"
        assert sha256(path.read_bytes()).hexdigest() == digest, path


def check_interval_bound():
    # A monotone affine null-foot map, with derivative lower bound m/M.
    count = 0
    for jacobian, offset, delta, point in product(
        (Q(1, 3), Q(2, 3), Q(5, 4)),
        (Q(-1), Q(0), Q(7, 5)),
        (Q(1, 20), Q(1, 7), Q(2, 5)),
        (Q(-2), Q(0), Q(3, 2))
    ):
        minimum, maximum = Q(1), Q(3)
        left = (point - offset - delta / minimum) / jacobian
        right = (point - offset + delta / minimum) / jacobian
        assert right - left <= 2 * maximum * delta / minimum**2
        count += 1
    return count


def check_slope_and_volume():
    count = 0
    low_metric, upper_metric = Q(1), Q(2)
    pmax = Q(1, 8)
    positive_rate = Q(1, 4)
    slope_rate = Q(1, 4)
    lower_tilt = Q(3, 4)
    assert lower_tilt**2 < 1 - pmax**2
    for p1, p2 in product((Q(i, 64) for i in range(-8, 9)), repeat=2):
        # For R(p)=sqrt(1-p^2), the squared lower bound on R
        # verifies |R'(p)| <= 2 pmax throughout the slope range.
        assert p1**2 <= (2 * pmax)**2 * (1 - p1**2)
        assert p2**2 <= (2 * pmax)**2 * (1 - p2**2)
        delta = abs(p2 - p1) / slope_rate if p1 != p2 else Q(1, 8)
        positive_term = positive_rate * delta * lower_tilt
        tilt_bound = upper_metric * 2 * pmax * abs(p2 - p1)
        assert positive_term - tilt_bound >= Q(1, 16) * delta
        assert low_metric > 0
        count += 1
    return count


if __name__ == "__main__":
    check_pins()
    print(f"{check_interval_bound()} interval bounds and "
          f"{check_slope_and_volume()} slope-volume bounds passed")
