"""Verify source pins and exact algebra for the shrinking energy window."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path


SOURCES = {
    "normal": (
        "radiation-four-standing-normal-integral",
        "db0b1415c826be6752863d606d7e6353e3f67d5baea0f77104c328c0d80877fd",
    ),
    "spectral": (
        "radiation-four-standing-spectral-capture",
        "6b32e4a5cfd65ee9426f8ff8eda83d7329b1f48f16e0edbeb7176b96cf317211",
    ),
}


def check_axial_rows():
    checks = 0
    for gamma, cubic, opening in product(
        (Fraction(4, 3), Fraction(2), Fraction(5, 2)),
        (Fraction(-3, 5), Fraction(0), Fraction(4, 7)),
        (Fraction(3, 11), Fraction(5, 9)),
    ):
        alpha = 1 - gamma / 3
        derivative_plus_damping = (3 - gamma) * cubic
        dilation_cubic = -3 * alpha * cubic
        assert derivative_plus_damping + dilation_cubic == 0

        quartic = -(3 - gamma) * opening - opening + 4 * alpha * opening
        assert quartic == -gamma * opening / 3 < 0
        epsilon = Fraction(1, 4)
        principal_margin = 3 - gamma - alpha * (2 + epsilon)
        assert principal_margin == alpha * (1 - epsilon) > 0
        checks += 1
    return checks


def check_inverse_cutoff():
    checks = 0
    for origin, width, scaled_gap in product(
        (Fraction(2), Fraction(5, 2)),
        (Fraction(1, 97), Fraction(1, 45)),
        (Fraction(6, 5), Fraction(7, 4)),
    ):
        gamma = Fraction(2)
        beta = Fraction(13, 16)
        inverse = 1 / origin - width * scaled_gap
        logistic = gamma * inverse * (1 - origin * inverse) / width
        assert logistic == gamma * (1 - origin * width * scaled_gap) * scaled_gap
        assert beta * scaled_gap - logistic < 0
        checks += 1
    return checks


def check_scales():
    checks = 0
    for rho, beta in (
        (Fraction(1, 2), Fraction(3, 4)),
        (Fraction(3, 4), Fraction(13, 16)),
        (Fraction(4, 5), Fraction(33, 40)),
    ):
        start_ratio = 1 - rho / beta
        assert 0 < start_ratio < 1
        assert beta * (1 - start_ratio) == rho
        assert Fraction(5, 2) - 3 * beta > 0
        assert 1 - rho > 0
        assert 1 - rho / 3 > 0
        dispersive_radius = 1 - rho / 3
        elliptic_radius = (3 - rho) / 4
        assert 3 - 3 * dispersive_radius == rho
        assert 3 - 4 * elliptic_radius == rho
        # Small factors in the derivatives of a critical quadratic square.
        assert rho / 6 + rho / 3 == rho / 2
        assert Fraction(1, 2) + rho / 3 > rho / 2
        checks += 1
    assert 1 - Fraction(5, 6) / 3 == Fraction(13, 18)
    assert (3 - Fraction(5, 6)) / 4 == Fraction(13, 24)
    return checks


def main():
    parser = ArgumentParser(description=__doc__)
    siblings = Path(__file__).resolve().parent.parent
    for name, (directory, _) in SOURCES.items():
        parser.add_argument(f"--{name}", type=Path, default=siblings / directory / "README.md")
    args = parser.parse_args()
    for name, (_, digest) in SOURCES.items():
        assert sha256(getattr(args, name).read_bytes()).hexdigest() == digest, name

    print(f"PASS {check_axial_rows()} cubic cancellation and quartic damping checks")
    print(f"PASS {check_inverse_cutoff()} inverse cutoff signs")
    print(f"PASS {check_scales()} simultaneous clock and symbol scales")


if __name__ == "__main__":
    main()
