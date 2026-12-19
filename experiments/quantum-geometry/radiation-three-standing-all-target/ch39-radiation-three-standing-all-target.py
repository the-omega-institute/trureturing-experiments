"""Verify the quartic positive-current monomial bounds and tail comparison."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

COMPARISON_SHA = "c718ce8fdf6b784d9286e2f596d84e3118611cf56ec8030f7f12ee08e93f3226"


def check_current_degrees():
    leading, first, third = 0, 0, 0
    for position, momentum, transverse in product(range(5), repeat=3):
        if position + momentum + transverse > 4 or momentum == 0:
            continue
        if position == 3:
            assert (momentum, transverse) == (1, 0)
            leading += 1
        else:
            normal = momentum - 1 + transverse
            assert normal <= 3 - position
            if position == 2:
                # Cauchy–Schwarz against the leading current leaves
                # at most a square of one normal letter.
                assert 2 * normal <= 2
            else:
                assert (normal + 1) // 2 <= 2
            first += 1
        if momentum >= 3:
            assert position + momentum - 3 + transverse <= 1
            third += 1
    assert (leading, first, third) == (1, 19, 4)
    for length, radius_ratio, radial_derivative in product(
        (1, 4, 20), (Fraction(1, 2), Fraction(1), Fraction(4)),
        (Fraction(0), Fraction(1, 3), Fraction(2))
    ):
        for end in (-1, 1):
            x = end * length * radius_ratio
            derivative = end * radial_derivative / length
            assert x**3 * derivative >= 0
            assert (x**2 * derivative)**2 <= 8 * x**3 * derivative
    print("exact current degrees: one leading term, 19 lower first terms, four third terms")


def main():
    parser = ArgumentParser(description=__doc__)
    path = Path(__file__).resolve().parent.parent / "radiation-coupled-all-target-closure"
    parser.add_argument("--comparison", type=Path,
                        default=path / "ch39-radiation-coupled-all-target-closure.py")
    args = parser.parse_args()
    check_current_degrees()
    assert sha256(args.comparison.read_bytes()).hexdigest() == COMPARISON_SHA
    run_path(str(args.comparison))["main"]()


if __name__ == "__main__":
    main()
