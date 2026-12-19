"""Check the centered commutator cancellation and capture exponents."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path


SOURCES = {
    "normal": (
        "radiation-four-standing-normal-integral",
        "db0b1415c826be6752863d606d7e6353e3f67d5baea0f77104c328c0d80877fd",
    ),
    "outer": (
        "radiation-four-standing-outer-weight",
        "0f8ed9d8d0f261dc1df210359e9a50121063776514fb9a6bf6378df6172be46f",
    ),
    "completeness": (
        "radiation-four-standing-outer-completeness",
        "e9fcaff127b7efabe41cc79badbb903437abb1f55f316843d0c1ac3030e09ecd",
    ),
}


def check_centered_cancellations():
    checked = 0
    for left, right, entry in product(
        (F(-2, 3), F(0), F(7, 13)),
        (F(-2, 3), F(0), F(7, 13)),
        (F(-4, 7), F(5, 2)),
    ):
        midpoint = (left + right) / 2
        gap = left - right
        double_commutator = gap**2 * entry
        # For g(x)=x, f(x)=x³/3, the exact derivative on an
        # eigenspace matrix entry is the polynomial divided difference.
        divided_difference = (left**2 + left * right + right**2) / 3
        sandwich = left * right
        assert (divided_difference - sandwich) * entry == double_commutator / 3
        assert (divided_difference - midpoint**2) * entry == double_commutator / 12
        assert (sandwich - midpoint**2) * entry == -double_commutator / 4
        checked += 1
    return checked


def check_capture_exponents():
    checked = 0
    for root, center, gap in product(
        (F(1, 13), F(1, 7)), (F(2), F(5, 2)), (F(2, 3), F(7, 5))
    ):
        h = root**2
        delta = gap * root / (4 * center**2)
        assert center > gap * root
        inverse_gap = 1 / (center - gap * root) - 1 / center
        assert inverse_gap >= 4 * delta
        assert (h / delta)**2 / h == (4 * center**2 / gap)**2
        assert F(2, 5) * root**5 / delta**3 / h == F(2, 5) * (4 * center**2 / gap)**3
        checked += 1
    return checked


def main():
    parser = ArgumentParser(description=__doc__)
    siblings = Path(__file__).resolve().parent.parent
    for name, (directory, _) in SOURCES.items():
        parser.add_argument(
            f"--{name}", type=Path, default=siblings / directory / "README.md"
        )
    args = parser.parse_args()
    for name, (_, digest) in SOURCES.items():
        assert sha256(getattr(args, name).read_bytes()).hexdigest() == digest, name

    print(f"PASS {check_centered_cancellations()} centered matrix identities")
    print(f"PASS {check_capture_exponents()} inverse energy and rate checks")


if __name__ == "__main__":
    main()
