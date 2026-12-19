"""Check the exact h-scale cancellation and exponent bounds at the wells."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path

PRIOR_SHA = "cde196928f5d751ba1a4f3e81f52edc4c37a53304e013daa168f6290e61f9208"


def check_row_scaling(alpha):
    checked = 0
    for h_order, max_normal_degree in ((1, 2), (2, 3), (3, 4), (4, 4)):
        for normal_degree in range(max_normal_degree + 1):
            # In the first row, cancellation leaves the factor v-K.
            position_factor = int(h_order == 1)
            for longitudinal_derivatives in range(3):
                normal_derivatives = 2 - longitudinal_derivatives
                if normal_derivatives > normal_degree:
                    continue
                remaining_position = max(0, position_factor - longitudinal_derivatives)
                remaining_normal = normal_degree - normal_derivatives
                exponent = h_order - normal_degree + alpha * (
                    remaining_position + remaining_normal
                )
                assert exponent >= alpha - 1
                checked += 1

    assert 1 - 2 * alpha > 0
    assert 1 - 4 * alpha > Q(1, 2)
    assert 2 + (alpha - 1) == 1 + alpha
    return checked


def check_axial_force(cubic, opening):
    center = 3 * cubic / (4 * opening)

    def potential(x):
        return -opening * x**4 + cubic * x**3

    def force(x):
        return -4 * opening * x**3 + 3 * cubic * x**2

    assert force(center) == 0
    for ratio in (Q(15, 16), Q(31, 32), Q(33, 32), Q(17, 16)):
        x = ratio * center
        drift = (x - center) * force(x) + potential(center) - potential(x)
        assert drift < 0


def check_high_band(radius, h):
    threshold = radius**2 / 16
    base = Q(2)
    shift = Q(3)
    for delta in (threshold, 2 * threshold, Q(1, 2), Q(8)):
        inverse = 1 / (shift + delta / h)
        assert (base + delta) * inverse**2 <= (
            base / threshold**2 + 1 / threshold
        ) * h**2


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument(
        "--polynomial",
        type=Path,
        default=sibling / "radiation-four-standing-well-tightness/README.md",
    )
    args = parser.parse_args()
    assert sha256(args.polynomial.read_bytes()).hexdigest() == PRIOR_SHA
    checked_rows = check_row_scaling(Q(1, 16))
    for cubic, opening in product((Q(1, 8), Q(2, 3), Q(7, 5)), (Q(1, 2), Q(11, 6))):
        check_axial_force(cubic, opening)
    for radius, h in product((Q(1, 2), Q(1, 4)), (Q(1, 65536), Q(1, 4294967296))):
        check_high_band(radius, h)
    print(checked_rows, "exact local Hessian exponent bounds")
    print("24 exact axial force checks and 16 high-band inverse bounds")


if __name__ == "__main__":
    main()
