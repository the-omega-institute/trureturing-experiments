"""Verify the trapping and energy-squeeze implications over rationals."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path

PINS = {
    "slab": ("radiation-four-standing-classical-capture",
             "29298b49974937821c76396c09d4ddab616bf3fd28784641786acad7c33d877f"),
    "normal": ("radiation-four-standing-normal-integral",
               "db0b1415c826be6752863d606d7e6353e3f67d5baea0f77104c328c0d80877fd"),
    "radial": ("radiation-four-standing-radial-centers",
               "7cea4ab2b29151b4760b798161c139b128526b96e461611b043bafe9ed70f593"),
}


def trapping_fixture(drift_floor, radius_constant, angular_gap):
    """Compare positive energy and the impossible off-cone normal bound."""
    energy_ceiling = Q(3)
    error_coefficient = Q(2)
    radius_floor = min(Q(1, 2), drift_floor / (4 * radius_constant))
    # Set h0 = scale^6 so both the cube and fourth power are exact.
    scale = min(Q(1, 16), angular_gap * radius_floor**4 / (8 * energy_ceiling),
                drift_floor / (8 * error_coefficient))
    h0 = scale**6
    retained_energy = drift_floor * scale**3 - error_coefficient * h0
    assert retained_energy > radius_constant * (radius_floor * scale)**3
    assert angular_gap * (radius_floor * scale)**4 / h0 > energy_ceiling


def squeeze_fixture(cubic, opening):
    """Check the exact factorization that makes the endpoint squeeze strict."""
    center = 3 * cubic / (4 * opening)
    maximum = cubic * center**3 / 4
    assert maximum == -opening * center**4 + cubic * center**3
    for ratio in (Q(1, 16), Q(1, 2), Q(7, 8), Q(1), Q(9, 8), Q(2), Q(5)):
        v = ratio * center
        defect = maximum + opening * v**4 - cubic * v**3
        assert defect == opening * center**4 * (ratio - 1)**2 * (
            ratio**2 + 2 * ratio / 3 + Q(1, 3)
        )
        assert defect >= 0
        assert (defect == 0) == (v == center)


def main():
    parser = ArgumentParser(description=__doc__)
    siblings = Path(__file__).resolve().parent.parent
    for name, (directory, _) in PINS.items():
        parser.add_argument("--" + name, type=Path,
                            default=siblings / directory / "README.md")
    args = parser.parse_args()
    for name, (_, digest) in PINS.items():
        assert sha256(getattr(args, name).read_bytes()).hexdigest() == digest

    for row in product((Q(1, 5), Q(4, 3), Q(3)),
                       (Q(2, 5), Q(2), Q(7)),
                       (Q(1, 7), Q(2, 3), Q(3, 2))):
        trapping_fixture(*row)
    for row in product((Q(1, 5), Q(4, 3), Q(3)), (Q(1, 7), Q(2, 3), Q(3, 2))):
        squeeze_fixture(*row)
    print("27 exact cone trapping fixtures and 63 energy-defect factorizations")


if __name__ == "__main__":
    main()
