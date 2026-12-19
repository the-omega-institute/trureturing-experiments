"""Replay the isolated mixed energy response and its ambiguity."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
EXPECTED = (
    ("energy.md", "14029ed135ceaa0a97d01b30614e8458d7e543567af29e04ce2091a88890a7fa"),
    ("wick.md", "d270ccab6fa0ce5f7535e219b500af8afdb0a887fb5087a7ba42591e6ad3e7c9"),
)


def check_sources(arguments):
    paths = (
        tuple(map(Path, arguments))
        if arguments else tuple(HERE / "pinned" / name for name, _ in EXPECTED)
    )
    if len(paths) != len(EXPECTED):
        raise SystemExit("Supply the energy and general-cone Wick READMEs.")
    for path, (_, expected) in zip(paths, EXPECTED):
        actual = sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            raise SystemExit(f"{path} had digest {actual}; expected {expected}")


def rectangular_difference(kernel, first, second, anchor):
    return kernel(first, second) - kernel(first, anchor) - kernel(anchor, second) + kernel(anchor, anchor)


def main(arguments):
    check_sources(arguments)
    time = Q(7)
    left, right = Q(3), Q(5)
    first_radius, second_radius = time - left, time - right
    direction_dot = Q(3, 5)
    spatial_gap_squared = (first_radius**2 + second_radius**2
                           - 2 * first_radius * second_radius * direction_dot)
    spacelike_margin = spatial_gap_squared - (left - right)**2
    assert spacelike_margin == 2 * first_radius * second_radius * (1 - direction_dot) == Q(32, 5)
    assert 1 + direction_dot == Q(8, 5)

    # Use the physical free mode h=x_1/t for A=1. The first ray
    # lies along e_1, and the second has e_1 component 3/5.
    def constant_cross(first, second):
        first_value = (time - first) / first
        second_value = direction_dot * (time - second) / second
        positive = (first_value + 2) * (second_value + 2)
        negative = (first_value - 2) * (second_value - 2)
        return positive - negative

    assert constant_cross(left, right) == Q(472, 75)
    assert constant_cross(left, right) != constant_cross(time, right)
    assert rectangular_difference(constant_cross, left, right, time) == 0

    # The physical solution h=1/t comes from the constant conformal wave.
    def visible_product(first, second):
        return 1 / (first * second)

    difference = rectangular_difference(visible_product, left, right, time)
    assert difference == (1 / left - 1 / time) * (1 / right - 1 / time) == Q(8, 735)
    weighted_difference = (1 + direction_dot) * difference
    assert weighted_difference == Q(64, 3675)

    print(f"collar spacelike margin={spacelike_margin}")
    print(f"nonconstant Hadamard covariance difference={constant_cross(left, right)}")
    print(f"angular-weighted mixed difference of nonseparable fixture={weighted_difference}")
    print("pinned inputs, separated collar geometry, and constant-slot ambiguity passed")


if __name__ == "__main__":
    main(sys.argv[1:])
