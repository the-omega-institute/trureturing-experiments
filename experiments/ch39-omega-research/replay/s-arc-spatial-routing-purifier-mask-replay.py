"""Replay the clean depth-one query specialization and quaternion mask signs."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


native = run_path(str(Path(__file__).with_name("s-arc-native-balanced-mask-replay.py")))
basis = native["BASIS"]
multiply = native["quaternion_product"]
conjugate = native["conjugate"]


def initialized_query(address, payload):
    # HannSpatialQram.correctness with depth 1 and data (false, true).
    return address, payload ^ address


def replay():
    queried_bits = ((0,), (1,), (0, 1))
    cases = 0
    for axis, coordinate, initial_drive in product((1, 2, 3), range(4), (0, 1)):
        digits = divmod(coordinate, 2)
        drive = initial_drive
        for bit in queried_bits[axis - 1]:
            address, drive = initialized_query(digits[bit], drive)
            assert address == digits[bit]
        pole = basis[axis]
        sign = (-1) ** (drive ^ initial_drive)
        assert multiply(multiply(pole, basis[coordinate]), conjugate(pole)) == tuple(
            sign * component for component in basis[coordinate]
        )
        cases += 1

    rotor = (Fraction(1, 2),) * 4
    first = tuple(Fraction(c, 2) for c in (1, 1, -1, -1))
    second = tuple(Fraction(c, 2) for c in (1, 1, 1, -1))
    assert multiply(rotor, first) == second
    assert multiply(second, conjugate(first)) == rotor
    for axis, expected in ((1, 3), (2, 1), (3, 2)):
        rotated = multiply(multiply(rotor, basis[axis]), conjugate(rotor))
        assert multiply(rotated, conjugate(basis[axis])) == basis[expected]
    print(f"Verified {cases} clean query mask cases and all one-sided frame generators.")


if __name__ == "__main__":
    replay()
