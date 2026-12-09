"""Verify the controlled commutators of the single native address."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


native = run_path(str(Path(__file__).with_name("s-arc-native-balanced-mask-replay.py")))
basis = native["BASIS"]
multiply = native["quaternion_product"]
conjugate = native["conjugate"]


def action(gate, vector):
    left, right = gate
    return multiply(multiply(left, vector), conjugate(right))


def inverse(gate):
    return tuple(map(conjugate, gate))


def replay():
    identity = (basis[0], basis[0])
    rotor = (Fraction(1, 2),) * 4
    cycle = (rotor, rotor)
    cases = 0

    for start, target in ((1, 3), (2, 1), (3, 2)):
        for left, right in ((True, True), (True, False), (False, True)):
            gate = (basis[start if left else 0], basis[start if right else 0])
            expected = (basis[target if left else 0], basis[target if right else 0])
            for control, vector in product((False, True), basis):
                selected = cycle if control else identity
                actual = action(inverse(gate), vector)
                actual = action(inverse(selected), actual)
                actual = action(gate, actual)
                actual = action(selected, actual)
                assert actual == (action(expected, vector) if control else vector)
                cases += 1

    print(f"Verified {cases} signed coordinate commutator cases.")


if __name__ == "__main__":
    replay()
