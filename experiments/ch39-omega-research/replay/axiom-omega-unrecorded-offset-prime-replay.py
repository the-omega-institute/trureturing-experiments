"""Replay the ternary reference and the real prime-power recurrence."""

from itertools import product
from pathlib import Path
import runpy


root = Path(__file__).resolve().parent
base = runpy.run_path(str(root / "native-hidden-address-bit-replay.py"))
sp = base["sp"]
basis = base["QUATERNION_BASIS"]
left = base["left"]
right = base["right"]
conjugate = base["conjugate"]

b_left = (sp.Rational(1, 5), -sp.Rational(2, 7), sp.Rational(1, 3))
b_right = (-sp.Rational(1, 4), sp.Rational(3, 10), -sp.Rational(1, 6))


def sign_probability(signs, means):
    return sp.prod((1 + sign * mean) / 2 for sign, mean in zip(signs, means))


mean_slot = sp.zeros(4)
for left_signs, right_signs in product(base["SIGN_TRIPLES"], repeat=2):
    probability = sign_probability(left_signs, b_left) * sign_probability(right_signs, b_right)
    mean_slot += probability * base["left_gates"][left_signs] * base["right_gates"][right_signs]

mean_packet = mean_slot * mean_slot.T * mean_slot
v_left, v_right = sp.Matrix([1, *b_left]) / 2, sp.Matrix([1, *b_right]) / 2
a_left, a_right = v_left.dot(v_left) * v_left, v_right.dot(v_right) * v_right
assert mean_packet == left(a_left) * right(conjugate(a_right))
h = sp.trace(mean_packet) / 4
assert h == a_left[0] * a_right[0] >= sp.Rational(1, 64)
for axis, expected in enumerate(b_left, start=1):
    assert sp.trace(left(basis[axis]).T * mean_packet) / 4 == h * expected
for axis, expected in enumerate(b_right, start=1):
    assert sp.trace(right(conjugate(basis[axis])).T * mean_packet) / 4 == h * expected

x = sp.Symbol("x", real=True)
older, recent = 1, x
for exponent in range(2, 9):
    older, recent = recent, sp.expand(2 * x * recent - older)
    assert recent == sp.chebyshevt(exponent, x)

print("PASS. Ternary reference, all six normalized cosines, and prime-power recurrence.")
