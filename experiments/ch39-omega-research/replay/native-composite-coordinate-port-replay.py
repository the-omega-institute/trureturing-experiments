"""Verify the literal coordinate words and the real directional trace bit."""

from pathlib import Path
import runpy


root = Path(__file__).resolve().parent
base = runpy.run_path(str(root / "native-hidden-address-bit-replay.py"))
sp = base["sp"]
left = base["left"]
right = base["right"]
conjugate = base["conjugate"]
lift = base["lift"]
identity = base["IDENTITY"]


def gate(address):
    signs = [1 if address % prime == 0 else -1 for prime in (2, 3, 5, 7, 11, 13)]
    return left(lift(signs[:3])) * right(conjugate(lift(signs[3:])))


u = lift((1, 1, 1))
word = gate(1001) * gate(1)
assert word == gate(1001) * gate(30030)**2 == left(-u)
assert gate(30) * gate(30030) == word**2
assert word**3 == identity

left_axes, right_axes = base["left_axes"], base["right_axes"]
for i in range(3):
    for j in range(3):
        coordinate_change = word**((j - i) % 3)
        observable = -left_axes[i] * right_axes[j]
        diagonalized = coordinate_change * observable * coordinate_change.T
        assert diagonalized == sp.diag(*(1 if k in (0, j + 1) else -1 for k in range(4)))

signed_quaternions = [
    sign * element for sign in (-1, 1) for element in base["QUATERNION_BASIS"]
]
signed_quaternions.extend(
    sign * lift(signs) for sign in (-1, 1) for signs in base["SIGN_TRIPLES"]
)
signed_actions = {
    tuple(left(a) * right(conjugate(b)))
    for a in signed_quaternions for b in signed_quaternions
}
assert len(signed_actions) == 288
assert max(sp.trace(sp.Matrix(4, 4, action)) for action in signed_actions
           if action != tuple(identity)) == 2
sharp_word = gate(15015) * gate(30030).T
assert (sharp_word - identity).T * (sharp_word - identity) == identity

q = sp.Matrix([12, 3, 4, 0]) / 13
geometric_action = left(q) * right(conjugate(q))
for signs in base["SIGN_TRIPLES"]:
    native = lift(signs)
    action = left(native) * right(conjugate(native)) * geometric_action
    rotation = action[1:, 1:]
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        same = -left_axes[j] * right_axes[k]
        crossed = -left_axes[k] * right_axes[j]
        actual_mean = sp.trace((same - crossed) * action * same * action.T) / 8
        assert actual_mean == rotation[i, i] / 2

offset = sp.Symbol("offset", real=True)
first_half = (1 - sp.cos(offset)) / (2 * sp.pi)
second_half = (1 + sp.cos(offset)) / (2 * sp.pi)
overlap = 2 * (sp.integrate(first_half, (offset, 0, sp.pi / 2))
               + sp.integrate(second_half, (offset, sp.pi / 2, sp.pi)))
assert sp.simplify(overlap - (1 - 2 / sp.pi)) == 0
pair_capacity = sp.sin(offset)**2 / (4 * sp.pi)
assert sp.integrate(pair_capacity, (offset, 0, sp.pi)) == sp.Rational(1, 8)

print("PASS. Coordinate words, group separation, the real cofactor trace, and offset filter constants.")
