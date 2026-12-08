"""Check exact half-time realization of canonical guarded normal arcs."""

from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from itertools import product
from pathlib import Path
from runpy import run_path


with redirect_stdout(StringIO()):
    quaternion = run_path(str(Path(__file__).with_name(
        "orthogonal-state-independent-echo-replay.py"
    )))
one, i, j, k = basis = quaternion["BASIS"]
roots = quaternion["ROOTS"]
action, conjugate, dot, gate, multiply = (
    quaternion[name] for name in ("action", "conjugate", "dot", "gate", "multiply")
)
half = Fraction(1, 2)
vertices = {tuple(sign * entry for entry in unit)
            for sign, unit in product((-1, 1), (*basis, *roots))}
regular = vertices - {i, tuple(-entry for entry in i)}
gates = [gate(address) for address in range(64)]


def half_step(factors, vector):
    left, right = [tuple(a + b for a, b in zip(one, root)) for root in factors]
    return tuple(value / 3 for value in action(left, right, vector))


def canonical_step(source, target, vector):
    x_dot = dot(vector, source)
    y_dot = dot(vector, target)
    x_coeff = (4 * x_dot - 2 * y_dot) / 3
    y_coeff = (4 * y_dot - 2 * x_dot) / 3
    return tuple(v + x_coeff * (y - x) - y_coeff * x
                 for v, x, y in zip(vector, source, target))


half_maps = {
    tuple(half_step(factors, axis) for axis in basis): factors for factors in gates
}
assert len(half_maps) == len(gates)
edge_gate = {}
for source, target in product(vertices, repeat=2):
    if dot(source, target) != half:
        continue
    factors = (multiply(target, conjugate(source)), multiply(conjugate(target), source))
    assert factors in gates
    assert half_step(factors, source) == target
    assert dot(source, action(*factors, source)) == -half
    canonical = tuple(canonical_step(source, target, axis) for axis in basis)
    assert half_maps[canonical] == factors
    edge_gate[source, target] = factors
assert len(edge_gate) == 192
assert sum(x in regular and y in regular for x, y in edge_gate) == 160
print("PASS: all 192 edges and all 160 regular edges have the claimed half-time gate.")
address_counts = Counter(edge_gate.values())
assert len(address_counts) == 32 and set(address_counts.values()) == {6}
assert {factors for (x, y), factors in edge_gate.items() if x in regular and y in regular} == set(
    address_counts
)
print("PASS: the 32 necessary direct half-pulse addresses each serve exactly six full-graph edges.")


for source, target in edge_gate:
    increment = multiply(conjugate(source), target)
    root_numerator = tuple(a + b for a, b in zip(one, increment))
    perpendicular = (0, -increment[2], increment[1], 0)
    initial = multiply(source, perpendicular)
    canonical = canonical_step(source, target, initial)
    for first_left, first_right in ((one, root_numerator), (root_numerator, one)):
        d_left = multiply(first_left, first_left)
        d_right = multiply(first_right, first_right)
        x_inverse = conjugate(source)
        left = multiply(multiply(source, d_left), x_inverse)
        assert tuple(value / 3 for value in multiply(multiply(left, source), d_right)) == target
        imbalanced = tuple(value / 3 for value in multiply(multiply(left, initial), d_right))
        difference = tuple(u - v for u, v in zip(imbalanced, canonical))
        assert dot(difference, difference) == dot(initial, initial)

        merged_left = multiply(multiply(source, multiply(first_right, first_left)), x_inverse)
        merged_right = multiply(first_right, first_left)
        balanced = tuple(value / 3 for value in multiply(multiply(merged_left, initial), merged_right))
        assert balanced == canonical
print("PASS: extremal rate imbalance reaches the same normal and midpoint interchange restores transport.")


with redirect_stdout(StringIO()):
    preparation = run_path(str(Path(__file__).with_name(
        "orthogonal-shortest-guarded-tangent-preparation-replay.py"
    )))

preparation_draws = 0
for sequence, weight in preparation["menu"]:
    trajectory = [one]
    for address in sequence:
        trajectory.append(multiply(trajectory[-1], roots[address]))
    assert trajectory[-1] == one and len(sequence) <= 5 and weight > 0
    for permutation, signs in preparation["relabelings"]:
        relabelled = [
            (x[0], *(signs[axis] * x[1 + permutation[axis]] for axis in range(3)))
            for x in trajectory
        ]
        assert set(relabelled) <= regular
        for source, target in zip(relabelled, relabelled[1:]):
            assert half_step(edge_gate[source, target], source) == target
        preparation_draws += 1
assert preparation_draws == 40
print("PASS: all 40 five-arc preparation draws use only these half-time gates.")


matched_triangles = 0
for coordinate, x, y in product((2, 3), roots, roots):
    def reflected(vector):
        return tuple(-v if axis == coordinate else v for axis, v in enumerate(vector))

    if reflected(x) != y:
        continue
    for source, target in ((one, x), (x, y), (y, one)):
        left, right = edge_gate[source, target]
        assert edge_gate[reflected(source), reflected(target)] == (
            reflected(conjugate(right)), reflected(conjugate(left))
        )
    matched_triangles += 1
assert matched_triangles == 16
print("PASS: all 16 angular-reflection triangle pairs keep the half-time factor law.")
