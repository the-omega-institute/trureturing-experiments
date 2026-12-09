"""Verify the one-call hidden bit statistics and the optimality witness."""

from itertools import permutations, product

import sympy as sp


IDENTITY = sp.eye(4)
QUATERNION_BASIS = [IDENTITY[:, i] for i in range(4)]
SIGN_TRIPLES = tuple(product((-1, 1), repeat=3))


def multiply(q, r):
    a, b, c, d = q
    w, x, y, z = r
    return sp.Matrix([
        a*w - b*x - c*y - d*z,
        a*x + b*w + c*z - d*y,
        a*y - b*z + c*w + d*x,
        a*z + b*y - c*x + d*w,
    ])


def conjugate(q):
    return sp.Matrix([q[0], *(-component for component in q[1:])])


def left(q):
    return sp.Matrix.hstack(*(multiply(q, e) for e in QUATERNION_BASIS))


def right(q):
    return sp.Matrix.hstack(*(multiply(e, q) for e in QUATERNION_BASIS))


def lift(signs):
    return sp.Matrix([1, *signs]) / 2


left_axes = [left(e) for e in QUATERNION_BASIS[1:]]
right_axes = [right(e) for e in QUATERNION_BASIS[1:]]
paired_axes = [first * second for first in left_axes for second in right_axes]
matrix_basis = [IDENTITY, *left_axes, *right_axes, *paired_axes]
assert sp.Matrix.hstack(*(matrix.reshape(16, 1) for matrix in matrix_basis)).rank() == 16
assert all(matrix.T == matrix for matrix in paired_axes)
paired_gram = sp.Matrix(9, 9, lambda i, j: sp.trace(paired_axes[i] * paired_axes[j]) / 4)
assert paired_gram == sp.eye(9)

left_gates = {signs: left(lift(signs)) for signs in SIGN_TRIPLES}
right_gates = {signs: right(conjugate(lift(signs))) for signs in SIGN_TRIPLES}
for left_signs, right_signs in product(SIGN_TRIPLES, repeat=2):
    gate = left_gates[left_signs] * right_gates[right_signs]
    for axes, signs in ((left_axes, left_signs), (right_axes, right_signs)):
        for coordinate, target in enumerate(signs):
            e = axes[(coordinate + 1) % 3]
            f = axes[(coordinate + 2) % 3]
            contrast = sp.trace(e * gate * f * gate.T - f * gate * e * gate.T) / 4
            assert contrast == target
            total = -sp.trace(e * gate * f * gate.T + f * gate * e * gate.T) / 4
            assert total == signs[(coordinate + 1) % 3] * signs[(coordinate + 2) % 3]

for coordinate in range(3):
    quarter_turn = (QUATERNION_BASIS[0] + QUATERNION_BASIS[coordinate + 1]) / sp.sqrt(2)
    plus = right(conjugate(quarter_turn))
    minus = plus.T
    for matrix in matrix_basis:
        averaged = sum((gate * matrix * gate.T for gate in left_gates.values()), sp.zeros(4)) / 8
        difference = sum(
            (signs[coordinate] * gate * averaged * gate.T for signs, gate in right_gates.items()),
            sp.zeros(4),
        ) / 4
        assert difference == (plus * averaged * plus.T - minus * averaged * minus.T) / 2

for gates in (left_gates, right_gates):
    for matrix in matrix_basis:
        triple_parity = sum(
            (sp.prod(signs) * gate * matrix * gate.T for signs, gate in gates.items()),
            sp.zeros(4),
        )
        assert triple_parity == sp.zeros(4)

for requirements in product(range(3), repeat=3):
    slots = [set() for _ in range(3)]
    for coordinate, count in enumerate(requirements):
        available = [slot for slot in range(3) if slot != coordinate]
        for slot in available[:count]:
            slots[slot].add(coordinate)
    assert all(len(slot) <= 2 for slot in slots)
    assert all(sum(i in slot for slot in slots) == count for i, count in enumerate(requirements))

for exponents in product(range(3), repeat=3):
    if not any(exponents):
        continue
    counts = sum(exponents)
    weights = {i: [1] * exp for i, exp in enumerate(exponents) if exp}
    if counts == 1 or (counts == 2 and len(weights) == 2):
        weights[next(iter(weights))].extend((1, -1))
    elif counts == 2:
        spare = next(i for i in range(3) if i not in weights)
        weights[spare] = [1, -1]
    slots = [{} for _ in range(3)]
    for coordinate, assigned in weights.items():
        available = [i for i in range(3) if i != coordinate]
        if len(assigned) == 3:
            available = list(range(3))
        for slot, weight in zip(available, assigned):
            slots[slot][coordinate] = weight
    if not all(slots):
        empty = next(slot for slot in slots if not slot)
        donor = next(slot for slot in slots if len(slot) == 2)
        coordinate, weight = donor.popitem()
        empty[coordinate] = weight
    assert all(1 <= len(slot) <= 2 for slot in slots)
    assert tuple(sum(slot.get(i, 0) for slot in slots) for i in range(3)) == exponents
    coefficients = []
    for slot in slots:
        coordinates = tuple(slot)
        matrix = sp.zeros(3)
        if len(coordinates) == 2:
            i, j = coordinates
            matrix[i, j] = matrix[j, i] = sp.S.Half
        else:
            k = coordinates[0]
            i, j = (k + 1) % 3, (k + 2) % 3
            matrix[i, j], matrix[j, i] = -sp.S.Half, sp.S.Half
        coefficients.append(matrix)
    assert any(max(abs(x) for x in last * middle.T * first) == sp.Rational(1, 8)
               for first, middle, last in permutations(coefficients))

offset = sp.Symbol("offset", real=True)
density = (1 + sp.cos(offset)) / (2 * sp.pi)
zero_weight = 2 * (1 - sp.cos(offset))
first_weight = sp.exp(-sp.I * offset) - zero_weight / 2
assert sp.integrate(density * zero_weight, (offset, 0, 2 * sp.pi)) == 1
assert sp.integrate(density * zero_weight**2, (offset, 0, 2 * sp.pi)) == 2
assert sp.integrate(density * sp.expand_complex(first_weight),
                    (offset, 0, 2 * sp.pi)) == 0
assert sp.integrate(density * sp.expand_complex(first_weight * sp.conjugate(first_weight)),
                    (offset, 0, 2 * sp.pi)) == sp.Rational(3, 2)

spectator_turn = sp.Matrix([[0, -1], [1, 0]])
for matrix in [*left_axes, *right_axes]:
    observable = sp.kronecker_product(matrix, spectator_turn)
    assert observable.T == observable and observable**2 == sp.eye(8)

print("PASS. All 64 gates, bit and parity traces, lower-bound witnesses, and three-slot composite schedules.")
