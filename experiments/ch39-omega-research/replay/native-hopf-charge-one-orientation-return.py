"""Exact common return of the charge-one orientation on matched Hurwitz words."""

from itertools import permutations, product

from sympy import I, Matrix, Rational, expand, eye, kronecker_product, simplify, sqrt, zeros


identity = eye(2)
paulis = (
    Matrix([[0, 1], [1, 0]]),
    Matrix([[0, -I], [I, 0]]),
    Matrix([[1, 0], [0, -1]]),
)
singlet = Matrix([0, 1, -1, 0]) / sqrt(2)
triplet = tuple(-kronecker_product(axis, identity) * singlet for axis in paulis)
frame = Matrix.hstack(singlet, *triplet)
assert frame.H * frame == eye(4)

source = (singlet + triplet[0]) / sqrt(2)
first_axis = kronecker_product(identity, paulis[0])
left_axis = kronecker_product(paulis[0], identity)
assert first_axis * source == source
assert left_axis * source == -source

root = (-1 + I*sqrt(3)) / 2
triplet_fourier = tuple(
    sum((expand(root**(row * column)) * vector for column, vector in enumerate(triplet)),
        zeros(4, 1)) / sqrt(3)
    for row in range(3)
)
analyzer = Matrix.hstack(singlet, *triplet_fourier)
assert (analyzer.H * analyzer - eye(4)).applyfunc(simplify).is_zero_matrix
base = (analyzer.H * source).applyfunc(simplify)
assert base == Matrix([1/sqrt(2), 1/sqrt(6), 1/sqrt(6), 1/sqrt(6)])
phases = {expand(sign * root**power) for sign, power in product((-1, 1), range(3))}
assert len(phases) == 6

hurwitz = [
    tuple(2 * sign * int(i == axis) for i in range(4))
    for axis, sign in product(range(4), (-1, 1))
] + list(product((-1, 1), repeat=4))
assert len(hurwitz) == 24
orientations = set()
rotations = set()
for scalar, x, y, z in hurwitz:
    unitary = (scalar * identity - I * sum(
        (value * axis for value, axis in zip((x, y, z), paulis)), zeros(2)
    )) / 2
    state = (kronecker_product(unitary, unitary) * source).applyfunc(simplify)
    rotation = tuple(
        tuple(simplify((left * unitary * right * unitary.H).trace() / 2) for right in paulis)
        for left in paulis
    )
    rotations.add(rotation)
    orientation = (frame.H * state).applyfunc(simplify)
    assert orientation[0] == 1 / sqrt(2)
    axes = [entry * sqrt(2) for entry in orientation[1:]]
    assert axes.count(0) == 2 and next(entry for entry in axes if entry) in (-1, 1)
    orientations.add(tuple(axes))

    readout = (analyzer.H * state).applyfunc(simplify)
    ratios = [simplify(entry / reference) for entry, reference in zip(readout, base)]
    assert ratios[0] == 1 and all(ratio in phases for ratio in ratios)
    assert [simplify(entry.conjugate() * entry) for entry in readout] == [
        Rational(1, 2), Rational(1, 6), Rational(1, 6), Rational(1, 6),
    ]
    reset = (analyzer * Matrix.diag(*(ratio.conjugate() for ratio in ratios)) * readout)
    assert (reset - source).applyfunc(simplify).is_zero_matrix

assert len(orientations) == 6
print("PASS. All 24 diagonal Hurwitz lifts give six orientations and one common four-outcome law.")
print("PASS. Sixth-root feedback returns the charge-one reference, including coherent word labels.")

strict_coordinate_lifts = [
    tuple(2 * int(i == axis) for i in range(4)) for axis in range(4)
]
strict_half_units = [(1, *signs) for signs in product((-1, 1), repeat=3)]
strict_projective = list(product(strict_coordinate_lifts, repeat=2))
strict_projective += [
    (left, right) for left, right in product(strict_half_units, repeat=2)
    if left[1]*left[2]*left[3] != right[1]*right[2]*right[3]
]
assert len(strict_projective) == 48
matched_lifts = [left for left, right in strict_projective if left == right]
assert matched_lifts == strict_coordinate_lifts
reversal = kronecker_product(-I * paulis[1], -I * paulis[1])
assert reversal * singlet == singlet and reversal * triplet[0] == -triplet[0]
even, odd = (eye(4) + reversal) / 2, (eye(4) - reversal) / 2
for sign in (-1, 1):
    state = (singlet + sign * triplet[0]) / sqrt(2)
    assert even * state == singlet / sqrt(2)
    assert odd * state == sign * triplet[0] / sqrt(2)
    assert (even + sign * odd) * state == source
print("PASS. For the strict matched catalogue, one ancillary binary reversal readout and sign feedback suffice.")

unit_rotation = tuple(tuple(int(i == j) for j in range(3)) for i in range(3))
assert len(rotations) == 12 and unit_rotation in rotations
for axis_order, signs in product(set(permutations((1, 3, 1))), product((-1, 1), repeat=3)):
    unequal_bloch = Matrix([component * sign for component, sign in zip(axis_order, signs)])
    squared_distances = [
        (Matrix(rotation) * unequal_bloch - unequal_bloch).norm()**2
        for rotation in rotations if rotation != unit_rotation
    ]
    assert min(squared_distances) == 8
print("PASS. A nonidentity matched Hurwitz recovery moves the unequal local Bloch vector by at least 2 sqrt(2) a.")
