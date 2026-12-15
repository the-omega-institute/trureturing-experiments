"""Verify the orthogonal 2-by-4 witness with integer matrices and exact elimination."""

import json
from fractions import Fraction
from itertools import product


def identity(size):
    return tuple(tuple(int(i == j) for j in range(size)) for i in range(size))


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(left, right):
    return tuple(tuple(sum(a * b for a, b in zip(row, col))
                       for col in transpose(right)) for row in left)


def scale(scalar, matrix):
    return tuple(tuple(scalar * entry for entry in row) for row in matrix)


def add(left, right):
    return tuple(tuple(a + b for a, b in zip(row, other))
                 for row, other in zip(left, right))


def block(left, right):
    return tuple(row + (0,) * len(right) for row in left) + tuple(
        (0,) * len(left) + row for row in right
    )


def tensor(left, right):
    return tuple(tuple(a * b for a in row for b in other)
                 for row in left for other in right)


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def flatten(matrix):
    return tuple(entry for row in matrix for entry in row)


def matrix_unit(size, i, j):
    return tuple(tuple(int((a, b) == (i, j)) for b in range(size))
                 for a in range(size))


def exact_rank(rows):
    pivots = {}
    for row in rows:
        residual = list(map(Fraction, row))
        for column, pivot_row in sorted(pivots.items()):
            coefficient = residual[column]
            if coefficient:
                residual = [a - coefficient * b for a, b in zip(residual, pivot_row)]
        pivot = next((i for i, value in enumerate(residual) if value), None)
        if pivot is not None:
            pivots[pivot] = [value / residual[pivot] for value in residual]
    return len(pivots)


def commutant_dimension(gates):
    size = len(gates[0])
    constraints = [
        tuple(entry for gate in gates for entry in flatten(
            add(multiply(gate, unit), scale(-1, multiply(unit, gate)))
        ))
        for i, j in product(range(size), repeat=2)
        for unit in [matrix_unit(size, i, j)]
    ]
    return size**2 - exact_rank(constraints)


def factor_basis(size, sign):
    units = [matrix_unit(size, i, j) for i in range(size) for j in range(i + 1, size)]
    off_diagonal = [add(unit, scale(sign, transpose(unit))) for unit in units]
    return ([matrix_unit(size, i, i) for i in range(size)] if sign == 1 else []) + off_diagonal


def verify():
    i2, i4, i8 = (identity(n) for n in (2, 4, 8))
    zero2, zero4 = scale(0, i2), scale(0, i4)
    s = ((0, -1), (1, 0))
    z = ((1, 0), (0, -1))
    x = ((0, 1), (1, 0))
    local_gates = (
        (s, i4),
        (z, block(i2, s)),
        (i2, block(s, i2)),
        (i2, block(z, i2)),
    )
    gates = tuple(tensor(a, b) for a, b in local_gates)
    assert all(multiply(transpose(gate), gate) == i8 for gate in gates)
    assert multiply(gates[1], gates[1]) == tensor(i2, block(i2, scale(-1, i2)))

    scalar = tensor(i2, block(i2, zero2))
    quaternion_identity = tensor(i2, block(zero2, i2))
    p = tensor(i2, block(zero2, s))
    q = tensor(s, block(zero2, z))
    pq = multiply(p, q)
    basis = [scalar, quaternion_identity, p, q, pq]
    assert [trace(scalar), trace(quaternion_identity)] == [4, 4]
    assert add(scalar, quaternion_identity) == i8
    assert multiply(scalar, quaternion_identity) == scale(0, i8)
    assert all(multiply(quaternion_identity, part) == part for part in basis[1:])
    assert all(multiply(part, part) == scale(-1, quaternion_identity) for part in basis[2:])
    assert all(transpose(part) == scale(-1, part) for part in basis[2:])
    assert pq == scale(-1, multiply(q, p))
    assert all(multiply(gate, part) == multiply(part, gate)
               for gate, part in product(gates, basis))
    dimension = commutant_dimension(gates)
    assert dimension == exact_rank(map(flatten, basis)) == 5

    gram = [[Fraction(trace(multiply(transpose(a), b)), 8) for b in basis] for a in basis]
    assert gram == [list(row) for row in scale(Fraction(1, 2), identity(5))]
    # The basis verifies the trace formula for arbitrary real quaternion coordinates.
    # The antipode of the identity point reverses the quaternion part only.
    antipode = add(scalar, scale(-1, quaternion_identity))
    assert trace(antipode) == 0

    products = [tensor(a, b) for a, b in product(factor_basis(2, 1), factor_basis(4, 1))]
    extra_products = [tensor(a, b) for a, b in product(factor_basis(2, -1), factor_basis(4, -1))]
    ranks = [exact_rank(map(flatten, rows)) for rows in (products, extra_products, products + extra_products)]
    assert ranks == [30, 6, 36]
    missing = tensor(s, block(s, zero2))
    assert transpose(missing) == missing and trace(missing) == 0
    assert multiply(missing, missing) == scalar and multiply(scalar, missing) == missing
    # The polynomial t(t^2-1) implies spectrum in {-1, 0, 1}.
    assert all(trace(multiply(missing, observable)) == 0 for observable in products)
    states = [scale(Fraction(1, 8), add(i8, scale(sign, missing))) for sign in (1, -1)]
    assert all(trace(state) == 1 for state in states)
    expectations = [trace(multiply(state, missing)) for state in states]
    assert expectations == [Fraction(1, 2), Fraction(-1, 2)]

    # For J=M K, real X,Z require M to commute. Rephased iX,iZ
    # require anticommutation because K reverses i. Compute both systems.
    pauli_dimensions = []
    for sign in (1, -1):
        pauli_dimensions.append(4 - exact_rank([
            tuple(entry for gate in (x, z) for entry in flatten(
                add(multiply(unit, gate), scale(-sign, multiply(gate, unit)))
            ))
            for i, j in product(range(2), repeat=2)
            for unit in [matrix_unit(2, i, j)]
        ]))
    assert pauli_dimensions == [1, 1]
    assert all(multiply(s, gate) == scale(-1, multiply(gate, s)) for gate in (x, z))
    assert multiply(s, s) == scale(-1, i2)

    print(json.dumps({
        "real_commutant": "R + H",
        "real_commutant_dimension": dimension,
        "central_support_ranks": [4, 4],
        "whole_trace_weights": ["1/2", "1/2"],
        "mother_gram_rank": exact_rank(gram),
        "mother_antipode_pairing": 0,
        "symmetric_product_rank": ranks[0],
        "skew_product_rank": ranks[1],
        "global_symmetric_rank": ranks[2],
        "missing_observable_expectations": list(map(str, expectations)),
        "pauli_intertwiner_complex_dimensions": pauli_dimensions,
        "pauli_antiunitary_square_signs": [1, -1],
    }, indent=2))


if __name__ == "__main__":
    verify()
