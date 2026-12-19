"""Check the finite S4 and A5 three-plus-one witnesses modulo 41."""

from collections import Counter

PRIME = 41
IMAGINARY = 9
PHI = 7
PAULI = (
    ((0, 1), (1, 0)),
    ((0, -IMAGINARY), (IMAGINARY, 0)),
    ((1, 0), (0, -1)),
)


def matrix(height, width, entry):
    return tuple(tuple(entry(i, j) % PRIME for j in range(width)) for i in range(height))


def identity(size):
    return matrix(size, size, lambda i, j: i == j)


def multiply(a, b):
    return matrix(len(a), len(b[0]), lambda i, j: sum(x * y for x, y in zip(a[i], (row[j] for row in b))))


def transpose(a):
    return tuple(zip(*a))


def subtract(a, b):
    return matrix(len(a), len(a[0]), lambda i, j: a[i][j] - b[i][j])


def tensor(a, b):
    h, w = len(b), len(b[0])
    return matrix(len(a) * h, len(a[0]) * w, lambda i, j: a[i // h][j // w] * b[i % h][j % w])


def trace(a):
    return sum(a[i][i] for i in range(len(a))) % PRIME


def rank(rows):
    pivots = {}
    for row in rows:
        row = list(row)
        for column in range(len(row)):
            value = row[column]
            if value == 0:
                continue
            if column in pivots:
                row = [(x - value * y) % PRIME for x, y in zip(row, pivots[column])]
            else:
                inverse = pow(value, -1, PRIME)
                pivots[column] = [x * inverse % PRIME for x in row]
                break
    return len(pivots)


def commutator_rank(gates):
    size = len(gates[0])
    units = [
        matrix(size, size, lambda i, j: (i, j) == (row, column))
        for row in range(size)
        for column in range(size)
    ]
    columns = (
        sum((subtract(multiply(gate, unit), multiply(unit, gate)) for gate in gates), ())
        for unit in units
    )
    flattened = [sum(column, ()) for column in columns]
    return rank(zip(*flattened))


def lift(quaternion, imaginary):
    a, b, c, d = quaternion
    return matrix(2, 2, lambda i, j: (
        (a - imaginary * d, -c - imaginary * b),
        (c - imaginary * b, a + imaginary * d),
    )[i][j])


def bloch_rotation(quaternion):
    unitary = lift(quaternion, IMAGINARY)
    adjoint = transpose(lift(quaternion, -IMAGINARY))
    norm = sum(x * x for x in quaternion)
    inverse = pow(2 * norm, -1, PRIME)
    transformed = [multiply(multiply(unitary, sigma), adjoint) for sigma in PAULI]
    return matrix(3, 3, lambda i, j: inverse * trace(multiply(PAULI[i], transformed[j])))


def group_generated(generators, order):
    one = identity(len(generators[0]))
    group = {one}
    frontier = [one]
    for element in frontier:
        for generator in generators:
            product = multiply(element, generator)
            if product not in group:
                frontier.append(product)
                group.add(product)
                assert len(group) <= order
    assert len(group) == order
    return group


def vertex_histogram(rotations, vertices):
    vertices = {tuple(x % PRIME for x in vertex) for vertex in vertices}
    for rotation in rotations:
        images = {
            tuple(sum(x * y for x, y in zip(row, vertex)) % PRIME for row in rotation)
            for vertex in vertices
        }
        assert images == vertices
    return Counter(map(trace, rotations))


def verify(name, second_generator, vertices, expected_traces):
    quaternions = ((1, 1, 1, 1), second_generator)
    qubit = [lift(q, IMAGINARY) for q in quaternions]
    rotations = [bloch_rotation(q) for q in quaternions]
    assert all(multiply(r, transpose(r)) == identity(3) for r in rotations)
    order = sum(expected_traces.values())
    group = group_generated(rotations, order)
    assert vertex_histogram(group, vertices) == expected_traces
    four_cell = [matrix(4, 4, lambda i, j: r[i][j] if i < 3 and j < 3 else i == j) for r in rotations]
    joint = [tensor(b, a) for a, b in zip(qubit, four_cell)]

    # Order the carrier as B ⊗ A. The line sits in the last two coordinates.
    line = matrix(8, 2, lambda i, j: i == j + 6)
    triplet = matrix(8, 2, lambda i, j: PAULI[i // 2][i % 2][j] if i < 6 else 0)
    # The Pauli operators are Hermitian, including after conjugation i ↦ -i.
    triplet_adjoint = matrix(2, 8, lambda i, j: PAULI[j // 2][i][j % 2] if j < 6 else 0)
    triplet_dual = matrix(2, 8, lambda i, j: triplet_adjoint[i][j] * pow(3, -1, PRIME))
    embeddings = (line, triplet)
    duals = (transpose(line), triplet_dual)
    for i in range(2):
        for j in range(2):
            assert multiply(duals[i], embeddings[j]) == (identity(2) if i == j else matrix(2, 2, lambda i, j: 0))

    units = {(i, j): multiply(embeddings[i], duals[j]) for i in range(2) for j in range(2)}
    for (i, j), left in units.items():
        for (k, l), right in units.items():
            assert multiply(left, right) == (units[i, l] if j == k else matrix(8, 8, lambda i, j: 0))
        for gate in joint:
            assert multiply(left, gate) == multiply(gate, left)
    scalar = subtract(subtract(identity(8), units[0, 0]), units[1, 1])
    assert multiply(scalar, scalar) == scalar
    support_ranks = (rank(scalar), rank(subtract(identity(8), scalar)))
    assert support_ranks == (4, 4)

    relative_sign = matrix(4, 4, lambda i, j: (-1 if i < 3 else 1) if i == j else 0)
    signed_joint = joint + [tensor(relative_sign, identity(2))]
    ranks = tuple(map(commutator_rank, (four_cell, joint, signed_joint)))
    assert ranks == (14, 59, 61)
    print(f"{name}: order={order}, commutator ranks (B, A⊗B, with kernel sign)={ranks}, central ranks={support_ranks}")


def main():
    assert (IMAGINARY * IMAGINARY + 1) % PRIME == 0
    assert (PHI * PHI - PHI - 1) % PRIME == 0
    octahedron = [tuple(sign * (j == i) for j in range(3)) for i in range(3) for sign in (-1, 1)]
    icosahedron = [
        vertex[shift:] + vertex[:shift]
        for s in (-1, 1)
        for t in (-1, 1)
        for vertex in [(0, s, t * PHI)]
        for shift in range(3)
    ]
    verify("S4", (1, 0, 0, 1), octahedron, {3: 1, 40: 9, 0: 8, 1: 6})
    verify("A5", (PHI, 0, PHI - 1, 1), icosahedron, {3: 1, 40: 15, 0: 20, PHI: 12, (1 - PHI) % PRIME: 12})


if __name__ == "__main__":
    main()
