"""Check the tetrahedral graph obstruction and three finite gate witnesses."""

import json
from collections import Counter


PRIME = 13
IMAGINARY = 5
ROOT_THREE = 4


def identity(size):
    return tuple(tuple(int(row == col) for col in range(size)) for row in range(size))


def linear_combination(left, right, left_weight=1, right_weight=1):
    return tuple(
        tuple((left_weight * a + right_weight * b) % PRIME for a, b in zip(row, other))
        for row, other in zip(left, right)
    )


def multiply(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, col)) % PRIME for col in zip(*right))
        for row in left
    )


def tensor(left, right):
    return tuple(
        tuple(a * b % PRIME for a in row for b in other)
        for row in left for other in right
    )


def permutation_matrix(permutation):
    return tuple(
        tuple(int(row == image) for image in permutation)
        for row in range(len(permutation))
    )


def diagonal(entries):
    return tuple(
        tuple(entry % PRIME if row == col else 0 for col in range(len(entries)))
        for row, entry in enumerate(entries)
    )


def projectivize(matrix):
    first = next(entry for row in matrix for entry in row if entry)
    inverse = pow(first, -1, PRIME)
    return tuple(tuple(entry * inverse % PRIME for entry in row) for row in matrix)


def projective_product(left, right):
    return projectivize(multiply(left, right))


def pair_product(left, right):
    return tuple(projective_product(a, b) for a, b in zip(left, right))


def closure(generators, identity_element, product, expected_size):
    known = {identity_element}
    frontier = [identity_element]
    while frontier:
        current = frontier.pop()
        for generator in generators:
            candidate = product(current, generator)
            if candidate not in known:
                known.add(candidate)
                frontier.append(candidate)
                assert len(known) <= expected_size
    assert len(known) == expected_size
    return known


def rank(rows, columns):
    pivots = {}
    for source in rows:
        row = list(source)
        for col in range(columns):
            if not row[col]:
                continue
            if col not in pivots:
                inverse = pow(row[col], -1, PRIME)
                pivots[col] = [value * inverse % PRIME for value in row]
                break
            multiple = row[col]
            row = [(a - multiple * b) % PRIME for a, b in zip(row, pivots[col])]
    return len(pivots)


def commutator_rank(gates):
    size = len(gates[0])
    equations = []
    for gate in gates:
        for row in range(size):
            for col in range(size):
                equation = [0] * size ** 2
                for index in range(size):
                    equation[row * size + index] += gate[index][col]
                    equation[index * size + col] -= gate[row][index]
                equations.append([value % PRIME for value in equation])
    return rank(equations, size ** 2)


def check_projection(projection, gates, expected_rank):
    assert multiply(projection, projection) == projection
    assert rank(projection, len(projection)) == expected_rank
    assert all(multiply(projection, gate) == multiply(gate, projection) for gate in gates)


def half_projector(involution, sign):
    half = pow(2, -1, PRIME)
    return linear_combination(identity(len(involution)), involution, half, sign * half)


def graph_obstruction(tetra_elements):
    # In the vertex permutation action, fixed-point counts are 4, 0, 1, 1.
    assert Counter(sum(row[index] for index, row in enumerate(matrix))
                   for _, matrix in tetra_elements) == {4: 1, 0: 3, 1: 8}
    assert 3 ** 2 + 3 * (-1) ** 2 == 12
    candidates = []
    for triplets in range(6):
        for pairs in range(8):
            if 2 * pairs + 3 * triplets == 15:
                candidates.append((pairs, triplets, 1 + 2 * pairs - triplets, 1 - pairs))
    assert sorted(candidates) == [(0, 5, -4, 1), (3, 3, 4, -2), (6, 1, 12, -5)]
    assert all(half_turn < 0 or third_turn < 0 for _, _, half_turn, third_turn in candidates)
    return sorted(candidates)


def verify_witness(graph_gates, kernel_gates, group_order, expected_ranks, projectors):
    qubit_identity, cell_identity = identity(2), identity(4)
    generators = graph_gates + [(qubit_identity, gate) for gate in kernel_gates]
    group = closure(generators, (qubit_identity, cell_identity), pair_product, group_order)
    qubit_image = {qubit for qubit, _ in group}
    kernel_image = {cell for qubit, cell in group if qubit == qubit_identity}
    expected_kernel = closure(
        kernel_gates, cell_identity, projective_product, group_order // 12
    )
    assert len(qubit_image) == 12 and kernel_image == expected_kernel

    cell_gates = [cell for _, cell in generators]
    joint_gates = [tensor(qubit, cell) for qubit, cell in generators]
    ranks = [commutator_rank(gates) for gates in (kernel_gates, cell_gates, joint_gates)]
    assert ranks == expected_ranks
    for projection, support in projectors:
        check_projection(projection, joint_gates, support)
    if len(projectors) == 2:
        first, second = (projection for projection, _ in projectors)
        assert linear_combination(first, second) == identity(8)
        assert multiply(first, second) == diagonal((0,) * 8)
    return {
        "joint_order": len(group),
        "kernel_order": len(kernel_image),
        "ranks_kernel_cell_joint": ranks,
        "central_supports": [support for _, support in projectors],
    }


def main():
    assert IMAGINARY ** 2 % PRIME == PRIME - 1
    assert ROOT_THREE ** 2 % PRIME == 3
    unit = identity(2)
    quaternion_i = diagonal((IMAGINARY, -IMAGINARY))
    quaternion_j = ((0, 1), (PRIME - 1, 0))
    quaternion_k = multiply(quaternion_i, quaternion_j)
    # The scalar denominator in (1+i+j+k)/2 disappears projectively.
    third_turn = linear_combination(
        linear_combination(unit, quaternion_i), linear_combination(quaternion_j, quaternion_k)
    )
    rotations = [projectivize(gate) for gate in (quaternion_i, quaternion_j, third_turn)]
    vertices = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    permutations = [(1, 0, 3, 2), (2, 3, 0, 1), (0, 2, 3, 1)]
    vertex_matrices = [permutation_matrix(permutation) for permutation in permutations]
    ordered_graph = list(zip(rotations, vertex_matrices))
    tetra_elements = closure(ordered_graph, (unit, identity(4)), pair_product, 12)
    assert len({qubit for qubit, _ in tetra_elements}) == 12
    assert len({cell for _, cell in tetra_elements}) == 12

    # The Hermitian operator for vertex (x,y,z) is -i(xi+yj+zk)/sqrt(3).
    direction_weight = -IMAGINARY * pow(ROOT_THREE, -1, PRIME)
    directions = [
        linear_combination(
            linear_combination(quaternion_i, quaternion_j, x, y),
            quaternion_k,
            direction_weight,
            direction_weight * z,
        )
        for x, y, z in vertices
    ]
    for rotation, permutation in zip(rotations, permutations):
        for index, image in enumerate(permutation):
            assert multiply(rotation, directions[index]) == multiply(directions[image], rotation)

    matrix_swap = permutation_matrix((0, 2, 1, 3))
    matrix_projectors = [
        (tensor(half_projector(matrix_swap, sign), unit), support)
        for sign, support in [(-1, 2), (1, 6)]
    ]
    line_projectors = []
    for sign in (1, -1):
        projection = diagonal((0,) * 8)
        for index, direction in enumerate(directions):
            line = diagonal(tuple(int(index == col) for col in range(4)))
            projection = linear_combination(projection, tensor(half_projector(direction, sign), line))
        line_projectors.append((projection, 4))

    paulis = rotations[:2]
    scalar_witness = verify_witness(
        [(gate, identity(4)) for gate in rotations],
        [tensor(gate, unit) for gate in paulis] + [tensor(unit, gate) for gate in paulis],
        192,
        [15, 15, 63],
        [(identity(8), 8)],
    )
    matrix_witness = verify_witness(
        [(gate, tensor(gate, unit)) for gate in rotations],
        [tensor(unit, gate) for gate in paulis],
        48,
        [12, 15, 62],
        matrix_projectors,
    )
    line_witness = verify_witness(
        ordered_graph,
        [diagonal(tuple(-1 if col == index else 1 for col in range(4))) for index in range(3)],
        96,
        [12, 15, 62],
        line_projectors,
    )
    print(json.dumps({
        "graph_candidates_pairs_triplets_half_turn_third_turn": graph_obstruction(tetra_elements),
        "prime": PRIME,
        "scalar_kernel_algebra": scalar_witness,
        "matrix_kernel_algebra": matrix_witness,
        "four_line_kernel_algebra": line_witness,
    }, sort_keys=True))


if __name__ == "__main__":
    main()
