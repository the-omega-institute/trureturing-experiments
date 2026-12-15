"""Exact S4 branching and modular commutator minors for seven finite gate images."""

from collections import Counter
from itertools import permutations, product
import json
from math import comb


PRIME = 73
IMAGINARY = 27
ROOT_TWO = 32
ROOT_THREE = 21


def cycle_type(permutation):
    unseen = set(range(len(permutation)))
    lengths = []
    while unseen:
        first = min(unseen)
        current = first
        length = 0
        while current in unseen:
            unseen.remove(current)
            current = permutation[current]
            length += 1
        assert current == first
        lengths.append(length)
    return tuple(sorted(lengths))


def matrix_product(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, column)) % PRIME
              for column in zip(*right))
        for row in left
    )


def identity(size):
    return tuple(tuple(int(i == j) for j in range(size)) for i in range(size))


def scale(matrix, scalar):
    return tuple(tuple(scalar * value % PRIME for value in row) for row in matrix)


def matrix_power(matrix, exponent):
    result = identity(len(matrix))
    for _ in range(exponent):
        result = matrix_product(result, matrix)
    return result


def tensor(left, right):
    return tuple(
        tuple(a * b % PRIME for a in left_row for b in right_row)
        for left_row in left for right_row in right
    )


def block_diagonal(left, right):
    return (
        tuple(row + (0,) * len(right) for row in left)
        + tuple((0,) * len(left) + row for row in right)
    )


def permutation_matrix(permutation):
    return tuple(
        tuple(int(i == image) for image in permutation)
        for i in range(len(permutation))
    )


def doublet(a, b, c, d):
    return (
        ((a + b * IMAGINARY) % PRIME, (c + d * IMAGINARY) % PRIME),
        ((-c + d * IMAGINARY) % PRIME, (a - b * IMAGINARY) % PRIME),
    )


def symmetric_cube(matrix):
    # Column j substitutes (a x + c y)^(3-j) (b x + d y)^j.
    (a, b), (c, d) = matrix
    return tuple(
        tuple(
            sum(
                comb(3 - j, k) * comb(j, i - k)
                * a ** (3 - j - k) * c ** k * b ** (j - i + k) * d ** (i - k)
                for k in range(max(0, i - j), min(i, 3 - j) + 1)
            ) % PRIME
            for j in range(4)
        )
        for i in range(4)
    )


def projective_class(matrix):
    first = next(value for row in matrix for value in row if value)
    return scale(matrix, pow(first, -1, PRIME))


def closure(generators, unit, multiply, expected_order):
    seen = {unit}
    frontier = [unit]
    while frontier:
        element = frontier.pop()
        for generator in generators:
            new = multiply(element, generator)
            if new not in seen:
                seen.add(new)
                assert len(seen) <= expected_order
                frontier.append(new)
    assert len(seen) == expected_order
    return seen


def paired_product(left, right):
    return tuple(projective_class(matrix_product(a, b)) for a, b in zip(left, right))


def commutator_rank(gates):
    size = len(gates[0])
    pivots = {}
    for gate in gates:
        for i, j in product(range(size), repeat=2):
            row = [0] * (size * size)
            for k in range(size):
                row[size * k + j] += gate[i][k]
                row[size * i + k] -= gate[k][j]
            row = [value % PRIME for value in row]
            for column in range(size * size):
                value = row[column]
                if not value:
                    continue
                if column in pivots:
                    row = [(entry - value * leading) % PRIME
                           for entry, leading in zip(row, pivots[column])]
                else:
                    inverse = pow(value, -1, PRIME)
                    pivots[column] = [entry * inverse % PRIME for entry in row]
                    break
    return len(pivots)


def verify_branching():
    classes = Counter(map(cycle_type, permutations(range(4))))
    class_order = ((1, 1, 1, 1), (1, 1, 2), (2, 2), (1, 3), (4,))
    weights = tuple(classes[key] for key in class_order)
    assert weights == (1, 6, 3, 8, 6)
    characters = {
        "trivial": (1, 1, 1, 1, 1),
        "sign": (1, -1, 1, 1, -1),
        "two": (2, 0, 2, -1, 0),
        "standard": (3, 1, -1, 0, -1),
        "rotation": (3, -1, -1, 0, 1),
    }

    def inner_product(left, right):
        return sum(w * a * b for w, a, b in zip(weights, left, right))

    for first, second in product(characters, repeat=2):
        assert inner_product(characters[first], characters[second]) == 24 * (first == second)
    doublet_squared_trace = tuple(1 + value for value in characters["rotation"])
    cube_squared_trace = tuple(z * (z - 2)**2 for z in doublet_squared_trace)
    assert inner_product(cube_squared_trace, characters["trivial"]) == 24
    tensor_trace = tuple(z * (z - 2) for z in doublet_squared_trace)
    multiplicities = {name: inner_product(tensor_trace, row) // 24
                      for name, row in characters.items()}
    assert multiplicities == {"trivial": 0, "sign": 0, "two": 1, "standard": 1, "rotation": 1}
    assert all(inner_product(tensor_trace, row) == 24 * multiplicities[name]
               for name, row in characters.items())
    assert sum(row[0]**2 for row in characters.values()) + 2**2 + 2**2 + 4**2 == 48
    return {"class_sizes": weights, "spin_cube_squared_traces": cube_squared_trace,
            "graph_tensor_multiplicities": multiplicities}


def verify_models():
    assert IMAGINARY**2 % PRIME == PRIME - 1
    assert ROOT_TWO**2 % PRIME == 2
    assert ROOT_THREE**2 % PRIME == 3
    inv_root_two = pow(ROOT_TWO, -1, PRIME)
    a = (
        doublet(0, 0, inv_root_two, inv_root_two),
        doublet(0, inv_root_two, -inv_root_two, 0),
        doublet(0, 0, inv_root_two, -inv_root_two),
    )
    unit = identity(2)
    assert all(matrix_power(gate, 2) == scale(unit, -1) for gate in a)
    assert all(matrix_power(matrix_product(left, right), 3) == scale(unit, -1)
               for left, right in zip(a, a[1:]))
    assert matrix_product(a[0], a[2]) == scale(matrix_product(a[2], a[0]), -1)
    binary = closure(a, unit, matrix_product, 48)
    assert len({projective_class(matrix) for matrix in binary}) == 24

    x = ((0, 1), (1, 0))
    z = ((1, 0), (0, PRIME - 1))
    unit_four = identity(4)
    pauli_kernel = tuple(tensor(unit, gate) for gate in (x, z))
    scalar_kernel = pauli_kernel + tuple(tensor(gate, unit) for gate in (x, z))
    two_block_kernel = tuple(
        block_diagonal(left, right)
        for gate in (x, z)
        for left, right in ((scale(gate, IMAGINARY), unit), (unit, scale(gate, IMAGINARY)))
    )
    # Generate diagonal sign flips on the first three axes.
    diagonal_kernel = tuple(
        tuple(tuple(PRIME - 1 if i == j == k else int(i == j) for j in range(4))
              for i in range(4))
        for k in range(3)
    )
    half = pow(2, -1, PRIME)
    rotation = scale(((-1, -ROOT_THREE), (ROOT_THREE, -1)), half)
    dihedral = (z, matrix_product(z, rotation), z)
    adjacent = ((1, 0, 2, 3), (0, 2, 1, 3), (0, 1, 3, 2))

    # Each row specifies the B lifts of the three adjacent transpositions,
    # the kernel generators, the projective kernel order, and dim Q and dim D.
    models = {
        "spin_graph": (tuple(map(symmetric_cube, a)), (), 1, 16, 3),
        "faithful_tensor": (tuple(tensor(g, unit) for g in a), pauli_kernel, 4, 4, 2),
        "quotient_tensor": (tuple(tensor(g, unit) for g in dihedral), pauli_kernel, 4, 4, 1),
        "exchanged_matrix_blocks": (tuple(tensor(x, g) for g in a),
                                    (tensor(z, unit),), 2, 8, 2),
        "exchanged_scalar_blocks": ((tensor(x, unit),) * 3, two_block_kernel, 32, 2, 1),
        "four_lines": (tuple(map(permutation_matrix, adjacent)), diagonal_kernel, 8, 4, 1),
        "independent": ((unit_four,) * 3, scalar_kernel, 16, 1, 1),
    }
    report = {}
    for name, (on_b, kernel, kernel_order, q_dimension, d_dimension) in models.items():
        generators = tuple(zip(a, on_b)) + tuple((unit, gate) for gate in kernel)
        generators = tuple(tuple(map(projective_class, pair)) for pair in generators)
        group = closure(generators, (unit, unit_four), paired_product, 24 * kernel_order)
        reduced_kernel = {right for left, right in group if left == unit}
        assert len(reduced_kernel) == kernel_order
        ranks = (
            commutator_rank(tuple(reduced_kernel)),
            commutator_rank(on_b + kernel),
            commutator_rank(tuple(tensor(left, right) for left, right in generators)),
        )
        assert ranks == (16 - q_dimension, 15, 64 - d_dimension)
        report[name] = {"joint_order": len(group), "kernel_order": kernel_order,
                        "commutator_ranks_Q_B_H": ranks}
    return report


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")
    print(json.dumps({"branching": verify_branching(), "prime": PRIME,
                      "models": verify_models()}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
