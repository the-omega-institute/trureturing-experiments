"""Check the adjoint-character obstruction and examples with exact integers."""

from itertools import product
import json
from pathlib import Path
from runpy import run_path


def dot(left, right, weights, times):
    """Return the unnormalized weighted product in Z[sqrt(5)]."""
    terms = [times(a, b) for a, b in zip(left, right)]
    return tuple(sum(weight * term[i] for weight, term in zip(weights, terms))
                 for i in range(2))


def nonnegative(value):
    rational, radical = value
    if rational >= 0 and radical >= 0:
        return True
    if rational <= 0 and radical <= 0:
        return False
    if radical > 0:
        return 5 * radical**2 >= rational**2
    return rational**2 >= 5 * radical**2


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")
    previous = run_path(str(Path(__file__).with_name("ch39-icosahedral-projective-gates.py")))
    classes = previous["verify_a5"]()
    times = previous["times"]
    weights = tuple(map(len, classes))
    order = sum(weights)

    # Doubling every character keeps its two coefficients integral.
    trivial = ((2, 0),) * len(classes)
    rotation = ((6, 0), (-2, 0), (0, 0), (1, 1), (1, -1))
    outer = rotation[:3] + rotation[3:][::-1]
    deleted = []
    for conjugacy_class in classes:
        traces = {sum(j == image for j, image in enumerate(permutation)) - 1
                  for permutation in conjugacy_class}
        assert len(traces) == 1
        deleted.append((2 * traces.pop(), 0))
    degree_five = ((10, 0), (2, 0), (-2, 0), (0, 0), (0, 0))
    rows = (trivial, rotation, outer, tuple(deleted), degree_five)
    degrees = tuple(row[0][0] // 2 for row in rows)
    for i, left in enumerate(rows):
        for j, right in enumerate(rows):
            assert dot(left, right, weights, times) == (4 * order * (i == j), 0)
    assert sum(degree**2 for degree in degrees) == order

    candidates = []
    dimensions = set()
    for other in product(*(range(15 // degree + 1) for degree in degrees[1:])):
        if sum(count * degree for count, degree in zip(other, degrees[1:])) != 15:
            continue
        counts = (1, *other)
        dimensions.add((other[0] + other[1], *other[2:]))
        character = tuple(
            tuple(sum(count * entry[i] for count, entry in zip(counts, column))
                  for i in range(2))
            for column in zip(*rows)
        )
        if all(map(nonnegative, character)):
            candidates.append(counts)
    assert dimensions == {(5, 0, 0), (1, 3, 0), (2, 1, 1), (0, 0, 3)}
    assert candidates == [(1, 1, 1, 1, 1)]

    qubit = tuple((real + 2, radical) for real, radical in rotation)
    qubit_outer = qubit[:3] + qubit[3:][::-1]
    adjoint_deleted = tuple((real**2 // 2, 0) for real, _ in deleted)
    assert dot(trivial, adjoint_deleted, weights, times) == (4 * order, 0)
    assert dot(qubit, adjoint_deleted, weights, times) == (8 * order, 0)
    assert dot(qubit, trivial, weights, times) == (4 * order, 0)

    # The four Pauli representatives I, X, Z, XZ have trace squares 4, 0, 0, 0.
    # Averaging their adjoint character contributes a factor of exactly one.
    pauli = (((1, 0), (0, 1)), ((0, 1), (1, 0)),
             ((1, 0), (0, -1)), ((0, -1), (1, 0)))
    pauli_trace_squares = [(matrix[0][0] + matrix[1][1])**2 for matrix in pauli]
    assert pauli_trace_squares == [4, 0, 0, 0]
    assert sum(pauli_trace_squares) == len(pauli)
    assert dot(trivial, qubit, weights, times) == (4 * order, 0)
    assert dot(trivial, qubit_outer, weights, times) == (4 * order, 0)
    assert dot(qubit, qubit, weights, times) == (8 * order, 0)
    assert dot(qubit, qubit_outer, weights, times) == (4 * order, 0)

    print(json.dumps({
        "A5_class_sizes": weights,
        "nonnegative_degree_16_adjoint_multiplicities": candidates,
        "commutant_dimensions": {
            "faithful_deleted_permutation_graph": 2,
            "independent_deleted_permutation": 1,
            "pauli_kernel_angle_preserving": 2,
            "pauli_kernel_angle_exchanging": 1,
        },
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
