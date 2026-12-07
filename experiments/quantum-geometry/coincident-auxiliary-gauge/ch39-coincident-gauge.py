"""Compute the coincident auxiliary-root defect in Minkowski vacuum GR."""

from fractions import Fraction
from itertools import combinations_with_replacement


G = (-1, 1, 1, 1)
SLOTS = tuple(combinations_with_replacement(range(4), 2))


def symmetric_tensor(values):
    entries = dict(zip(SLOTS, values))
    return tuple(tuple(entries[min(i, j), max(i, j)] for j in range(4)) for i in range(4))


def component_basis(size, column):
    return tuple(Fraction(i == column) for i in range(size))


def transpose(matrix):
    return tuple(zip(*matrix))


def trace(metric, tensor):
    return sum(metric[i] * tensor[i][i] for i in range(4))


def gauge_condition(metric, xi, h):
    trace_h = trace(metric, h)
    return tuple(
        G[j] * (sum(metric[i] * xi[i] * h[i][j] for i in range(4))
                - xi[j] * trace_h / 2)
        for j in range(4)
    )


def gauge_addition(metric, xi, gauge_vector):
    contracted = sum(a * b for a, b in zip(xi, gauge_vector))
    raised = tuple(a * b for a, b in zip(metric, xi))
    return tuple(tuple(
        (gauge_vector[i] * raised[j] + gauge_vector[j] * raised[i]
         - (metric[i] * contracted if i == j else 0)) / 2
        for j in range(4)) for i in range(4))


def einstein_symbol(xi, h):
    divergence = tuple(sum(G[i] * xi[i] * h[i][j] for i in range(4)) for j in range(4))
    q = sum(sign * a**2 for sign, a in zip(G, xi))
    trace_h = trace(G, h)
    ricci = tuple(tuple(
        (xi[i] * divergence[j] + xi[j] * divergence[i]
         - q * h[i][j] - xi[i] * xi[j] * trace_h) / 2
        for j in range(4)) for i in range(4))
    scalar = trace(G, ricci)
    return tuple(tuple(
        -G[i] * G[j] * (ricci[i][j] - (G[i] * scalar / 2 if i == j else 0))
        for j in range(4)) for i in range(4))


def residual_columns(metric, xi):
    q = sum(sign * a**2 for sign, a in zip(G, xi))
    zero4 = (0,) * 4
    for index in range(4):
        vector = component_basis(4, index)
        addition = gauge_addition(metric, xi, vector)
        reverse = tuple(tuple(2 * G[i] * G[j] * addition[i][j] / q for j in range(4))
                        for i in range(4))
        reverse_trace = trace(G, reverse)
        h = tuple(tuple(reverse[i][j] - (G[i] * reverse_trace / 2 if i == j else 0)
                        for j in range(4)) for i in range(4))
        assert gauge_condition(G, xi, h) == zero4
        assert einstein_symbol(xi, h) == addition
        yield tuple(a + b for a, b in zip(vector, gauge_condition(metric, xi, h)))


def symbol(metric, omega, momentum):
    xi = (Fraction(omega), Fraction(momentum), 0, 0)
    columns = []
    for index in range(len(SLOTS)):
        h = symmetric_tensor(component_basis(len(SLOTS), index))
        ungauged = einstein_symbol(xi, h)
        gauge = gauge_addition(metric, xi, gauge_condition(metric, xi, h))
        columns.append(tuple(ungauged[i][j] + gauge[i][j] for i, j in SLOTS))
    return transpose(columns)


def eliminate(matrix, rhs_columns=()):
    """Reduce coefficient rows, allowing exact additional right-hand sides."""
    width = len(matrix[0])
    rows = [list(source) + list(rhs) for source, rhs in
            zip(matrix, rhs_columns or ((),) * len(matrix))]
    pivot_row = 0
    for j in range(width):
        pivot = next((i for i in range(pivot_row, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
        scale = rows[pivot_row][j]
        rows[pivot_row] = [value / scale for value in rows[pivot_row]]
        for i in range(len(rows)):
            if i != pivot_row and rows[i][j]:
                multiplier = rows[i][j]
                rows[i] = [a - multiplier * b for a, b in zip(rows[i], rows[pivot_row])]
        pivot_row += 1
        if pivot_row == len(rows):
            break
    return pivot_row, tuple(tuple(row[width:]) for row in rows)


def multiply(left, right):
    return tuple(tuple(sum(a * b for a, b in zip(row, column)) for column in transpose(right))
                 for row in left)


def companion(metric):
    spatial = symbol(metric, 0, 1)
    temporal = symbol(metric, 1, 0)
    both = symbol(metric, 1, 1)
    mixed = tuple(tuple(a - b - c for a, b, c in zip(row, space, time))
                  for row, space, time in zip(both, spatial, temporal))
    size = len(SLOTS)
    rank, bottom = eliminate(temporal, tuple(tuple(-a for a in (*space, *mix))
                                            for space, mix in zip(spatial, mixed)))
    assert rank == size
    top = tuple((Fraction(0),) * size + component_basis(size, i) for i in range(size))
    return top + bottom


def check_speed(speed):
    metric = (-speed**-2, 1, 1, 1)
    time_evolution = companion(metric)
    kappa = 1 - speed**-2
    for root in (-speed, speed):
        shared = (root, Fraction(1), 0, 0)
        residual = transpose(tuple(residual_columns(metric, shared)))
        assert residual == (
            (kappa / 4, -kappa / (4 * root), 0, 0),
            (kappa / (4 * root), kappa * (4 - speed**-2) / 4, 0, 0),
            (0, 0, kappa, 0),
            (0, 0, 0, kappa),
        )
        assert eliminate(residual)[0] == 4
        pencil_at_root = symbol(metric, root, 1)
        assert eliminate(pencil_at_root)[0] == 6
        shifted = tuple(tuple(a - root * (i == j) for j, a in enumerate(row))
                        for i, row in enumerate(time_evolution))
        squared = multiply(shifted, shifted)
        assert eliminate(shifted)[0] == 16
        assert eliminate(squared)[0] == 12
        assert eliminate(multiply(squared, shifted))[0] == 12


if __name__ == "__main__":
    for test_speed in (Fraction(2), Fraction(3, 2), Fraction(3, 4), Fraction(7, 8)):
        check_speed(test_speed)
    print("Exact rank-four residual and four size-two blocks at each shared root verified.")
