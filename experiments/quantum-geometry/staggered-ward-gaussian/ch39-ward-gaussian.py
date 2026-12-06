"""Replay Gaussian Ward risk and double-cover resistance with rational arithmetic."""

from fractions import Fraction as F
from heapq import heappop, heappush


def zeros(size):
    return [[F(0) for _ in range(size)] for _ in range(size)]


def solve(matrix, rhs):
    """Small exact Gaussian elimination with partial row pivoting."""
    augmented = [row[:] + [value] for row, value in zip(matrix, rhs)]
    size = len(augmented)
    for col in range(size):
        pivot = next(row for row in range(col, size) if augmented[row][col])
        augmented[col], augmented[pivot] = augmented[pivot], augmented[col]
        scale = augmented[col][col]
        augmented[col] = [entry / scale for entry in augmented[col]]
        for row in range(size):
            if row != col:
                scale = augmented[row][col]
                augmented[row] = [
                    entry - scale * pivot_entry
                    for entry, pivot_entry in zip(augmented[row], augmented[col])
                ]
    return [row[-1] for row in augmented]


def vertex_vector(size, root):
    return [F(vertex == root) for vertex in range(size)]


def precision_matrix(size, edges):
    precision = zeros(size)
    for left, right, standard_deviation in edges:
        entry = 1 / (4 * standard_deviation ** 2)
        for row in (left, right):
            for col in (left, right):
                precision[row][col] += entry
    return precision


def cover_edges(edges):
    for left, right, standard_deviation in edges:
        for side in (0, 1):
            yield 2 * left + side, 2 * right + 1 - side, standard_deviation


def cover_resistance(size, edges, root):
    laplacian = zeros(2 * size)
    for left, right, standard_deviation in cover_edges(edges):
        conductance = 1 / standard_deviation ** 2
        laplacian[left][left] += conductance
        laplacian[right][right] += conductance
        laplacian[left][right] -= conductance
        laplacian[right][left] -= conductance
    source, ground = 2 * root, 2 * root + 1
    active = [vertex for vertex in range(2 * size) if vertex != ground]
    grounded = [[laplacian[row][col] for col in active] for row in active]
    potentials = solve(grounded, [F(vertex == source) for vertex in active])
    potentials.insert(ground, F(0))
    resistance = potentials[source]
    assert resistance > 0
    # Check the extracted unit-current solution independently against all lifted edges.
    assert sum(
        ((potentials[left] - potentials[right]) / standard_deviation) ** 2
        for left, right, standard_deviation in cover_edges(edges)
    ) == resistance
    # Subtract the midpoint potential to recover an antisymmetric voltage.
    assert all(
        potentials[2 * vertex] + potentials[2 * vertex + 1] == resistance
        for vertex in range(size)
    )
    return resistance


def deterministic_distance(size, edges, root):
    adjacency = [[] for _ in range(2 * size)]
    for left, right, bound in cover_edges(edges):
        adjacency[left].append((right, bound))
        adjacency[right].append((left, bound))
    queue = [(F(0), 2 * root)]
    visited = set()
    while queue:
        distance, vertex = heappop(queue)
        if vertex in visited:
            continue
        if vertex == 2 * root + 1:
            return distance
        visited.add(vertex)
        for neighbor, weight in adjacency[vertex]:
            if neighbor not in visited:
                heappush(queue, (distance + weight, neighbor))
    return None


def check_nonbipartite(size, edges, root, expected):
    precision = precision_matrix(size, edges)
    unit = vertex_vector(size, root)
    column = solve(precision, unit)
    risk = column[root]
    assert risk == expected

    estimator_row = [
        (column[left] + column[right]) / (2 * standard_deviation ** 2)
        for left, right, standard_deviation in edges
    ]
    for vertex in range(size):
        assert sum(
            coefficient / 2 for coefficient, (left, right, _) in zip(estimator_row, edges)
            if vertex in (left, right)
        ) == unit[vertex]
    assert sum(
        (coefficient * standard_deviation) ** 2
        for coefficient, (_, _, standard_deviation) in zip(estimator_row, edges)
    ) == risk

    resistance = cover_resistance(size, edges, root)
    assert risk == 2 * resistance
    assert sum(
        2 * ((column[left] + column[right]) / (2 * risk * standard_deviation)) ** 2
        for left, right, standard_deviation in edges
    ) == 1 / resistance
    return risk, resistance, estimator_row


def check_diffuse_prior(edges):
    precision = precision_matrix(3, edges)
    unit = vertex_vector(3, 0)
    risk = solve(precision, unit)[0]
    previous = F(0)
    for prior_variance in (1, 10, 1000, 10 ** 6):
        posterior_precision = [row[:] for row in precision]
        for index in range(3):
            posterior_precision[index][index] += F(1, prior_variance)
        bayes_risk = solve(posterior_precision, unit)[0]
        assert previous < bayes_risk < risk
        previous = bayes_risk
    assert risk - bayes_risk < F(1, 100000)


def check_bipartite():
    edges = ((0, 1, F(3, 5)), (1, 2, F(5, 7)))
    precision = precision_matrix(3, edges)
    alternating = (F(1), F(-1), F(1))
    assert all(sum(entry * value for entry, value in zip(row, alternating)) == 0
               for row in precision)
    assert all(alternating[left] + alternating[right] == 0 for left, right, _ in edges)
    assert deterministic_distance(3, edges, 0) is None


def main():
    triangle = ((0, 1, F(1)), (1, 2, F(1, 2)), (2, 0, F(1, 3)))
    risk, resistance, row = check_nonbipartite(3, triangle, 0, F(49, 36))
    assert row == [1, -1, 1]
    print(f"Weighted triangle: risk {risk}, cover resistance {resistance}")
    check_diffuse_prior(triangle)

    doubled = triangle + ((0, 3, F(1)), (3, 4, F(1, 2)), (4, 0, F(1, 3)))
    risk, resistance, row = check_nonbipartite(5, doubled, 0, F(49, 72))
    assert row == [F(1, 2), F(-1, 2), F(1, 2)] * 2
    assert deterministic_distance(3, triangle, 0) == F(11, 6)
    assert deterministic_distance(5, doubled, 0) == F(11, 6)
    print(f"Two triangles: risk {risk}, cover resistance {resistance}, deterministic error 11/6")

    stem = triangle + ((3, 0, F(1, 5)),)
    risk, resistance, row = check_nonbipartite(4, stem, 3, F(1369, 900))
    assert row == [-1, 1, -1, 2]
    assert deterministic_distance(4, stem, 3) == F(67, 30)
    print(f"Triangle with stem: risk {risk}, cover resistance {resistance}")
    check_bipartite()
    print("Gaussian Ward replay passed")


if __name__ == "__main__":
    main()
