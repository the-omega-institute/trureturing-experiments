"""Replay the distinct signed PPT orbits and their stronger local purity bound."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import prod
from pathlib import Path
from runpy import run_path


INDICES = range(5)
RIGHT_ORDER = (0, 2, 4, 1, 3)


def matrix(function):
    return tuple(tuple(function(i, j) for j in INDICES) for i in INDICES)


def multiply(first, second):
    return matrix(lambda i, j: sum(first[i][k] * second[k][j] for k in INDICES))


def transpose(value):
    return tuple(zip(*value))


def skew_edge(a, b):
    return matrix(lambda i, j: int((i, j) == (a, b)) - int((i, j) == (b, a)))


def trace_word(edges, word):
    word_matrices = [edges[i] for i in word]
    first, *middle, last = word_matrices
    for edge in middle:
        first = multiply(first, edge)
    return sum(first[i][j] * last[j][i] for i, j in product(INDICES, repeat=2))


def trace_contraction(left, right):
    coefficients = Counter()
    for word in product(INDICES, repeat=5):
        left_trace = trace_word(left, word)
        if left_trace:
            right_trace = trace_word(right, tuple(word[i] for i in RIGHT_ORDER))
            coefficients[tuple(sorted(word))] += left_trace * right_trace
    return coefficients


def rotated_edges(edges, i, j, cosine, sine, denominator):
    # The rotation is this integer matrix divided by its denominator.
    rotation = [list(row) for row in matrix(lambda a, b: denominator * int(a == b))]
    rotation[i][i] = rotation[j][j] = cosine
    rotation[i][j], rotation[j][i] = sine, -sine
    adjoint = transpose(rotation)
    assert multiply(adjoint, rotation) == matrix(lambda a, b: denominator**2 * int(a == b))
    assert cosine**2 + sine**2 == denominator**2 and sine != 0 and cosine != 0
    return [multiply(multiply(rotation, edge), adjoint) for edge in edges]


def check_polynomial(left_pairs, right_pairs):
    left, right = ([skew_edge(*pair) for pair in edges] for edges in (left_pairs, right_pairs))
    full_cycle = tuple(INDICES)
    assert trace_contraction(left, right) == Counter({full_cycle: 10})
    signs_reversed = [matrix(lambda i, j: -edge[i][j]) for edge in left]
    assert trace_contraction(signs_reversed, right) == Counter({full_cycle: -10})
    rotated_left = rotated_edges(left, 0, 1, 3, 4, 5)
    rotated_right = rotated_edges(right, 2, 4, 5, 12, 13)
    # Each conjugated edge carries two powers of its rotation's denominator.
    scale = (5 * 13)**10
    assert trace_contraction(rotated_left, rotated_right) == Counter({full_cycle: 10 * scale})
    print("Degree-five contraction: +10 and -10, with exact independent rotation check")


def signed_support(left, right):
    return {
        (tuple(sorted((a, b))), tuple(sorted((c, d)))): (1 if (a < b) == (c < d) else -1)
        for (a, b), (c, d) in zip(left, right)
    }


def check_stabilizer(left_pairs, right_pairs):
    anchor = signed_support(left_pairs, right_pairs)
    permutations_preserving_support = set()
    for permutation in permutations(INDICES):
        new_left, new_right = (
            [(permutation[a], permutation[b]) for a, b in edges]
            for edges in (left_pairs, right_pairs)
        )
        candidate = signed_support(new_left, new_right)
        if candidate.keys() == anchor.keys():
            assert candidate == anchor
            inversions = sum(
                permutation[i] > permutation[j]
                for i in INDICES for j in range(i + 1, 5)
            )
            assert inversions % 2 == 0
            permutations_preserving_support.add(permutation)
    assert permutations_preserving_support == {
        tuple((origin + direction * i) % 5 for i in INDICES)
        for origin, direction in product(INDICES, (1, -1))
    }

    all_signs = list(product((1, -1), repeat=5))
    even_signs = [signs for signs in all_signs if prod(signs) == 1]
    assert {tuple(u[i] * u[k] for i, k in left_pairs) for u in even_signs} == set(even_signs)
    solutions = [
        (u, v) for u, v in product(all_signs, repeat=2)
        if all(u[i] * u[k] * v[j] * v[l] == 1 for (i, k), (j, l) in zip(left_pairs, right_pairs))
    ]
    assert len(solutions) == 64
    even_projections = Counter(v for u, v in solutions if prod(u) == prod(v) == 1)
    assert even_projections == Counter(even_signs)
    print("Stabilizer: 10 dihedral permutations, 16 determinant-one sign pairs, 64 sign pairs")


RAY = {
    ((0, 1), (2, 4)): -1,
    ((2, 3), (1, 4)): 1,
    ((0, 2), (1, 2)): -2,
    ((1, 3), (1, 2)): 2,
}


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def check_psd(matrix):
    """Check positive semidefiniteness by exact Schur complements."""
    for i, row in enumerate(matrix):
        pivot = row[i]
        assert pivot >= 0
        support = [j for j in range(i + 1, len(row)) if row[j]]
        if not pivot:
            assert not support
            continue
        for j, k in product(support, repeat=2):
            matrix[j][k] -= Fraction(row[j]) * row[k] / pivot


def check_signed_fixture(pinned, sign):
    fixture = pinned["fixture"]
    weights = dict.fromkeys(pinned["rectangles"], sign)
    raw = fixture["check_attaining_gram"](5, weights, [1] * 5 + [2] * 10, Fraction(9, 125))
    cells = pinned["cells"]
    centered = {(p, q): value - int(p == q) for (p, q), value in raw.items()}
    assert centered == {key: sign * value for key, value in pinned["centered"].items()}
    assert all(
        sum(centered[p, k] * centered[k, q] for k in cells) == int(p == q and p[0] != p[1])
        for p, q in product(cells, repeat=2)
    )

    modes = {1: pinned["positive"], -1: pinned["negative"]}
    rows = []
    for eigenvalue in (1, -1):
        basis = modes[sign * eigenvalue]
        for vector in basis:
            coordinates = dict(vector)
            assert all(
                sum(centered[p, q] * value for q, value in vector) == eigenvalue * coordinates.get(p, 0)
                for p in cells
            )
        rows.extend(pinned["coefficient"](left, right) for left, right in product(basis, repeat=2))
    rotations = [[sign * x for x in row] for row in pinned["rotations"]]
    assert len(rows) == 200 and len(rotations) == 20
    assert pinned["rank"](rows) == 80 and pinned["rank"](rotations) == 20
    assert all(dot(row, rotation) == 0 for row, rotation in product(rows, rotations))
    return centered, rows, rotations


def check_gram_bound(parameters, centered, rows, rotations):
    coefficients = [centered[(i, j), (k, l)] for (i, k), (j, l) in parameters]
    active = [i for i, coefficient in enumerate(coefficients) if coefficient]
    assert len(active) == 5 and all(abs(coefficients[i]) == 1 for i in active)

    for sector, edge in product(range(2), range(10)):
        row = rows[100 * sector + 11 * edge]
        assert [row[i] * coefficients[i] for i in active].count((-1) ** sector * 2) == 1
        assert sum(abs(x) for x in row) == 2
    for sector, rectangle in product(range(2), range(5)):
        edge = 2 * rectangle
        diagonal = 100 * sector + 11 * edge
        assert rows[diagonal] == rows[diagonal + 11]
        assert not any(rows[diagonal + 1])
        assert not any(rows[diagonal + 10])

    gram = [[0 for _ in parameters] for _ in parameters]
    for weight, group in ((1, rows), (2, rotations)):
        for row in group:
            support = [(i, x) for i, x in enumerate(row) if x]
            for (i, x), (j, y) in product(support, repeat=2):
                gram[i][j] += weight * x * y
    for i in range(len(parameters)):
        gram[i][i] -= 16 if i in active else Fraction(7, 3)
    check_psd(gram)
    return coefficients


def check_upper_witness(pinned, sign, centered, rows, rotations, coefficients):
    parameters = pinned["parameters"]
    direction = [sign * RAY.get(parameter, 0) for parameter in parameters]
    assert all(not dot(direction, rotation) for rotation in rotations)
    assert 4 * dot(direction, direction) == 40
    assert 4 * dot(direction, coefficients) == -8

    for sector in range(2):
        compression = [Fraction(dot(row, direction), 2) for row in rows[100 * sector : 100 * (sector + 1)]]
        expected = [0] * 100
        for i in (0, 1, 4, 5):
            expected[11 * i] = (-1) ** (sector + 1)
        for i, j in ((0, 5), (1, 4), (5, 0), (4, 1)):
            expected[10 * i + j] = sign
        assert compression == expected

    cells = pinned["cells"]
    for t in (Fraction(1, 16), Fraction(1, 64)):
        for sign_psd in (1, -1):
            raw = [
                [
                    int(p == q) + sign_psd * (
                        (1 - 80 * t * t) * centered[p, q]
                        + t * sum(sign * value * pinned["centered_entry"](parameter, p, q)
                                  for parameter, value in RAY.items())
                    )
                    for q in cells
                ]
                for p in cells
            ]
            check_psd(raw)


def main():
    fixture = run_path(str(Path(__file__).with_name("flat-product-ppt-orbit.py")))
    left_pairs, right_pairs = zip(*fixture["rectangles"], strict=True)
    check_polynomial(left_pairs, right_pairs)
    check_stabilizer(left_pairs, right_pairs)
    for sign in (1, -1):
        centered, rows, rotations = check_signed_fixture(fixture, sign)
        coefficients = check_gram_bound(fixture["parameters"], centered, rows, rotations)
        check_upper_witness(fixture, sign, centered, rows, rotations, coefficients)
        print(f"Sign {sign:+d}: normal bound and feasible direction verified by exact arithmetic.")
    lower_squared = Fraction(64) / (Fraction(4) - Fraction(41, 60)) * Fraction(7, 48)
    assert 1 < lower_squared == Fraction(560, 199) < Fraction(64, 10)


if __name__ == "__main__":
    main()
