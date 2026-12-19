"""Exact normal-direction estimate for the five-rectangle PPT witness."""

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

fixture = run_path(str(Path(__file__).with_name("flat-product-ppt-purity.py")))
rectangles = fixture["five_cyclic_rectangles"]()

dimension = 5
cells = tuple(product(range(dimension), repeat=2))
pairs = tuple(combinations(range(dimension), 2))
parameters = tuple(product(pairs, repeat=2))
raw, _ = fixture["gram_from_rectangles"](dimension, dict.fromkeys(rectangles, 1))
centered = {(left, right): entry - int(left == right)
            for (left, right), entry in raw.items()}


def centered_entry(parameter, left, right):
    (i, k), (j, l) = parameter
    (r, c), (s, d) = left, right
    row = int((r, s) == (i, k)) - int((r, s) == (k, i))
    column = int((c, d) == (j, l)) - int((c, d) == (l, j))
    return row * column


def coefficient(left, right):
    return [
        sum(a * b * centered_entry(parameter, p, q)
            for (p, a), (q, b) in product(left, right))
        for parameter in parameters
    ]


def rank(matrix):
    rows = {}
    for values in matrix:
        row = {i: Fraction(value) for i, value in enumerate(values) if value}
        while row:
            i = min(row)
            if i not in rows:
                pivot = row[i]
                rows[i] = {k: value / pivot for k, value in row.items()}
                break
            pivot = row[i]
            for k, value in rows[i].items():
                new = row.get(k, 0) - pivot * value
                if new:
                    row[k] = new
                else:
                    row.pop(k, None)
    return len(rows)


def modes(eigenvalue):
    vectors = []
    for (i, k), (j, l) in rectangles:
        vectors.extend((
            (((i, j), 1), ((k, l), eigenvalue)),
            (((i, l), 1), ((k, j), -eigenvalue)),
        ))
    assert len(vectors) == 10
    for vector in vectors:
        coordinates = dict(vector)
        assert all(
            sum(centered[row, column] * value for column, value in vector)
            == eigenvalue * coordinates.get(row, 0) for row in cells
        )
    for left, right in product(vectors, repeat=2):
        right_coordinates = dict(right)
        assert sum(value * right_coordinates.get(cell, 0) for cell, value in left) == (
            2 if left == right else 0
        )
    return vectors


positive = modes(+1)
negative = modes(-1)
tangency = [coefficient(left, right)
            for eigenspace in (positive, negative)
            for left, right in product(eigenspace, repeat=2)]
assert len(parameters) == 100 and rank(tangency) == 80
print("The 200 signed compression entries impose 80 independent linear conditions.")

# Each tangent matrix is [H, X0] for a local infinitesimal rotation H.
def rotation_entry(factor, pair, r, s):
    if r[1 - factor] != s[1 - factor]:
        return 0
    edge = (r[factor], s[factor])
    return int(edge == pair) - int(edge == pair[::-1])


def orbit_tangent(factor, pair):
    def rotated(left, right):
        return sum(
            rotation_entry(factor, pair, left, mid) * centered[mid, right]
            - centered[left, mid] * rotation_entry(factor, pair, mid, right)
            for mid in cells
        )

    coordinates = []
    for (i, k), (j, l) in parameters:
        coordinates.append(rotated((i, j), (k, l)))
    assert all(
        rotated(left, right)
        == sum(value * centered_entry(parameter, left, right)
               for value, parameter in zip(coordinates, parameters) if value)
        for left, right in product(cells, repeat=2)
    )
    return coordinates


rotations = [orbit_tangent(factor, pair) for factor in range(2) for pair in pairs]
assert rank(rotations) == 20
assert all(sum(x * y for x, y in zip(row, tangent)) == 0
           for row, tangent in product(tangency, rotations))
print("The twenty infinitesimal local rotations span the full tangent kernel.")

gram = [[Fraction(0) for _ in parameters] for _ in parameters]
for row in tangency + rotations:
    support = [(i, x) for i, x in enumerate(row) if x]
    for (i, x), (j, y) in product(support, repeat=2):
        gram[i][j] += x * y

# Certify the Gram is at least twice the identity by exact symmetric elimination.
for i, row in enumerate(gram):
    row[i] -= 2
zero_pivots = 0
for i, row in enumerate(gram):
    assert row[i] >= 0
    support = [j for j in range(i + 1, len(row)) if row[j]]
    if row[i] == 0:
        assert not support
        zero_pivots += 1
        continue
    for j in support:
        for k in support:
            gram[j][k] -= row[j] * row[k] / row[i]
assert zero_pivots == 10
print("Exact certificate: the tangent readout has squared singular value at least 2 on the normal space.")
