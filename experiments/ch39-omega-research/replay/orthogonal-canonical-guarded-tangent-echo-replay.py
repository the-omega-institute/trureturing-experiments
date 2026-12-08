"""Exact checks of the canonical guarded tangent preparations."""

from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path
from runpy import run_path


q = run_path(str(Path(__file__).with_name(
    "orthogonal-state-independent-echo-replay.py"
)))
multiply, conjugate, dot, action = (q[name] for name in (
    "multiply", "conjugate", "dot", "action"
))
one, *axes = q["BASIS"]


def edge_transport(x, y, v):
    assert dot(x, y) == F(1, 2)
    increment = multiply(conjugate(x), y)
    root_numerator = tuple(a+b for a, b in zip(one, increment))
    left = action(x, x, root_numerator)
    right = conjugate(root_numerator)
    return tuple(component/3 for component in action(left, right, v))


def triangle_columns(x, y):
    return [
        edge_transport(y, one, edge_transport(x, y, edge_transport(one, x, e)))
        for e in axes
    ]


def tangent_columns(rotor):
    return [
        tuple(value/dot(rotor, rotor) for value in action(rotor, rotor, e))
        for e in axes
    ]


half_units = q["ROOTS"]
triangle_words = [
    (x, y) for x, y in product(half_units, repeat=2) if dot(x, y) == F(1, 2)
]
plus, minus = (5, 1, 1, 0), (5, 1, -1, 0)
for rotor in (plus, minus):
    assert any(triangle_columns(x, y) == tangent_columns(rotor)
               for x, y in triangle_words)
assert multiply(plus, minus) == (25, 10, 0, -2)

a = multiply(multiply(plus, plus), plus)
pair = multiply(plus, minus)
b = multiply(pair, pair)
matrices = [
    tuple(zip(*(column[1:] for column in tangent_columns(rotor))))
    for rotor in (a, b)
]


def trace(matrix):
    return sum(row[index] for index, row in enumerate(matrix))


def eigenvalues(matrix):
    c = (trace(matrix)-1)/2
    diagonal = sum(row[index]**2 for index, row in enumerate(matrix))
    return c, (diagonal-1)/2, (2*c+4*c*c-diagonal)/3


cos_a, diag_a, off_a = eigenvalues(matrices[0])
cos_b, diag_b, off_b = eigenvalues(matrices[1])
assert (cos_a, cos_b) == (F(-1633, 19683), F(11441, 531441))
assert all(value < 0 for value in (diag_a, off_a, diag_b, off_b))
diff_a, diff_b = diag_a-off_a, diag_b-off_b
assert diff_a < 0 < diff_b
balance = diff_b / (diff_b-diff_a)
eigenvalue = balance*diag_a + (1-balance)*diag_b
assert eigenvalue == balance*off_a + (1-balance)*off_b < 0
active = 1/(1-eigenvalue)
weights = (1-active, active*balance, active*(1-balance))
assert all(weight > 0 for weight in weights)
assert sum(weights) == 1

signed_permutations = []
for perm in permutations(range(3)):
    orientation = (-1)**sum(perm[i] > perm[j] for i in range(3) for j in range(i+1, 3))
    for signs in product((1, -1), repeat=3):
        if signs[0]*signs[1]*signs[2] == orientation:
            signed_permutations.append((perm, signs))
assert len(signed_permutations) == 24


def matrix_conjugates(matrix):
    for perm, signs in signed_permutations:
        yield tuple(
            tuple(signs[i]*signs[j]*matrix[perm[i]][perm[j]] for j in range(3))
            for i in range(3)
        )


weighted_preparations = [
    (matrix, weights[0]) for matrix in (
        tuple(tuple(F(int(i == j)) for j in range(3)) for i in range(3)),
    )
]
for matrix, weight in zip(matrices, weights[1:]):
    weighted_preparations.extend(
        (rotated, weight/24) for rotated in matrix_conjugates(matrix)
    )


for row in range(3):
    for column in range(row, 3):
        for i, j in product(range(3), repeat=2):
            if row == column:
                entry = sum(weight*matrix[row][i]*matrix[row][j]
                            for matrix, weight in weighted_preparations)
            else:
                entry = sum(
                    weight*(matrix[row][i]*matrix[column][j]+matrix[column][i]*matrix[row][j])
                    for matrix, weight in weighted_preparations
                )
            assert entry == F(int(row == column and i == j), 3)

print("PASS: actual 1/2-guarded triangles give both face-diagonal holonomies.")
print("PASS: 49 rationally weighted preparations scalarize all six symmetric directions.")
print("Preparation probabilities:", ', '.join(str(w) for w in weights))
