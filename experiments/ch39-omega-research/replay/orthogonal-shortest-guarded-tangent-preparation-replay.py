"""Replay the exact finite-graph bound and a five-arc preparation menu."""

from fractions import Fraction as F
from itertools import permutations, product
from math import gcd
from pathlib import Path
from runpy import run_path


quaternion = run_path(str(Path(__file__).with_name(
    "orthogonal-state-independent-echo-replay.py"
)))
multiply, conjugate, dot, action = (
    quaternion[name] for name in ("multiply", "conjugate", "dot", "action")
)
one, *axes = quaternion["BASIS"]
initial_vertex = (2, 0, 0, 0)
initial_rotor = (1, 0, 0, 0)
signs = tuple(product((1, -1), repeat=3))
increments = tuple((1, *triple) for triple in signs)
roots = tuple((3, *triple) for triple in signs)


def primitive(rotor):
    scale = gcd(*rotor)
    if next(value for value in rotor if value) < 0:
        scale = -scale
    return tuple(value // scale for value in rotor)


def advance(vertex, rotor, letter):
    doubled = multiply(vertex, increments[letter])
    assert all(value % 2 == 0 for value in doubled)
    return (
        tuple(value // 2 for value in doubled),
        primitive(multiply(rotor, roots[letter])),
    )


def returned_rotors(depth, regular):
    first = (initial_vertex, initial_rotor)
    frontier = {first}
    seen = {first}
    result = {initial_rotor: 0}
    for length in range(1, depth + 1):
        following = set()
        for vertex, rotor in frontier:
            for letter in range(len(increments)):
                state = advance(vertex, rotor, letter)
                if regular and abs(state[0][1]) == 2:
                    continue
                if state not in seen:
                    seen.add(state)
                    following.add(state)
                    if state[0] == initial_vertex:
                        result.setdefault(state[1], length)
        frontier = following
    return result


def rotation(rotor):
    inverse = conjugate(rotor)
    norm_squared = dot(rotor, rotor)
    columns = [
        tuple(value / norm_squared for value in action(inverse, inverse, axis)[1:])
        for axis in axes
    ]
    return tuple(zip(*columns))


def two_moments(matrix):
    c = (sum(matrix[i][i] for i in range(3)) - 1) / 2
    d = sum(matrix[i][i] ** 2 for i in range(3))
    return (d - 1) / 2, (2*c + 4*c*c - d) / 3


def four_moments(matrix):
    (xx, xy, xz), (yx, yy, yz), (zx, zy, zz) = matrix
    return (
        (3*xx*xx - 1) / 2,
        (yy*yy + zz*zz - yz*yz - zy*zy) / 2,
        yy*zz + yz*zy,
        (xx*yy + xy*yx + xx*zz + xz*zx) / 2,
    )


def transport(x, y, vector):
    assert dot(x, y) == F(1, 2)
    step = multiply(conjugate(x), y)
    root = tuple(a + b for a, b in zip(one, step))
    left = action(x, x, root)
    return tuple(value / 3 for value in action(left, conjugate(root), vector))


full_returns = returned_rotors(depth=4, regular=False)
full_moments = {two_moments(rotation(rotor)) for rotor in full_returns}
assert len(full_moments) == 5
separator = F(113, 144)
margin = F(8789, 314928)
assert min(y - separator*x for x, y in full_moments) == margin
assert margin > 0

menu = (
    ((), F(23377, 252096)),
    ((0, 1, 3, 2), F(2025, 6464)),
    ((0, 0, 1, 3, 3), F(37, 606)),
    ((0, 0, 3, 2, 6), F(5319, 42016)),
    ((0, 0, 3, 7, 3), F(17073, 42016)),
)
assert all(weight > 0 for _, weight in menu)
assert sum(weight for _, weight in menu) == 1

relabelings = []
for perm in permutations(range(3)):
    if perm[0] != 0:
        continue
    orientation = (-1)**sum(perm[i] > perm[j] for i in range(3) for j in range(i+1, 3))
    for mask in signs:
        if mask[0]*mask[1]*mask[2] == orientation:
            relabelings.append((perm, mask))
assert len(relabelings) == 8


def relabel(matrix, perm, mask):
    return tuple(
        tuple(mask[i]*mask[j]*matrix[perm[i]][perm[j]] for j in range(3))
        for i in range(3)
    )


weighted_rotations = []
for word, weight in menu:
    vertex, rotor = initial_vertex, initial_rotor
    columns = list(axes)
    for letter in word:
        following, rotor = advance(vertex, rotor, letter)
        assert abs(following[1]) != 2
        x = tuple(F(value, 2) for value in vertex)
        y = tuple(F(value, 2) for value in following)
        columns = [transport(x, y, vector) for vector in columns]
        vertex = following
    assert vertex == initial_vertex
    actual = tuple(zip(*(column[1:] for column in columns)))
    assert actual == rotation(rotor)
    weighted_rotations.extend(
        (relabel(actual, perm, mask), weight/8) for perm, mask in relabelings
    )

for row in range(3):
    for col in range(row, 3):
        for i, j in product(range(3), repeat=2):
            if row == col:
                entry = sum(weight*matrix[row][i]*matrix[row][j]
                            for matrix, weight in weighted_rotations)
            else:
                entry = sum(
                    weight*(matrix[row][i]*matrix[col][j]+matrix[col][i]*matrix[row][j])
                    for matrix, weight in weighted_rotations
                )
            assert entry == F(int(row == col and i == j), 3)

minimum = F(266155, 63024)
dual = (F(439351, 126048), F(12691, 5252), -F(108935, 42016), -F(9890, 1313))
regular_returns = returned_rotors(depth=5, regular=True)
reduced_moments = {four_moments(rotation(rotor)) for rotor in regular_returns}
assert len(reduced_moments) == 23
for rotor, length in regular_returns.items():
    assert length >= minimum + dot(dual, four_moments(rotation(rotor)))
assert sum(weight*len(word) for word, weight in menu) == minimum

print(f"PASS: four-arc exclusion on all {len(full_returns)} full-graph returned rotors.")
print("PASS: exact five-arc regular menu scalarizes all six symmetric directions.")
print(f"PASS: optimal mean {minimum} among maximum-five laws, {len(regular_returns)} returned rotors.")
