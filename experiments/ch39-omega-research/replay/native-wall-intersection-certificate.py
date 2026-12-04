"""Replay the F4 rank-two flat classification and connector denominator tests."""

from fractions import Fraction
from itertools import combinations, product
from math import gcd, lcm


SIGNS = (-1, 1)
AXES = tuple(tuple(int(axis == i) for i in range(4)) for axis in range(4))
SIMPLE = (
    (0, 1, -1, 0),
    (0, 0, 1, -1),
    (0, 0, 0, 1),
    (1, -1, -1, -1),
)


def canonical(values):
    denominator = lcm(*(Fraction(value).denominator for value in values))
    integers = tuple(int(denominator * value) for value in values)
    divisor = gcd(*integers)
    sign = next(value for value in integers if value)
    if sign < 0:
        divisor = -divisor
    return tuple(value // divisor for value in integers)


def dot(first, second):
    return sum(a * b for a, b in zip(first, second, strict=True))


def reflect(vector, normal):
    coefficient = Fraction(2 * dot(vector, normal), dot(normal, normal))
    return canonical(tuple(v - coefficient * n for v, n in zip(vector, normal, strict=True)))


def normal_plane(first, second):
    return canonical(tuple(
        first[i] * second[j] - first[j] * second[i]
        for i, j in combinations(range(4), 2)
    ))


def reflection_orbit(pair):
    frontier = [pair]
    visited = {normal_plane(*pair)}
    for first, second in frontier:
        for mirror in SIMPLE:
            next_pair = reflect(first, mirror), reflect(second, mirror)
            plane = normal_plane(*next_pair)
            if plane not in visited:
                visited.add(plane)
                frontier.append(next_pair)
    return visited


short_walls = set(AXES)
short_walls.update((1, *signs) for signs in product(SIGNS, repeat=3))
long_walls = {
    tuple(a + sign * b for a, b in zip(first, second, strict=True))
    for first, second in combinations(AXES, 2)
    for sign in SIGNS
}
assert len(short_walls) == len(long_walls) == 12
walls = short_walls | long_walls
planes = {normal_plane(first, second) for first, second in combinations(walls, 2)}
pairs = [(0, 1), (0, 2), (1, 2), (2, 3)]
orbits = [reflection_orbit((SIMPLE[i], SIMPLE[j])) for i, j in pairs]
counts = [len(orbit) for orbit in orbits]
assert counts == [16, 72, 18, 16]
assert sum(counts) == len(planes) == 122
assert set.union(*orbits) == planes
assert normal_plane(SIMPLE[0], SIMPLE[3]) in orbits[1]
assert normal_plane(SIMPLE[1], SIMPLE[3]) in orbits[1]
wall_pair_total = 16 * 3 + 72 + 18 * 6 + 16 * 3
assert wall_pair_total == len(list(combinations(walls, 2))) == 276

for d in (1, 2):
    assert {(a, b) for a, b in product(range(4), repeat=2) if (a*a + d*b*b) % 4 == 0} == {
        (a, b) for a, b in product((0, 2), repeat=2)
    }
for d in (2, 3):
    assert {(a, b) for a, b in product(range(5), repeat=2) if (a*a + d*b*b) % 5 == 0} == {(0, 0)}
assert {(a*a + 3*b*b) % 8 for a, b in product(range(1, 8, 2), repeat=2)} == {4}
for prime in (2, 5):
    assert {
        (a, b) for a, b in product(range(prime), repeat=2)
        if (a*a + a*b + b*b) % prime == 0
    } == {(0, 0)}


def matrix_product(first, second):
    return tuple(
        tuple(dot(row, column) % 5 for column in zip(*second, strict=True))
        for row in first
    )


unit = ((1, 0), (0, 1))
zero = ((0, 0), (0, 0))
i_matrix = ((2, 0), (0, 3))
j_matrix = ((0, 1), (4, 0))
k_matrix = matrix_product(i_matrix, j_matrix)
assert matrix_product(i_matrix, i_matrix) == matrix_product(j_matrix, j_matrix) == ((4, 0), (0, 4))
assert matrix_product(j_matrix, i_matrix) != k_matrix

numerators = {
    (axis, sign): tuple(
        tuple((3 * unit[row][column] + 4 * sign * matrix[row][column]) % 5 for column in range(2))
        for row in range(2)
    )
    for axis, matrix in enumerate((i_matrix, j_matrix, k_matrix))
    for sign in SIGNS
}
for first_axis, first_sign in numerators:
    first = numerators[first_axis, first_sign]
    assert first != zero and (first[0][0] * first[1][1] - first[0][1] * first[1][0]) % 5 == 0
    for second_axis, second_sign in numerators:
        second = numerators[second_axis, second_sign]
        composed = matrix_product(first, second)
        assert (composed == zero) == (first_axis == second_axis and first_sign == -second_sign)
        if (first_axis, first_sign) == (second_axis, second_sign):
            assert composed == first

print("F4 rank-two planes", dict(zip(("long A2", "mixed orthogonal", "B2", "short A2"), counts, strict=True)))
print("All 276 wall pairs, local norm obstructions and six-by-six connector cancellation passed")
