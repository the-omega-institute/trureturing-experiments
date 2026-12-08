"""Replay the integral reduction of canonical guarded normal paths."""

from contextlib import redirect_stdout
from io import StringIO
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path


with redirect_stdout(StringIO()):
    base = run_path(str(Path(__file__).with_name("orthogonal-half-literal-arc-replay.py")))
basis, vertices, edge_gate = (base[key] for key in ("basis", "vertices", "edge_gate"))
one = basis[0]
action, conjugate, dot, canonical_step = (
    base[key] for key in ("action", "conjugate", "dot", "canonical_step")
)
eye = tuple(tuple(int(entry) for entry in row) for row in basis)
neighbors = {x: sorted(y for y in vertices if (x, y) in edge_gate) for x in vertices}


def integral_matrix(denominator, columns):
    rows = tuple(tuple(denominator * value for value in row) for row in zip(*columns))
    assert all(value.denominator == 1 for row in rows for value in row)
    return tuple(tuple(int(value) for value in row) for row in rows)


def matmul(left, right):
    columns = tuple(zip(*right))
    return tuple(tuple(sum(a * b for a, b in zip(row, col)) for col in columns) for row in left)


def scale(matrix, multiplier):
    return tuple(tuple(multiplier * value for value in row) for row in matrix)


edge_matrices = {
    (x, y): integral_matrix(6, (canonical_step(x, y, v) for v in basis))
    for x, y in edge_gate
}
folds = {}
for (x, y), (a, b) in edge_gate.items():
    z = action(a, b, x)
    assert z == tuple(yy - xx for xx, yy in zip(x, y))
    assert dot(x, z) == -base["half"] and (y, z) in edge_gate
    full = integral_matrix(2, (action(a, b, v) for v in basis))
    pullback = {v: action(conjugate(a), conjugate(b), v) for v in vertices}
    assert set(pullback.values()) == vertices and pullback[z] == x
    assert matmul(edge_matrices[y, z], edge_matrices[x, y]) == scale(full, 18)
    folds[x, y] = full, pullback

    normal_sum = tuple(xx + yy for xx, yy in zip(x, y))
    numerator = edge_matrices[x, y]
    for row, col in product(range(4), repeat=2):
        delta = numerator[row][col] - 2 * normal_sum[row] * normal_sum[col]
        assert delta.numerator % 3 == 0
print("PASS: all 192 primitive matrices have the claimed mod-3 rank-one numerator.")


def reduce_path(path, reverse=False):
    path = list(path)
    post, post_denominator = eye, 1
    while True:
        positions = range(len(path) - 2)
        if reverse:
            positions = reversed(positions)
        for index in positions:
            x, y, z = path[index:index + 3]
            if x == z:
                del path[index + 1:index + 3]
                break
            if dot(x, z) == -base["half"]:
                full, pullback = folds[x, y]
                post = matmul(post, full)
                post_denominator *= 2
                path[index + 1:] = [pullback[v] for v in path[index + 3:]]
                break
        else:
            return path, post, post_denominator


def path_matrix(path):
    numerator = eye
    for x, y in zip(path, path[1:]):
        numerator = matmul(edge_matrices[x, y], numerator)
    return numerator, 6 ** (len(path) - 1)


def ternary_exponent(path, numerator):
    exponent = len(path) - 1
    while all(value % 3 == 0 for row in numerator for value in row):
        assert exponent >= 1
        numerator = tuple(tuple(value // 3 for value in row) for row in numerator)
        exponent -= 1
    return exponent


def verify(path):
    numerator, denominator = path_matrix(path)
    exponent = ternary_exponent(path, numerator)
    for reverse in (False, True):
        reduced, post, post_denominator = reduce_path(path, reverse=reverse)
        assert len(reduced) - 1 == exponent
        short_num, short_den = path_matrix(reduced)
        assert scale(matmul(post, short_num), denominator) == scale(
            numerator, short_den * post_denominator
        )


frontier = [(one,)]
paths = 0
for length in range(5):
    for path in frontier:
        verify(path)
        paths += 1
    if length < 4:
        frontier = [(*path, end) for path in frontier for end in neighbors[path[-1]]]
random = Random(724)
for length in (5, 7, 9, 11):
    for _ in range(128):
        path = [random.choice(sorted(vertices))]
        for _ in range(length):
            path.append(random.choice(neighbors[path[-1]]))
        verify(path)
        paths += 1
assert paths == 5193
print(f"PASS: leftmost and rightmost reductions agree with exact matrix denominators in {paths} paths.")


def tangent_numerator(axis):
    x, y, z = axis
    cross = ((0, -z, y), (z, 0, -x), (-y, x, 0))
    entries = tuple(tuple(3 * int(i == j) + axis[i] * axis[j] + 3 * cross[i][j]
                          for j in range(3)) for i in range(3))
    assert all(value % 2 == 0 for row in entries for value in row)
    return tuple(tuple(value // 2 for value in row) for row in entries)


tangent_axes = tuple((1, *signs) for signs in product((-1, 1), repeat=2))
tangent_gates = {u: tangent_numerator(u) for u in tangent_axes}
masks = [signs for signs in product((-1, 1), repeat=3)
         if signs[0] * signs[1] * signs[2] == 1]
tetrahedral = {tuple(tuple(mask[i] * int(j == (i + shift) % 3) for j in range(3))
                     for i in range(3)) for mask in masks for shift in range(3)}
eye3 = tuple(tuple(int(i == j) for j in range(3)) for i in range(3))


def decode(matrix, exponent):
    word = []
    for _ in range(exponent):
        line = next(col for col in zip(*matrix) if any(value % 3 for value in col))
        axis = tuple(1 if (value * line[0]) % 3 == 1 else -1 for value in line)
        word.append(axis)
        pulled_back = matmul(tuple(zip(*tangent_gates[axis])), matrix)
        assert all(value % 9 == 0 for row in pulled_back for value in row)
        matrix = tuple(tuple(value // 9 for value in row) for row in pulled_back)
    assert matrix in tetrahedral
    return tuple(word), matrix


level = [((), eye3)]
rotations = 0
for exponent in range(6):
    assert len(level) == (1 if exponent == 0 else 4 * 3 ** (exponent - 1))
    for word, matrix in level:
        for native_frame in tetrahedral:
            assert decode(matmul(matrix, native_frame), exponent) == (word, native_frame)
            rotations += 1
    level = [((*word, axis), matmul(matrix, gate))
             for word, matrix in level for axis, gate in tangent_gates.items()
             if not word or axis != word[-1]]
assert rotations == 5820

signed_half_gates = [tangent_numerator(u) for u in product((-1, 1), repeat=3)]
for length in range(1, 15):
    for _ in range(16):
        matrix = random.choice(sorted(tetrahedral))
        exponent = length
        for _ in range(length):
            matrix = matmul(random.choice(signed_half_gates), matrix)
        while exponent and all(value % 3 == 0 for row in matrix for value in row):
            matrix = tuple(tuple(value // 3 for value in row) for row in matrix)
            exponent -= 1
        word, rebuilt = decode(matrix, exponent)
        assert len(word) == exponent
        for axis in reversed(word):
            rebuilt = matmul(tangent_gates[axis], rebuilt)
        assert rebuilt == matrix
print("PASS: decoded 5820 tangent maps by right native frames, plus 224 signed mixed words.")


def check_compiled_word(path):
    """Execute the ordered integer rules for the four independent input columns."""
    length = len(path) - 1
    exponent = max(ternary_exponent(path[:end], path_matrix(path[:end])[0])
                   for end in range(1, len(path) + 1))
    radial_scale = 2 * 3 ** exponent
    tags = []
    for index in range(length):
        p, q = (17, 19) if index % 2 == 0 else (23, 29)
        tags.append(p ** index * q ** (length - index))
    tags.append(1)
    frames = zip(path, path[1:])
    rules = [(index, scale(edge_matrices[edge], 2 * tags[index + 1]), 12 * tags[index])
             for index, edge in enumerate(frames)]
    rules.reverse()
    for initial in eye:
        state = tuple(entry * radial_scale * tags[0] for entry in initial)
        nominal = initial
        for index, (x, y) in enumerate(zip(path, path[1:])):
            enabled = []
            for label, matrix, divisor in rules:
                numerator = [sum(a * b for a, b in zip(row, state)) for row in matrix]
                if all(value % divisor == 0 for value in numerator):
                    enabled.append((label, tuple(value // divisor for value in numerator)))
            assert len(enabled) == 1 and enabled[0][0] == index
            state = enabled[0][1]
            nominal = canonical_step(x, y, nominal)
            assert state == tuple(entry * radial_scale * tags[index + 1] for entry in nominal)
        assert all(any(sum(a * b for a, b in zip(row, state)) % divisor for row in matrix)
                   for _, matrix, divisor in rules)


triangle = (one, base["roots"][0], base["roots"][1], one)
sample = [one]
for address in (0, 0, 3, 2, 6):
    sample.append(base["multiply"](sample[-1], base["roots"][address]))
assert sample[-1] == one
check_compiled_word((*sample, *triangle[1:]))
check_compiled_word((*sample, *tuple(reversed(triangle))[1:]))
print("PASS: both eight-arc signed reference words execute and halt under first-divisible integer rules.")
