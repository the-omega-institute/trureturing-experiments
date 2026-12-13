"""Enumerate simple cycles of the length-two history graph over three axes."""
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd
from pathlib import Path
from runpy import run_path


def simple_cycles():
    for first in product(range(3), repeat=2):
        def extend(path):
            for axis in range(3):
                next_pair = (path[-1][1], axis)
                if next_pair == first:
                    yield tuple(pair[0] for pair in path)
                elif next_pair > first and next_pair not in path:
                    yield from extend(path + [next_pair])
        yield from extend([first])


def coordinates(word):
    n = len(word)
    changes = sum(a != word[(i + 1) % n] for i, a in enumerate(word))
    alternating = sum(a != word[(i + 1) % n] and a == word[(i + 2) % n]
                      for i, a in enumerate(word))
    raw = word.count(0), word.count(1), changes, alternating, n
    divisor = gcd(*raw)
    return tuple(value // divisor for value in raw)


def constraints(point):
    """Nonnegative slacks in homogeneous coordinates (p0,p1,s,t,1)."""
    x, y, change, alternating, mass = point
    weights = (x, y, mass - x - y)
    yield from weights
    yield mass - change
    yield alternating
    yield change - alternating
    for p in weights:
        yield 2 * (mass - p) - change
        yield alternating - 2 * change + mass + 3 * p
        yield alternating - 2 * change + 3 * (mass - p)
    for p, q in permutations(weights, 2):
        yield alternating - change + mass - (p - q)
        yield alternating - 3 * change + 3 * mass - 2 * (p - q)


@lru_cache(maxsize=8192)
def determinant(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    total = 0
    for column, x in enumerate(matrix[0]):
        if x:
            minor = tuple(row[:column] + row[column + 1:] for row in matrix[1:])
            total += (-1) ** column * x * determinant(minor)
    return total


def intersection(rows):
    """Cofactors give the common point up to scale, when unique and finite."""
    coords = tuple((-1) ** j * determinant(tuple(row[:j] + row[j + 1:] for row in rows))
                   for j in range(5))
    if coords[-1] == 0:
        return None
    divisor = gcd(*coords) * (1 if coords[-1] > 0 else -1)
    return tuple(x // divisor for x in coords)


def check_native_words():
    model = run_path(str(Path(__file__).with_name("even-depth-frame-harmonics.py")))
    word = model["endpoint_word"]
    multiply = model["multiply"]
    dot = model["dot"]
    addresses = (450, 452, 449)
    for i, address in enumerate(addresses):
        left, right = word(address % 64), word(address // 64)
        if right != (4, 0, 0, 0) or left != tuple(4 * int(j == i + 1) for j in range(4)):
            raise AssertionError("Address does not encode the stated axis")
    for x, y, z in product(range(3), repeat=3):
        rays = [(1, 2, 3, 4)]
        for i in (x, y, z):
            rays.append(multiply(word(addresses[i] % 64), rays[-1]))
        three = all(dot(v, w) == 0 for v, w in combinations(rays[:3], 2))
        four = all(dot(v, w) == 0 for v, w in combinations(rays, 2))
        if three != (x != y) or four != (x == z and x != y):
            raise AssertionError((x, y, z))


def verify():
    check_native_words()
    cycles = list(simple_cycles())
    points = {coordinates(word) for word in cycles}
    if not all(min(constraints(point)) >= 0 for point in points):
        raise AssertionError("Cycle outside the proposed bounds")
    basis = [tuple(int(i == j) for j in range(5)) for i in range(5)]
    normals = set(zip(*(constraints(e) for e in basis), strict=True))
    vertices = set()
    for rows in combinations(sorted(normals), 4):
        point = intersection(rows)
        if point is not None and min(constraints(point)) >= 0:
            vertices.add(point)
    if not vertices <= points:
        raise AssertionError(f"Vertices without a cyclic witness: {vertices - points}")
    if (len(cycles), len(points), len(normals)) != (148, 56, 27):
        raise AssertionError("Enumeration did not reproduce the complete graph and inequalities")
    print(f"{len(cycles)} cycles, {len(points)} projected points, {len(normals)} inequalities, "
          f"{len(vertices)} vertices, each with a stationary periodic witness")


if __name__ == '__main__':
    verify()
