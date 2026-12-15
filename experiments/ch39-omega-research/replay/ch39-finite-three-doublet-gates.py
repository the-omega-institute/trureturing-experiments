"""Exact controls for the finite three-doublet gate classification."""

from collections import Counter
from itertools import permutations, product
from math import prod


AXES = range(3)
KLEIN = tuple(signs for signs in product((-1, 1), repeat=3) if prod(signs) == 1)
VERTICES = tuple(product((0, 1), repeat=3))


def sign(p):
    inversions = sum(p[i] > p[j] for i in AXES for j in range(i + 1, 3))
    return (-1) ** inversions


def rotation_trace(v, p):
    return sign(p) * sum(v[i] for i in AXES if p[i] == i)


def average(total, order):
    result, remainder = divmod(total, order)
    assert remainder == 0
    return result


def polyhedral_controls():
    octahedral = tuple(permutations(AXES))
    tetrahedral = tuple(p for p in octahedral if sign(p) == 1)
    for name, complement, expected_traces, expected_dimensions in (
        ("tetrahedral", tetrahedral, {3: 1, -1: 3, 0: 8}, (6, 2, 2)),
        ("octahedral", octahedral, {3: 1, -1: 9, 0: 8, 1: 6}, (5, 1, 2)),
    ):
        traces = Counter(rotation_trace(v, p) for v, p in product(KLEIN, complement))
        assert traces == expected_traces
        diagonal = average(sum(count * (1 + trace) ** 3 for trace, count in traces.items()),
                           len(KLEIN) * len(complement))
        total = twisted_total = 0
        for v, w, p in product(KLEIN, KLEIN, complement):
            vw = tuple(a * b for a, b in zip(v, w))
            t1, t2, t3 = (rotation_trace(x, p) for x in (v, w, vw))
            total += (1 + t1) * (1 + t2) * (1 + t3)
            twisted_total += (1 + t1) * (1 + t2) * (1 + sign(p) * t3)
        order = len(KLEIN) ** 2 * len(complement)
        result = diagonal, average(total, order), average(twisted_total, order)
        assert result == expected_dimensions
        print(f"{name}: diagonal, sum graph, sign-twisted sum graph = {result}")

    # The third factor is the cyclic half-turn selected by the S4 sign.
    total = sum(4 * (1 + rotation_trace(v, p)) ** 2
                for v, p in product(KLEIN, tetrahedral))
    assert average(total, 24) == 4
    print("octahedral graph pair with cyclic sign quotient: dimension 4")


def dihedral_dimension(modulus, generators, flips):
    weights = {
        x: tuple(sum(bit * value for bit, value in zip(x, a)) % modulus for a in generators)
        for x in VERTICES
    }
    collisions = {(x, y) for x, y in product(VERTICES, repeat=2) if weights[x] == weights[y]}
    for flip in flips:
        translated = {(tuple(a ^ b for a, b in zip(x, flip)),
                       tuple(a ^ b for a, b in zip(y, flip))) for x, y in collisions}
        assert translated == collisions

    dimension = average(len(collisions), len(flips))
    if dimension == 5:
        classes = Counter(weights.values())
        assert sorted(classes.values()) == [1, 1, 1, 1, 1, 1, 2]
        x, y = (x for x in VERTICES if classes[weights[x]] == 2)
        assert all(a != b for a, b in zip(x, y))
    return dimension


def dihedral_controls():
    synchronized = ((0, 0, 0), (1, 1, 1))
    plane = tuple((a, a, b) for a, b in product((0, 1), repeat=2))
    axes = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    cases = (
        ("D7 graph", 7, ((1, 2, 4),), synchronized, 5),
        ("mixed orders 3, 4, 12", 12, ((4, 0, 8), (0, 3, 9)), synchronized, 5),
        ("pair and triple relations", 7, ((1, 1, 2),), synchronized, 7),
        ("D2 diagonal", 2, ((1, 1, 1),), synchronized, 16),
        ("sign plane", 5, ((1, 1, 0), (0, 0, 1)), plane, 3),
        ("full sign group", 5, axes, VERTICES, 1),
    )
    for name, modulus, generators, flips, expected in cases:
        dimension = dihedral_dimension(modulus, generators, flips)
        assert dimension == expected
        print(f"{name}: dimension {dimension}")


if __name__ == "__main__":
    polyhedral_controls()
    dihedral_controls()
