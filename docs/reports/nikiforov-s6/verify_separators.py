from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path
import json

POSITIONS = tuple(combinations(range(1, 6), 2)) + tuple((i, i) for i in range(1, 6))
PERMUTATIONS = tuple((0,) + order for order in permutations(range(1, 6)))
TYPES = tuple((1,) + signs for signs in product((1, -1), repeat=5))
NUMERATOR = 408
DENOMINATOR = 1000

assert 6 * NUMERATOR ** 2 < DENOMINATOR ** 2


def representatives():
    remaining = set(range(1 << len(POSITIONS)))
    while remaining:
        bits = min(remaining)
        a = [[1] * 6 for _ in range(6)]
        for offset, (i, j) in enumerate(POSITIONS):
            if bits & (1 << offset):
                a[i][j] = a[j][i] = -1
        orbit = {sum((a[p[i]][p[j]] < 0) << offset
                     for offset, (i, j) in enumerate(POSITIONS)) for p in PERMUTATIONS}
        remaining.difference_update(orbit)
        yield tuple(map(tuple, a)), len(orbit)


def inertia(core):
    a = [list(map(Fraction, row)) for row in core]
    positive = negative = 0
    while a:
        pivot = next((i for i in range(len(a)) if a[i][i] != 0), None)
        if pivot is None:
            edge = next(((i, j) for i, j in combinations(range(len(a)), 2)
                         if a[i][j] != 0), None)
            if edge is None:
                break
            pivot, j = edge
            for col in range(len(a)):
                a[pivot][col] += a[j][col]
            for row in range(len(a)):
                a[row][pivot] += a[row][j]
        diagonal = a[pivot][pivot]
        positive += diagonal > 0
        negative += diagonal < 0
        remaining = [i for i in range(len(a)) if i != pivot]
        a = [[a[i][j] - a[i][pivot] * a[pivot][j] / diagonal for j in remaining]
             for i in remaining]
    return positive, negative


def inverse(core):
    width = len(core)
    a = [list(map(Fraction, core[i])) + [Fraction(i == j) for j in range(width)]
         for i in range(width)]
    for j in range(width):
        p = next(i for i in range(j, width) if a[i][j] != 0)
        a[p], a[j] = a[j], a[p]
        pivot = a[j][j]
        a[j] = [value / pivot for value in a[j]]
        for i in range(width):
            if i != j and a[i][j] != 0:
                factor = a[i][j]
                a[i] = [x - factor * y for x, y in zip(a[i], a[j])]
    return tuple(tuple(row[width:]) for row in a)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def maximal_extensions(mandatory, compatible):
    available = tuple(v for v in TYPES if v not in mandatory and compatible(v, v)
                      and all(compatible(v, row) for row in mandatory))

    def visit(chosen, pending, excluded):
        if not pending:
            if not excluded:
                yield chosen
            return
        next_vertex, *rest = pending
        yield from visit(chosen + (next_vertex,),
                         tuple(v for v in rest if compatible(next_vertex, v)),
                         tuple(v for v in excluded if compatible(next_vertex, v)))
        yield from visit(chosen, tuple(rest), excluded + (next_vertex,))

    yield from visit((), available, ())


def certificates():
    collection = {}
    for line in Path('separators.jsonl').read_text().splitlines():
        core, vectors, signs, tests = json.loads(line)
        key = tuple(map(tuple, core)), frozenset(map(tuple, vectors))
        assert key not in collection
        collection[key] = tests
    return collection


def verify_cut(core, vectors, signs, tests):
    weights = [0] * len(vectors)
    lower = 0
    for test, sign, multiplier in tests:
        assert len(test) == 6 and all(type(x) is int for x in test)
        assert sign in (-1, 1) and type(multiplier) is int and multiplier > 0
        lower -= sign * multiplier * NUMERATOR * dot(test, (dot(row, test) for row in core))
        for i, vector in enumerate(vectors):
            weights[i] += multiplier * dot(vector, test) ** 2
    maxima = sum(sum(sorted((weight for weight, s in zip(weights, signs) if s == sign),
                            reverse=True)[:3]) for sign in (-1, 1))
    assert 6 * lower > DENOMINATOR * maxima
    return 6 * lower - DENOMINATOR * maxima


def main():
    counts = Counter()
    data = certificates()
    smallest_margin = None
    for core, orbit_size in representatives():
        counts['all_core_matrices'] += orbit_size
        counts['all_core_orbits'] += 1
        if inertia(core) != (3, 3):
            continue
        counts['eligible_core_matrices'] += orbit_size
        counts['eligible_core_orbits'] += 1
        core_inverse = inverse(core)
        transformed = {v: tuple(dot(row, v) for row in core_inverse) for v in TYPES}
        products = {(x, y): dot(x, transformed[y]) for x in TYPES for y in TYPES}

        def compatible(a, b):
            return abs(products[a, b]) == 1

        for extension in maximal_extensions(core, compatible):
            vectors = core + extension
            signs = [int(products[v, v]) for v in vectors]
            counts['maximal_extensions'] += 1
            if min(signs.count(-1), signs.count(1)) < 3:
                counts['sign_class_obstructions'] += 1
                continue
            counts['integer_certificates'] += 1
            margin = verify_cut(core, vectors, signs, data.pop((core, frozenset(vectors))))
            smallest_margin = margin if smallest_margin is None else min(smallest_margin, margin)
    assert not data
    assert counts['all_core_matrices'] == 32768
    assert counts['eligible_core_matrices'] == 14179
    assert counts['eligible_core_orbits'] == 169
    assert counts['maximal_extensions'] == 2827
    assert counts['sign_class_obstructions'] == 10
    assert counts['integer_certificates'] == 2817
    print(dict(counts))
    print('all certificates exact; minimum integer margin', smallest_margin)


if __name__ == '__main__':
    main()
