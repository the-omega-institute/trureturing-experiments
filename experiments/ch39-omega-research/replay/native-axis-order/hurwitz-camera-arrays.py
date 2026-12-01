"""Compute exact joint Hopf distances across the three shortest-shell execution classes."""
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

quaternion = run_path(str(Path(__file__).with_name("undo-word-overlap.py")))
multiply = quaternion["multiply"]
conjugate = quaternion["conjugate"]
diagonals = tuple((1, y, z) for y, z in product((-1, 1), repeat=2))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross_class_pairs():
    q8 = [tuple(sign if i == k else 0 for i in range(4)) for k in range(4) for sign in (-1, 1)]
    doubled_units = [tuple(2*x for x in unit) for unit in q8] + list(product((-1, 1), repeat=4))
    labels = {u: min(multiply(h, u) for h in q8) for u in doubled_units}
    assert len(set(labels.values())) == 3
    pairs = [(u, v) for u, v in combinations(doubled_units, 2) if labels[u] != labels[v]]
    assert len(pairs) == 192
    return pairs


def readout(unit, direction):
    rotated = multiply(multiply(unit, (0, *direction)), conjugate(unit))
    assert rotated[0] == 0 and all(entry % 4 == 0 for entry in rotated)
    return tuple(entry // 4 for entry in rotated[1:])


def direct(axes, weights, pairs, projective):
    units = {unit for pair in pairs for unit in pair}
    readings = {unit: [readout(unit, axis) for axis in axes] for unit in units}
    minimum = None
    for a, b in pairs:
        distance = Fraction(0)
        for x, y, weight in zip(readings[a], readings[b], weights):
            correlation = Fraction(dot(x, y), dot(x, x))
            distance += weight * (2 - 2*(abs(correlation) if projective else correlation))
        minimum = distance if minimum is None else min(minimum, distance)
    return minimum


def predicted(axes, weights, projective):
    alternatives = []
    for sign in diagonals:
        squared_distance = Fraction(0)
        for axis, weight in zip(axes, weights):
            twice_cosine = Fraction(dot(sign, axis)**2, dot(axis, axis)) - 1
            squared_distance += weight * (2 - (abs(twice_cosine) if projective else twice_cosine))
        alternatives.append(squared_distance)
    return min(alternatives)


if __name__ == "__main__":
    pairs = cross_class_pairs()
    checks = 0
    for size in range(1, 5):
        for axes in combinations(diagonals, size):
            weights = [Fraction(i, sum(range(1, size+1))) for i in range(1, size+1)]
            for projective in (False, True):
                factor = Fraction(4 if projective else 8, 3)
                for r in range(size):
                    retained = []
                    for live in combinations(range(size), size-r):
                        directions = [axes[i] for i in live]
                        surviving = [weights[i] for i in live]
                        value = direct(directions, surviving, pairs, projective)
                        assert value == predicted(directions, surviving, projective)
                        retained.append(value)
                        checks += 1
                    assert min(retained) == factor * (1 - sum(sorted(weights, reverse=True)[:r+1]))
    for axes in (
        [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
        [(1, 2, 3), (0, 3, 4)],
        [(1, 1, 0), (1, -1, 0)],
        list(diagonals),
    ):
        weights = [Fraction(1, len(axes))] * len(axes)
        values = [direct(axes, weights, pairs, projective) for projective in (False, True)]
        assert values == [predicted(axes, weights, projective) for projective in (False, True)]
        print(axes, *values)
    print("cross-class pairs", len(pairs), "labelled configurations with erasures", checks)
