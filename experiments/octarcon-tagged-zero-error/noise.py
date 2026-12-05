"""Cross-read probabilities for two-port cube references under a symmetric label error."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product

import sympy as sp


def pole_contributions():
    """Sum the compulsory wrong effects on the two true poles for every port pairing."""
    pairs = list(combinations(range(8), 2))
    counts = Counter()
    g = Q(280, 369)
    expected = {0: 0, 1: g / 84, 2: g / 56}
    for source, reader in product(pairs, repeat=2):
        i, j = source
        u, v = reader
        shared = len(set(source) & set(reader))
        # Inner products of the normalized between-block contrasts and port differences.
        bb = Q(2 * shared - 1, 3)
        be_squared = Q(((u in source) - (v in source)) ** 2, 3)
        eb_squared = Q(((i in reader) - (j in reader)) ** 2, 3)
        ee = Q((i == u) - (i == v) - (j == u) + (j == v), 2)
        wrong = g / 112 * ((1 + 3 * bb)**2 / 16 + 9 * be_squared / 4
                           + eb_squared / 4 + ee**2)
        assert wrong == expected[shared]
        counts[shared] += 1
    assert counts == {0: 420, 1: 336, 2: 28}
    return expected


def disjoint_probabilities():
    """Evaluate the same compulsory output map on all eight coherent input spinors."""
    x, y = sp.symbols("x y")
    sqrt = sp.sqrt
    omega = (-1 + sqrt(-3)) / 2
    sigma = sp.Rational(41, 2835)
    plus = (2*sqrt(2)*x**6*y - 7*x**3*y**4 - 2*sqrt(2)*y**7) / 27
    minus = sp.cancel(x*plus/y)
    octic = x*plus
    average = [plus/2, minus/2]
    top = [octic.diff(x)/8, octic.diff(y)/8]
    # Poles first, followed by the three antipodal pairs of ring vertices.
    spinors = [(1, 0), (0, 1)]
    for j in range(3):
        spinors.extend([(sqrt(6)/3, omega**j/sqrt(3)),
                        (1/sqrt(3), -omega**j*sqrt(6)/3)])
    probabilities = []
    for u, v in spinors:
        evaluation = {x: -v, y: u}
        components = [(4*t - a).subs(evaluation).expand(complex=True)
                      for t, a in zip(top, average)]
        squared_norm = sum(sp.conjugate(z)*z for z in components)
        probabilities.append(sp.simplify(squared_norm/(9*14*sigma)))
    assert probabilities == [0, 0] + [sp.Rational(5, 3321)] * 6
    return probabilities


if __name__ == "__main__":
    pole_wrong = pole_contributions()
    probabilities = disjoint_probabilities()
    for reader_axis in range(1, 4):
        outputs = (2*reader_axis, 2*reader_axis + 1)
        correct = sum(probabilities[i] for i in outputs) / 8
        wrong = sum(p for i, p in enumerate(probabilities) for j in outputs if i != j) / 8
        assert correct == Q(5, 13284)
        assert wrong == Q(25, 13284) < min(pole_wrong[1], pole_wrong[2])
    print(f"784 ordered port pairings; disjoint cross-read correct {correct}, wrong {wrong}")
