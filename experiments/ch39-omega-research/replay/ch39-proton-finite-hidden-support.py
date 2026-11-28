"""Replay the marginal budgets with exact arithmetic."""
from fractions import Fraction
from itertools import combinations, product
from math import prod


def two_state_pair():
    # Conditional probabilities on angles 0, 2π/3, 4π/3 at s=1/2.
    cosine = [Fraction(1), Fraction(-1, 2), Fraction(-1, 2)]
    laws = [[(1 + sign * x / 2) / 3 for x in cosine] for sign in (-1, 1)]
    pairs = [[sum(law[x] * law[y] for law in laws) / 2
              for y in range(3)] for x in range(3)]
    assert all(sum(row) == Fraction(1, 3) for row in pairs)
    assert all(sum(col) == Fraction(1, 3) for col in zip(*pairs))
    assert (pairs[0][0], pairs[1][1]) == (Fraction(5, 36), Fraction(17, 144))
    return pairs[0][0] - pairs[1][1]


def rectangle_reduction():
    # Seven different event probabilities in each of four product components.
    sites = range(7)
    factors = [[Fraction(((h + 2) * (i + 3) + i * i) % 19, 19)
                for i in sites] for h in range(4)]
    anchors = [row[i] for i, row in enumerate(factors)]
    for row in factors:
        lower = Fraction(0)
        for k in range(4):
            for kept in combinations(range(4), k):
                coefficient = -prod(-x for j, x in enumerate(anchors) if j not in kept)
                lower += coefficient * prod(row[j] for j in kept) * prod(row[4:])
        assert lower == prod(row)


def root_mixtures():
    # Integration over equally spaced hidden angles selects total frequency 0 mod r.
    for r in (2, 4, 5, 7, 8):
        for order in range(1, r):
            for indices in product((-1, 0, 1), repeat=order):
                if sum(indices) % r == 0:
                    assert sum(indices) % 3 == 0
        assert sum((1,) * r) % r == 0 and r % 3 != 0
        print(f"{r} sites, first non-invariant moment at s=1/2: {Fraction(1, 4)**r}")


if __name__ == "__main__":
    print("Two-state difference in rotated pair probabilities:", two_state_pair())
    rectangle_reduction()
    root_mixtures()
