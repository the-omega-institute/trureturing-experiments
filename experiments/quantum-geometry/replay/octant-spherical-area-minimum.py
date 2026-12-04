"""Check the finite Gram comparisons at the root of the spherical area proof.

Run: python3 experiments/quantum-geometry/replay/octant-spherical-area-minimum.py
"""

from fractions import Fraction
from itertools import permutations, product
from math import isqrt

ROOT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def cell_gram(word):
    columns = ROOT
    for digit in word:
        a, b, c = columns
        ab, bc, ca = [tuple(x + y for x, y in zip(u, v))
                      for u, v in ((a, b), (b, c), (c, a))]
        columns = ((a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca))[int(digit)]
    return [[sum(x * y for x, y in zip(u, v)) for v in columns] for u in columns]


def compare_gram(word, reference):
    """Compare Gram entries after determinant normalization and column relabeling."""
    gram = cell_gram(word)
    det_squared = 4 ** word.count("3")
    positions = [(i, j) for i in range(3) for j in range(i, 3)]
    for order in permutations(range(3)):
        differences = [det_squared * reference[i][j] ** 3 - gram[order[i]][order[j]] ** 3
                       for i, j in positions]
        if min(differences) >= 0:
            return "equal" if max(differences) == 0 else "strict"
    return "unresolved"


def cotangent_bounds(word):
    """Enclose the cotangent of half the solid angle by integer square roots."""
    gram = cell_gram(word)
    terms = [(gram[0][0] * gram[1][1] * gram[2][2], 1)]
    for i in range(3):
        terms.append((gram[i][i], gram[(i + 1) % 3][(i + 2) % 3]))
    lower = sum(coefficient * isqrt(value * 1000**2) for value, coefficient in terms)
    upper = lower + sum(coefficient for _, coefficient in terms)
    denominator = 1000 * 2 ** word.count("3")
    return Fraction(lower, denominator), Fraction(upper, denominator)


def main():
    pending = ["".join(word) for word in product("0123", repeat=2)]
    equal_pairs = {a + b for a in "012" for b in "012" if a != b}
    remainders = [{"03", "13", "23", "33"}, {"033", "133", "233"}, set()]
    for depth, expected in enumerate(remainders, start=2):
        reference = cell_gram("0120"[:depth])
        outcomes = {word: compare_gram(word, reference) for word in pending}
        unresolved = {word for word, outcome in outcomes.items() if outcome == "unresolved"}
        equal = {word for word, outcome in outcomes.items() if outcome == "equal"}
        assert unresolved == expected
        assert equal == (equal_pairs if depth == 2 else set())
        print(f"depth {depth}: {len(pending)} tested, {len(equal)} equal, "
              f"unresolved {sorted(unresolved)}")
        pending = [word + digit for word in sorted(unresolved) for digit in "0123"]

    for reference, other in [("0", "3"), ("01", "03"), ("01", "33"), ("012", "033")]:
        ref_lower, _ = cotangent_bounds(reference)
        _, other_upper = cotangent_bounds(other)
        assert ref_lower > other_upper
        print(f"half-angle cotangent: {reference} > {other}")


if __name__ == "__main__":
    main()
