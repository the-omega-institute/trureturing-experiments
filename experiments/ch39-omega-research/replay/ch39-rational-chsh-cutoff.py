"""Replay the exact squared CHSH cutoff in the rational planar family."""

from fractions import Fraction
from math import gcd, isqrt


CEILING = 200_000
BRUTE_CEILING = 256


def primitive_triples(ceiling):
    for m in range(2, isqrt(ceiling - 1) + 1):
        largest_n = min(m - 1, isqrt(ceiling - m * m))
        for n in range(1, largest_n + 1):
            if (m - n) % 2 == 1 and gcd(m, n) == 1:
                a, b = sorted((m * m - n * n, 2 * m * n))
                yield a, b, m * m + n * n


def brute_primitives(ceiling):
    triples = set()
    for a in range(1, ceiling):
        for b in range(a, isqrt(ceiling * ceiling - a * a) + 1):
            hypotenuse_squared = a * a + b * b
            c = isqrt(hypotenuse_squared)
            if c * c == hypotenuse_squared and gcd(a, b) == 1:
                triples.add((a, b, c))
    return triples


def pell_hypotenuses(ceiling):
    m, n = 2, 1
    while m * m + n * n <= ceiling:
        assert abs(m * m - n * n - 2 * m * n) == 1
        yield m * m + n * n
        m, n = 2 * m + n, m


def verify():
    triples = list(primitive_triples(CEILING))
    brute = brute_primitives(BRUTE_CEILING)
    assert {triple for triple in triples if triple[2] <= BRUTE_CEILING} == brute

    scores_at_hypotenuse = {}
    for a, b, c in triples:
        score = Fraction(4 * (a + b)**2, c * c)
        scores_at_hypotenuse[c] = max(score, scores_at_hypotenuse.get(c, 0))

    rungs = tuple(pell_hypotenuses(CEILING))
    rung_set = set(rungs)
    expected_hypotenuse = 5
    winning_hypotenuse = 0
    best_score = Fraction(0)
    records = []
    control = None
    for cutoff in range(5, CEILING + 1):
        candidate = scores_at_hypotenuse.get(cutoff, 0)
        if candidate > best_score:
            best_score = candidate
            winning_hypotenuse = cutoff
            records.append(cutoff)
        if cutoff in rung_set:
            expected_hypotenuse = cutoff
        deficit = Fraction(4, expected_hypotenuse**2)
        assert winning_hypotenuse == expected_hypotenuse, cutoff
        assert best_score == 8 - deficit, cutoff
        if cutoff == 13:
            control = winning_hypotenuse, 8 - best_score

    assert tuple(records) == rungs
    assert control == (5, Fraction(4, 25))
    print(f"{len(triples):,} primitive triples agree with the Pell formula at all "
          f"{CEILING - 4:,} integer cutoffs from 5 through {CEILING:,}")
    print(f"Independent leg enumeration matches all {len(brute)} primitive triples through {BRUTE_CEILING}")
    print(f"Strict record hypotenuses {', '.join(map(str, records))}")
    print(f"At cutoff 13 the winning hypotenuse is {control[0]} and the squared deficit is {control[1]}")


if __name__ == "__main__":
    verify()
