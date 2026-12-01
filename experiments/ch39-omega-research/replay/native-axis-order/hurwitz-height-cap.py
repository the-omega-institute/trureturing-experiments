"""Finite upper and lower one-run bounds for disjoint squarefree-height distributions."""
from fractions import Fraction
from collections import Counter
from math import isqrt


def admissible(limit, baseline):
    least = list(range(limit + 1))
    for p in range(2, isqrt(limit) + 1):
        if least[p] == p:
            for multiple in range(p * p, limit + 1, p):
                if least[multiple] == multiple:
                    least[multiple] = p
    weights = {1: 1}
    for n in range(2, limit + 1):
        p = least[n]
        q = n // p
        if p != baseline and p % 4 == 1 and q % p and q in weights:
            weights[n] = 2 * weights[q]
    return weights


def test(limit):
    weights = admissible(limit, 5)
    frontier = [n for n in weights if 13 * n > limit]
    total = sum(weights.values())
    top = sum(weights[n] for n in frontier)
    assert top
    if limit <= 1000:
        assert all(a == b or a % b for a in frontier for b in frontier)
        masses = Counter()
        for n in frontier:
            for divisor in weights:
                if n % divisor == 0:
                    sign = (-1) ** (weights[divisor].bit_length() - 1)
                    masses[divisor] += sign
        assert sum(masses.values()) == 0
        assert sum(map(abs, masses.values())) == top
        for event in weights:
            survival = sum(v for k, v in masses.items() if k % event == 0)
            expected = (-1) ** (weights[event].bit_length() - 1) if event in frontier else 0
            assert survival == expected
    lower, upper = Fraction(2, total - 1), Fraction(2, top)
    exact = None
    if max(weights.values()) <= 4:
        pairs = [n for n, w in weights.items() if w == 4]
        isolated = [p for p, w in weights.items()
                    if w == 2 and all(pair % p for pair in pairs)]
        exact = Fraction(1, 2 * len(pairs) + len(isolated))
        assert lower <= exact <= upper
    print(limit, len(weights), total, top, lower, upper, exact)


if __name__ == '__main__':
    print("X heights total_weight top_weight lower upper exact_if_rank_at_most_two")
    for cap in (13, 17, 100, 200, 221, 377, 1000, 6408, 6409, 10000, 100000, 1000000):
        test(cap)
