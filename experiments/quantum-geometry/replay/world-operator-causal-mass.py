"""Exact eight-path pinching records, causal cuts and dual optimality certificate."""
from fractions import Fraction as F
from itertools import combinations
from math import comb


def deficit(initial, final, reaches):
    """Largest unmet demand among all subsets of final cells."""
    excess = F(0)
    for size in range(1, len(final)+1):
        for cells in combinations(range(len(final)), size):
            demand = sum(final[j] for j in cells)
            supply = sum(weight for i, weight in enumerate(initial)
                         if any(reaches(i, j) for j in cells))
            excess = max(excess, demand-supply)
    return excess


def verify_transport():
    uniform = [F(1, 8)]*8
    localized = [F(1)] + [F(0)]*7
    # Squared distance in units of the cube side squared.
    shells = [deficit(uniform, localized, lambda i, j: bin(i ^ j).count("1") <= k)
              for k in range(4)]
    assert shells == [F(7, 8), F(1, 2), F(1, 8), 0]
    # Each final vertex can reach enough mass alone. Together two share one supplier.
    initial = [F(1, 2)]*2
    final = [F(1, 3)]*3
    def reaches(i, j):
        return (i == 0 and j < 2) or (i == 1 and j == 2)
    for j, q in enumerate(final):
        assert q <= sum(w for i, w in enumerate(initial) if reaches(i, j))
    assert deficit(initial, final, reaches) == F(1, 6)
    print("sharp vertex, increasing causal radius:", ", ".join(map(str, shells)))


def check_dual():
    x, y = F(5, 16), F(11, 10)
    for k in range(1, 8):
        a = F(k, 8)
        assert x >= 0 and y >= 1-a and y >= -a
        assert y-1+2*a >= 0
        determinant = x*(y-1+2*a)-a*(1-a)
        assert determinant >= 0
        assert (determinant == 0) == (k in (1, 2))
    return (F(9, 2)*x + F(7, 2)*y)/8


def check_instrument():
    gram = [[F(0) for _ in range(8)] for _ in range(8)]
    mean = [F(0)]*8
    total_variation = F(0)
    for k, high, low, weight in [(1, 49, 9, F(5883, 8000)), (2, 27, 7, F(2117, 8000))]:
        for subset in combinations(range(8), k):
            v = [high if i in subset else low for i in range(8)]
            squared_norm = sum(x*x for x in v)
            probability = weight/comb(8, k)
            posterior = [F(x*x, squared_norm) for x in v]
            positive_excess = sum(q-F(1, 8) for q in posterior if q > F(1, 8))
            assert positive_excess == sum(posterior[i]-F(1, 8) for i in subset)
            total_variation += probability * positive_excess
            for i in range(8):
                mean[i] += probability*posterior[i]
                for j in range(8):
                    gram[i][j] += 8*probability*v[i]*v[j]/squared_norm
    assert mean == [F(1, 8)]*8
    assert all(gram[i][j] == (1 if i == j else F(1, 2))
               for i in range(8) for j in range(8))
    # Markov mixture of identity and a uniform diagonal Walsh phase.
    for i in range(8):
        for j in range(8):
            phases = [(-1)**bin(h & (i ^ j)).count("1") for h in range(8)]
            assert F(1, 2) + F(sum(phases), 16) == gram[i][j]
    assert total_variation == check_dual() == F(841, 1280)
    assert total_variation-F(21, 32) == F(1, 1280)
    print(f"discarded record gives uniform weights; record TV ranges from 0 to {total_variation}")


def check_travel_time():
    uniform = [F(1, 8)]*8
    cases = [(1, F(2, 3), 7, F(7, 9), F(7, 24)),
             (2, F(7, 48), 49, F(301, 576), F(49, 768))]
    for shell, y, high, weight, target in cases:
        def reaches(i, j):
            return bin(i ^ j).count("1") <= shell

        for k in range(1, 8):  # Empty and full sets have zero reward.
            a = F(k, 8)
            for subset in combinations(range(8), k):
                b = F(sum(any(reaches(i, j) for j in subset) for i in range(8)), 8)
                assert b >= a and y+b+a-1 >= 0
                assert (b-a)*(y+b+a-1) >= a*(1-a)
                assert k == 1 or y >= 1-b
                assert k == 7 or y >= -b
        # Orbit average plus idle: the diagonal is one and this is every cross entry.
        cross = F(2*high+6, high**2+7)
        assert 1-weight+weight*cross == F(1, 2)
        posterior = [F(high**2, high**2+7)] + [F(1, high**2+7)]*7
        assert weight*deficit(uniform, posterior, reaches) == 7*y/16 == target
        print(f"maximum mean causal deficit through shell {shell}: {target}")


if __name__ == "__main__":
    verify_transport()
    check_instrument()
    check_travel_time()
