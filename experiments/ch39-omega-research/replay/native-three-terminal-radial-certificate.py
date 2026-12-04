"""Replay the twelve-ray calibration with Python's exact rational arithmetic."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


RAYS = [tuple(2 * int(i == j) for i in range(4)) for j in range(4)]
RAYS += [(1, *signs) for signs in product((-1, 1), repeat=3)]
LABELS = range(len(RAYS))
TARGET = (F(23, 200), F(33, 400), F(3, 40))


def relation(a, b):
    dot = sum(x * y for x, y in zip(RAYS[a], RAYS[b]))
    return {4: 0, 2: 1, 0: 2}[abs(dot)]


def check_star(edge, expected_q):
    edges = ((0, 3, edge), (1, 3, edge), (2, 3, edge))
    joint = graph_pair_marginals(4, edges)
    for table in joint:
        assert all(table[a, b] == TARGET[relation(a, b)] / 12 for a, b in product(LABELS, repeat=2))
    q, at_anchor = graph_events(4, edges)
    assert q == at_anchor == expected_q


def graph_weights(order, edges):
    for labels in product(LABELS, repeat=order):
        weight = 1
        for a, b, edge in edges:
            weight *= edge[relation(labels[a], labels[b])]
        yield labels, weight


def graph_pair_marginals(order, edges):
    tables = [Counter() for _ in range(3)]
    total = 0
    for (a, b, c, *_), weight in graph_weights(order, edges):
        total += weight
        for table, pair in zip(tables, ((a, b), (a, c), (b, c))):
            table[pair] += weight
    return [{pair: F(weight, total) for pair, weight in table.items()} for table in tables]


def graph_events(order, edges):
    total = anchor = orthogonal = both = 0
    for (a, b, c, *_), weight in graph_weights(order, edges):
        total += weight
        anchor += weight * (a == 0)
        if relation(a, b) == relation(a, c) == relation(b, c) == 2:
            orthogonal += weight
            both += weight * (a == 0)
    return F(orthogonal, total), F(both, anchor)


def x_at(z):
    return (11 * z**3 + 14 * z - 20) / (10 - 11 * z**2)


def z_moment(x, z, counts):
    return sum((40 * j - 27) * n * x**i * z**j for (i, j), n in counts.items())


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    total = 0
    for col, entry in enumerate(rows[0]):
        minor = [row[:col] + row[col + 1:] for row in rows[1:]]
        total += (-1)**col * entry * determinant(minor)
    return total


def check_weak_arms(counts, xlo, xhi, zlo, zhi):
    # A mask selects an equal-ray (0) or distinct-ray same-coset (2) arm.
    pair = [[relation(a, b) for b in LABELS] for a in LABELS]
    hidden_counts = Counter()
    for a, b, c in product(LABELS, repeat=3):
        pattern = (pair[a][b], pair[a][c], pair[b][c])
        orbit = (pattern.count(0), pattern.count(2))
        for hidden in LABELS:
            mask = (pair[a][hidden], pair[b][hidden], pair[c][hidden])
            if 1 not in mask:
                hidden_counts[orbit, mask] += 1

    for mask in product((0, 2), repeat=3):
        lower = 0
        sign = (-1)**mask.count(2)
        for subset in combinations(counts, 4):
            event_rows, arm_rows = [], []
            for i, j in subset:
                event_rows.append([1, i, j, int((i, j) == (0, 3))])
                count = hidden_counts[(i, j), mask]
                arm_rows.append([1, i, j, F(sign * count, counts[i, j])])
            coefficient = determinant(event_rows) * determinant(arm_rows)
            x, z = (xlo, zlo) if coefficient >= 0 else (xhi, zhi)
            lower += coefficient * prod(counts[i, j] * x**i * z**j for i, j in subset)
        assert lower > 0, mask


def check_triangle(counts):
    # F + (59/3) H = 11520 ((11 z^2 - 10) x + 11 z^3 + 14 z - 20).
    combined = {
        (i, j): (200 * i - 69 + F(59, 3) * (40 * j - 27)) * n / 11520
        for (i, j), n in counts.items()
    }
    assert {degree: coefficient for degree, coefficient in combined.items() if coefficient} == {
        (1, 2): 11, (1, 0): -10, (0, 3): 11, (0, 1): 14, (0, 0): -20
    }

    lo = F("0.91284322586273099")
    hi = F("0.91284322586273100")
    assert 11 * lo**3 + 14 * lo > 20
    assert 10 > 11 * hi**2
    xlo, xhi = x_at(lo), x_at(hi)
    assert xlo > 1 > hi > lo > 0 and xlo + lo > 2
    assert z_moment(xlo, lo, counts) > 0 > z_moment(xhi, hi, counts)
    check_weak_arms(counts, xlo, xhi, lo, hi)

    partition_lower = sum(n * xlo**i * lo**j for (i, j), n in counts.items())
    partition_upper = sum(n * xhi**i * hi**j for (i, j), n in counts.items())
    qlo, qhi = 72 * lo**3 / partition_upper, 72 * hi**3 / partition_lower
    assert F("0.030791813311668") < qlo <= qhi < F("0.030791813311670")
    gap = F(129, 4000) - qhi
    log_lower = 2 * sum(F(1, 5)**(2 * k + 1) / (2 * k + 1) for k in range(4))
    assert gap * log_lower > F("0.0005912")


def check_relaxation():
    # In order: same ray, different coset, distinct rays in one coset.
    probabilities = (F(1, 25) + F(3, 10) / 4, F(33, 50), F(3, 10) * F(3, 4))
    assert probabilities == (TARGET[0], 8 * TARGET[1], 3 * TARGET[2])
    assert F(3, 10) * F(3, 8) == F(9, 80)


if __name__ == "__main__":
    for a in LABELS:
        assert Counter(relation(a, b) for b in LABELS) == {0: 1, 1: 8, 2: 3}
        coset = [b for b in LABELS if relation(a, b) != 1]
        assert all(relation(b, c) != 1 for b, c in product(coset, repeat=2))

    patterns = Counter((relation(a, b), relation(a, c), relation(b, c))
                       for a, b, c in product(LABELS, repeat=3))
    assert (1, 1, 1) in patterns
    for edge in range(3):
        for pair_type in (0, 2):
            pattern = [1, 1, 1]
            pattern[edge] = pair_type
            assert tuple(pattern) in patterns
    counts = Counter()
    for pattern, n in patterns.items():
        counts[pattern.count(0), pattern.count(2)] += n
    assert counts == {(3, 0): 12, (1, 2): 108, (1, 0): 288,
                      (0, 3): 72, (0, 1): 864, (0, 0): 384}

    check_star((30, 9, 6), F(129, 4000))
    check_star((26, 11, 2), F(457, 12000))
    check_triangle(counts)
    check_relaxation()
    print("Forest endpoints: 129/4000 and 457/12000")
    print("Triangle: 0.030791813311668 < q < 0.030791813311670")
    print("Weak hidden arms: all eight cubic coefficients are positive")
    print("Relaxed maximum: 9/80")
    print("Conditional smooth-prime mean gap: greater than 0.0005912")
