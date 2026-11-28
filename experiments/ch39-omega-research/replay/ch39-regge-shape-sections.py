"""Exact midpoint and shape-density checks on the periodic Freudenthal lattice."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product


def body_incidence():
    counts = Counter()
    for origin in product(range(4), repeat=4):
        for order in permutations(range(4)):
            vertices = [origin]
            for axis in order:
                vertex = list(vertices[-1])
                vertex[axis] = (vertex[axis] + 1) % 4
                vertices.append(tuple(vertex))
            diagonals = [(x, y) for x, y in combinations(vertices, 2)
                         if all((b-a) % 4 == 1 for a, b in zip(x, y))]
            assert diagonals == [(vertices[0], vertices[-1])]
            counts[diagonals[0]] += 1
    assert len(counts) == 256 and set(counts.values()) == {24}


def determinant(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    return sum((-1)**j * value * determinant([row[:j] + row[j+1:] for row in matrix[1:]])
               for j, value in enumerate(matrix[0]))


def gram_minors(t):
    distances = {(i, j): t if (i, j) == (0, 4) else Q(1)
                 for i, j in combinations(range(5), 2)}
    gram = [[(distances[0, i] + distances[0, j] -
              (0 if i == j else distances[min(i, j), max(i, j)])) / 2
             for j in range(1, 5)] for i in range(1, 5)]
    return [determinant([row[:k] for row in gram[:k]]) for k in range(1, 5)]


def main():
    body_incidence()
    cutoffs = []
    for t in (Q(7, 6), Q(4, 3), Q(3, 2)):
        minors = gram_minors(t)
        d = minors[-1]
        assert all(m > 0 for m in minors)
        assert d == Q(1, 3) - Q(3, 16) * (t - Q(4, 3))**2
        assert 16*d > max(1, t)**4
        cutoffs.append(256**2 * Q(7, 85)**4 * d)
    assert cutoffs[0] == cutoffs[2] < 1 < cutoffs[1]
    # Upper rational enclosure of sqrt(63/64), used for all sections.
    upper = Q(992157, 1000000)
    assert upper**2 > Q(63, 64)
    assert ((1 + 255*upper)/256)**1920 < Q(289, 10**9)
    print("256 body diagonals, each incident to 24 simplices")
    print("squared volumes at the endpoints and midpoint:", cutoffs[0], cutoffs[1])
    print("midpoint/endpoint section density < 2.89e-7")


if __name__ == "__main__":
    main()
