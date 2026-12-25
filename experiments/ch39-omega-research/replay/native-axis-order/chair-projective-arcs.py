"""Projective readings of successive shell arc cotangents, including readings at infinity."""
from fractions import Fraction
from itertools import combinations


def cross_ratio(points):
    a, b, c, d = points
    det = lambda p, q: p[0] * q[1] - p[1] * q[0]
    return Fraction(det(c, a) * det(d, b), det(c, b) * det(d, a))


def project(index, matrix):
    # The scaling by sqrt(2) from the actual cotangent is a projectivity.
    q = 1 + 1 + index * (index + 1)
    a, b, c, d = matrix
    assert a * d != b * c
    return a * q + b, c * q + d


def canonical(index):
    k = index + 2
    return Fraction(4 * k * k - 1, 3 * k * k)


def code(points):
    return cross_ratio(points[:-1]), cross_ratio(points[1:])


def verify_projectivities():
    matrices = ((1, 0, 0, 1), (2, -11, 3, 1), (0, 1, 1, -2), (1, 3, 0, -1))
    seen = set()
    for n in range(256):
        for matrix in matrices:
            points = [project(i, matrix) for i in range(n, n + 5)]
            for indices, expected in ((points, (canonical(n), canonical(n + 1))),
                                      (list(reversed(points)), (canonical(n + 1), canonical(n)))):
                measured = code(indices)
                assert measured == expected
                seen.add(measured)
    assert project(0, matrices[2])[1] == 0 and len(seen) == 512
    print('256 lower shell indices, 2 traversal directions, 4 projectivities, 512 invariant pairs')


def verify_distance():
    for limit in (0, 1, 8, 32, 64):
        words = [(canonical(n), canonical(n + 1)) for n in range(limit + 1)]
        words += [(b, a) for a, b in words]
        minimum = min(max(abs(a - c), abs(b - d)) for (a, b), (c, d) in combinations(words, 2))
        assert minimum == canonical(limit + 1) - canonical(limit)
        radius = Fraction(2 * limit + 5, 6 * (limit + 2) ** 2 * (limit + 3) ** 2)
        assert minimum == 2 * radius
        print('largest lower shell', limit, 'exact half-gap', radius)


if __name__ == '__main__':
    verify_projectivities()
    verify_distance()
