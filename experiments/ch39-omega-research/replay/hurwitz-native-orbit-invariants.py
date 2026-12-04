"""Check the two reflection signs and the explicit basic-invariant Jacobian."""

from fractions import Fraction
from itertools import combinations, product
from math import prod

from sympy import Matrix, Rational, Symbol, cancel


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def positive_root(root):
    return next(value for value in root if value) > 0


def reflection(root, q):
    scale = 2 * Fraction(dot(root, q), dot(root, root))
    return tuple(value - scale * direction for value, direction in zip(q, root))


def main():
    indices = range(4)
    units = [tuple(sign * int(i == j) for i in indices)
             for j, sign in product(indices, (-1, 1))]
    units += [tuple(Fraction(sign, 2) for sign in signs) for signs in product((-1, 1), repeat=4)]
    long = [tuple(a if k == i else b if k == j else 0 for k in indices)
            for i, j in combinations(indices, 2) for a, b in product((-1, 1), repeat=2)]
    point = (1, 2, 3, 5)
    positive = [[r for r in roots if positive_root(r)] for roots in (units, long)]
    values = [prod(dot(r, point) for r in family) for family in positive]
    assert all(values)
    for kind, roots in enumerate(positive):
        for root in roots:
            image = reflection(root, point)
            for other, family in enumerate(positive):
                assert prod(dot(r, image) for r in family) == (-1 if kind == other else 1) * values[other]
    degrees = (2, 6, 8, 12)
    jacobian = Matrix([[degree * sum(r[j] * dot(r, point) ** (degree - 1) for r in units)
                        for j in indices] for degree in degrees])
    assert jacobian.det() == 329986597248000000
    assert jacobian.det() == -55987200 * values[0] * values[1]

    t = Symbol("t")
    counts = {1: 1, -1: 1, 0: 6, Rational(1, 2): 8, Rational(-1, 2): 8}
    series = sum(counts[a] * counts[b] /
                 (1 - 4*a*b*t + (4*a*a + 4*b*b - 2)*t**2 - 4*a*b*t**3 + t**4)
                 for a, b in product(counts, repeat=2)) / 576
    assert cancel(series * prod(1 - t**degree for degree in degrees) - (1 + t**12)**2) == 0
    print("24 reflection signs, basic-invariant Jacobian and Molien series agree.")


if __name__ == "__main__":
    main()
