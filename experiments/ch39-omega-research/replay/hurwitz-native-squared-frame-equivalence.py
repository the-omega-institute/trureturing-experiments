"""Verify the four shape classes of three-entry placements."""

from fractions import Fraction
from itertools import combinations, permutations, product


def squared_rotation(q):
    w, x, y, z = q
    norm_squared = sum(value**2 for value in q)
    numerators = (
        (w*w+x*x-y*y-z*z, 2*(x*y-w*z), 2*(x*z+w*y)),
        (2*(x*y+w*z), w*w-x*x+y*y-z*z, 2*(y*z-w*x)),
        (2*(x*z-w*y), 2*(y*z+w*x), w*w-x*x-y*y+z*z),
    )
    return tuple(tuple(Fraction(value**2, norm_squared**2) for value in row)
                 for row in numerators)


def cyclic_signature(matrix):
    return min(tuple(matrix[(i+a) % 3][(j+b) % 3] for i, j in product(range(3), repeat=2))
               for a, b in product(range(3), repeat=2))


def shape(positions):
    orders = tuple(permutations(range(3)))
    return min(tuple(sorted((r[i], c[j]) if not transpose else (c[j], r[i])
                            for i, j in positions))
               for r, c, transpose in product(orders, orders, (False, True)))


def main():
    examples = {
        ((0, 0), (0, 1), (0, 2)): ((2, 2, 2, 2), (2, 1, 2, 1)),
        ((0, 0), (0, 1), (1, 0)): ((2, 2, 0, 0), (2, 1, 0, 0)),
        ((0, 0), (0, 1), (1, 2)): ((2, 2, 2, 2), (2, 1, 2, 1)),
        ((0, 0), (1, 1), (2, 2)): ((2, 2, 2, 1), (2, 2, 2, -1)),
    }
    placements = combinations(product(range(3), repeat=2), 3)
    assert {shape(positions) for positions in placements} == set(examples)
    for positions, pair in examples.items():
        minus, plus = map(squared_rotation, pair)
        assert all(minus[i][j] == plus[i][j] for i, j in positions)
        assert cyclic_signature(minus) != cyclic_signature(plus)
    print("All 84 placements lie in four classes, each with an exact failure witness.")


if __name__ == "__main__":
    main()
