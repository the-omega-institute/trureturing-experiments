"""Exact line stabilizers and independent scalar Hessian readings on ten circles."""

from collections import Counter
from itertools import combinations, combinations_with_replacement

from sympy import ZZ
from sympy.polys.matrices import DomainMatrix


def main():
    # First four coordinates on the zero-sum hyperplane form an integral chart.
    directions = [
        [2 - 5 * int(i in pair) for i in range(4)]
        for pair in combinations(range(5), 2)
    ]
    blocks = []
    for w in directions:
        # (Aw)_j w_0 = (Aw)_0 w_j. Here w_0 is always nonzero.
        blocks.append([
            [(w[0] * int(i == j) - w[j] * int(i == 0)) * w[k]
             for i in range(4) for k in range(4)]
            for j in range(1, 4)
        ])

    for size, expected in [(5, {1: 102, 2: 150}), (6, {1: 210})]:
        dimensions = Counter()
        for subset in combinations(blocks, size):
            matrix = DomainMatrix.from_list([row for block in subset for row in block], ZZ)
            dimensions[16 - matrix.rank()] += 1
        assert dimensions == expected
        print(size, "lines, stabilizer dimensions and counts:", dict(dimensions))

    monomials = list(combinations_with_replacement(range(4), 2))
    evaluations = DomainMatrix.from_list(
        [[w[i] * w[j] for i, j in monomials] for w in directions], ZZ
    )
    assert abs(evaluations.det()) == 91552734375
    print("absolute determinant of ten directional quadratic readings:", abs(evaluations.det()))


if __name__ == "__main__":
    main()
