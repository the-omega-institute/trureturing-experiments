"""Replay the depth-three lattice certificate with exact rational elimination."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, lcm

ROOT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
PROBE = (0, 1, 0)


def primitive_sum(left, right):
    edge = tuple(a + b for a, b in zip(left, right))
    common = gcd(*edge)
    return tuple(coordinate // common for coordinate in edge)


def columns(address):
    a, b, c = ROOT
    for digit in address:
        ab, bc, ca = primitive_sum(a, b), primitive_sum(b, c), primitive_sum(c, a)
        a, b, c = ((a, ab, ca), (ab, b, bc), (ca, bc, c), (bc, ca, ab))[digit]
    return a, b, c


def solve(basis, probe):
    """Return the determinant and the unique solution of Bx=probe."""
    rows = [[Fraction(x) for x in row] for row in zip(*basis, probe)]
    determinant = Fraction(1)
    for index in range(3):
        pivot = next(row for row in range(index, 3) if rows[row][index])
        if pivot != index:
            rows[pivot], rows[index] = rows[index], rows[pivot]
            determinant = -determinant
        scale = rows[index][index]
        determinant *= scale
        rows[index] = [value / scale for value in rows[index]]
        for row in range(3):
            if row != index:
                multiple = rows[row][index]
                rows[row] = [x - multiple * y for x, y in zip(rows[row], rows[index])]
    solution = tuple(row[-1] for row in rows)
    assert tuple(sum(a * x for a, x in zip(row, solution)) for row in zip(*basis)) == probe
    assert determinant.denominator == 1
    return int(determinant), solution


def integral(solution):
    return all(x.denominator == 1 for x in solution)


def replay():
    counts = Counter()
    indices = Counter()
    orders = {}
    for address in product(range(4), repeat=3):
        determinant, solution = solve(columns(address), PROBE)
        index = abs(determinant)
        assert index == 2 ** address.count(3)
        order = lcm(*(x.denominator for x in solution))
        assert index % order == 0
        counts[order] += 1
        indices[index] += 1
        orders[address] = order

    for address, functional, order, witness in (
        ((0, 3, 3), lambda v: v[0], 1, (-1, 1, 0)),
        ((3, 3, 0), sum, 4, (-3, 3, -1)),
    ):
        basis = columns(address)
        determinant, solution = solve(basis, PROBE)
        assert abs(determinant) == 4
        assert all(functional(column) % 4 == 0 for column in basis)
        # The functional is surjective mod 4, so its kernel has index 4.
        assert functional(ROOT[0]) == 1
        assert orders[address] == order
        assert tuple(order * x for x in solution) == witness
        for probe in product(range(4), repeat=3):
            assert integral(solve(basis, probe)[1]) == (functional(probe) % 4 == 0)
        print(f"{address}: columns={basis}; det={determinant}; first accepted n={order}; local={witness}")

    assert counts == {1: 39, 2: 17, 4: 7, 8: 1}
    assert indices == {1: 27, 2: 27, 4: 9, 8: 1}
    assert Fraction(counts[1], 64) == Fraction(39, 64)
    assert Fraction(sum(counts[d] for d in (2, 4, 8)), 64) == Fraction(25, 64)
    print(f"v={PROBE}; depth=3; addresses={len(orders)}")
    print("order counts:", sorted(counts.items()))
    print("lattice index counts:", sorted(indices.items()))
    print("equal-address weights:", Fraction(counts[1], 64), Fraction(64 - counts[1], 64))
    return orders


if __name__ == "__main__":
    replay()
