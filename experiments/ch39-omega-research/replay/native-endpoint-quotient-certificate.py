#!/usr/bin/env python3
"""Check exact coordinate endpoint-axis recovery for up to seven raw native traces."""

from fractions import Fraction
from functools import cache
from itertools import combinations, product



NATIVE = tuple(tuple(int(j == i) for j in range(4)) for i in range(4))
NATIVE += tuple((1, *signs) for signs in product((-1, 1), repeat=3))


def dot(left, right):
    return sum(a*b for a, b in zip(left, right, strict=True))


@cache
def orthogonal_basis(indices):
    matrix = [list(map(Fraction, NATIVE[i])) for i in indices]
    pivots = []
    for column in range(4):
        active = len(pivots)
        pivot = next((i for i in range(active, len(matrix)) if matrix[i][column]), None)
        if pivot is None:
            continue
        matrix[active], matrix[pivot] = matrix[pivot], matrix[active]
        scale = matrix[active][column]
        matrix[active] = [value / scale for value in matrix[active]]
        for row, values in enumerate(matrix):
            if row != active:
                matrix[row] = [v - values[column]*p for v, p in zip(values, matrix[active], strict=True)]
        pivots.append(column)
    result = []
    for column in range(4):
        if column in pivots:
            continue
        vector = [Fraction(int(i == column)) for i in range(4)]
        for index, pivot in enumerate(pivots):
            vector[pivot] = -matrix[index][column]
        result.append(tuple(vector))
    return tuple(result)


@cache
def plane_functional(indices):
    """Return projection rank and one coordinate functional for rank one."""
    basis = orthogonal_basis(indices)
    p = next((v[:2] for v in basis if any(v[:2])), None)
    if p is None:
        return 0, ()
    if any(p[0]*v[1] - p[1]*v[0] for v in basis):
        return 2, ()
    coordinate = 0 if p[0] else 1
    return 1, tuple(v[coordinate] for v in basis)


@cache
def ambiguous_split(first, second):
    ru, alpha = plane_functional(first)
    rv, beta = plane_functional(second)
    if min(ru, rv) == 0:
        return False
    if max(ru, rv) == 2:
        return True
    us, vs = orthogonal_basis(first), orthogonal_basis(second)
    i0 = next(i for i, value in enumerate(alpha) if value)
    j0 = next(j for j, value in enumerate(beta) if value)
    coefficient = dot(us[i0], vs[j0]) / (alpha[i0] * beta[j0])
    return (
        coefficient == 0
        or any(dot(u, v) != coefficient*alpha[i]*beta[j]
               for i, u in enumerate(us) for j, v in enumerate(vs))
    )


def injective_on_quotient(indices):
    head, *tail = indices
    for size in range(len(indices)):
        for rest in combinations(tail, size):
            first = (head, *rest)
            second = tuple(value for value in indices if value not in first)
            if ambiguous_split(first, second):
                return False
    return True


def expected_sets():
    half_groups = []
    for sign in (-1, 1):
        half_groups.append(tuple(i for i in range(4, 12) if NATIVE[i][1] == sign))
        half_groups.append(tuple(i for i in range(4, 12) if NATIVE[i][2] * NATIVE[i][3] == sign))
    six = {(0, 1, *half_group) for half_group in half_groups}
    seven = {
        tuple(sorted((*refs, extra)))
        for refs in six for extra in range(12) if extra not in refs
    }
    seven.update(
        (axial, 2, 3, *half_group)
        for axial in (0, 1) for half_group in half_groups
    )
    return {6: six, 7: seven}


def replay():
    expected = expected_sets()
    for count in range(1, 8):
        successful = {
            indices for indices in combinations(range(12), count)
            if injective_on_quotient(indices)
        }
        assert successful == expected.get(count, set()), (count, sorted(successful))
        print(count, "native references:", len(successful), "successful sets")
    assert tuple(map(len, expected.values())) == (4, 32)


if __name__ == "__main__":
    replay()
