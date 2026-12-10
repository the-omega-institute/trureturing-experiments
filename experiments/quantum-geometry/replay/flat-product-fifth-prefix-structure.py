"""Exact replay of the conditional fifth spectral prefix bounds."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


D = 5
CELLS = tuple(product(range(D), repeat=2))
N = len(CELLS)
PRIME = 1009
TABLE = run_path(str(Path(__file__).with_name("flat-product-fixed-herald-singlet.py")))["OCTONION_TABLE"]


def identity(size):
    return [[int(i == j) for j in range(size)] for i in range(size)]


def transpose(matrix):
    return list(zip(*matrix, strict=True))


def multiply(left, right):
    return [[sum(a * b for a, b in zip(row, column, strict=True)) for column in transpose(right)]
            for row in left]


def mod_rank(matrix):
    rows = [[int(Q(entry).numerator * pow(Q(entry).denominator, -1, PRIME)) % PRIME
             for entry in row] for row in matrix]
    rank = 0
    for column in range(len(rows[0])):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inverse = pow(rows[rank][column], -1, PRIME)
        basis = [inverse * value % PRIME for value in rows[rank]]
        for row in rows[rank + 1:]:
            factor = row[column]
            if factor:
                row[column:] = [(a - factor * b) % PRIME for a, b in zip(row[column:], basis[column:], strict=True)]
        rank += 1
    return rank


def canonical_gram():
    labels = [TABLE[i][j] for i, j in CELLS]
    sizes = sorted(Counter(map(abs, labels)).values(), reverse=True)
    assert sizes == [5, 4, 4, 4, 2, 2, 2, 2] and sum(sizes[:5]) == 19
    matrix = [[(1 if a == b else -1) if abs(a) == abs(b) else 0 for b in labels] for a in labels]
    for bit, smaller_dimension in ((1, 2), (2, 1)):
        signs = [(-1) ** ((i ^ j) >> bit & 1) for i, j in CELLS]
        assert sum(bool(i >> bit & 1) for i in range(D)) == smaller_dimension
        assert all(matrix[a][b] * (signs[a] - signs[b]) == 0 for a, b in product(range(N), repeat=2))
    return matrix


def check_table():
    excess = {
        (1, 1, 0): 1, (4, 4, 2): 8, (1, 4, 1): 0, (4, 1, 1): 0,
        (1, 2, 0): 2, (4, 3, 3): 0, (1, 3, 1): 0, (4, 2, 2): 0,
        (2, 2, 0): 4, (3, 3, 2): 1, (2, 3, 1): 2, (3, 2, 1): 2,
    }
    for a, b, even, odd, expected in (
        (1, 1, (0, 2), (1, 1), 19),
        (1, 2, (0, 3), (1, 2), 17),
        (2, 2, (0, 2), (1, 1), 19),
    ):
        assert sum(even) == sum(odd)
        budget = (excess[a, b, even[0]] + excess[D - a, D - b, even[1]]
                  + excess[a, D - b, odd[0]] + excess[D - a, b, odd[1]])
        assert 5 * sum(even) + budget == expected
    for margin, energy in ((4, Q(36, 5)), (1, Q(6, 5))):
        assert 1 + 4 * energy / 5 == (1 + Q(2 * margin, 5))**2


def asymmetric_witness(anchor):
    axis = [Q(1)] + [Q(i, 1000) for i in range(1, D)]
    norm_squared = sum(entry**2 for entry in axis)
    rotation = [[(int(i == j) - 2 * x * y / norm_squared) * (-1)**(j == 0)
                 for j, y in enumerate(axis)] for i, x in enumerate(axis)]
    assert multiply(transpose(rotation), rotation) == identity(D)
    angles = [Q(j, 10) for j in range(D)]
    vectors = [((1 - t*t)/(1 + t*t), 2*t/(1 + t*t)) for t in angles]
    assert all(x*x + y*y == 1 for x, y in vectors)
    overlaps = multiply(vectors, transpose(vectors))
    transport = [[int(i == k) * rotation[j][ell] for k, ell in CELLS] for i, j in CELLS]
    rotated = multiply(multiply(transpose(transport), anchor), transport)
    matrix = [[Q(a == b, 3) + Q(2, 3) * rotated[a][b] * overlaps[j][ell]
               for b, (_, ell) in enumerate(CELLS)] for a, (_, j) in enumerate(CELLS)]
    for (i, j), (k, ell) in product(CELLS, repeat=2):
        assert matrix[D*i + j][D*k + ell] + matrix[D*i + ell][D*k + j] == 2 * ((i, j) == (k, ell))
    coupling = sum(matrix[D*i + j][D*k + ell]**2
                   for i, j, k, ell in product((3, 4), range(D), (0, 1, 2), range(D)))
    assert Q(329, 50) < coupling < Q(659, 100) < Q(36, 5)
    diagonal_sign = [(1 if TABLE[i][i] > 0 else -1) if i == j else 0 for i, j in CELLS]
    assert sum(diagonal_sign[a] * matrix[a][b] * diagonal_sign[b]
               for a, b in product(range(N), repeat=2)) > 2 * sum(x*x for x in diagonal_sign)

    square = multiply(matrix, matrix)
    left = [[sum(square[D*i + j][D*k + j] for j in range(D)) for k in range(D)] for i in range(D)]
    right = [[sum(square[D*i + j][D*i + ell] for i in range(D)) for ell in range(D)] for j in range(D)]

    def powers(marginal):
        result = [identity(D)]
        for _ in range(4):
            result.append(multiply(result[-1], marginal))
        return result

    def flatten(matrix):
        return [entry for row in matrix for entry in row]

    left_powers, right_powers = powers(left), powers(right)
    assert mod_rank([flatten(power) for power in left_powers]) == D
    assert mod_rank([flatten(power) for power in right_powers]) == D
    commutators = []
    for a, b in product(left_powers, right_powers):
        tensor = [[a[i][k] * b[j][ell] for k, ell in CELLS] for i, j in CELLS]
        cross_left = flatten(multiply(tensor, matrix))
        cross_right = flatten(multiply(matrix, tensor))
        commutators.append([left - right for left, right in zip(cross_left, cross_right, strict=True)])
    assert mod_rank(transpose(commutators)) == N - 1
    print("PASS exact-flat NPT witness, coupling in (329/50,659/100), modular ranks (5,5,24)")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    check_table()
    asymmetric_witness(canonical_gram())
    print("PASS conditional budget table and signed octonion attainment at 19")
