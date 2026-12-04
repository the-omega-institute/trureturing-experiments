"""Check rational lower and upper bounds for the three labeled axis channels.

Run with Python 3.9+ and the companion three-axis-comb-witness.json.
All positivity tests use exact fraction-free elimination.
"""
import itertools
import json
from fractions import Fraction
from math import lcm
from pathlib import Path


def identity(size):
    return [[Fraction(i == j) for j in range(size)] for i in range(size)]


def combine(left, right, factor=1):
    return [[a + factor * b for a, b in zip(row, other)]
            for row, other in zip(left, right)]


def multiply(matrix, scalar):
    return [[scalar * value for value in row] for row in matrix]


def identity_tensor(matrix):
    n = len(matrix)
    return [[matrix[i % n][j % n] if i // n == j // n else Fraction(0)
             for j in range(2 * n)] for i in range(2 * n)]


def trace_first(matrix):
    n = len(matrix) // 2
    return [[matrix[i][j] + matrix[i + n][j + n] for j in range(n)]
            for i in range(n)]


def positive_definite(matrix):
    """Successive Bareiss pivots are the leading principal determinants."""
    n = len(matrix)
    denominator = lcm(*(x.denominator for row in matrix for x in row))
    data = [[int(x * denominator) for x in row] for row in matrix]
    previous = 1
    for k in range(n):
        pivot = data[k][k]
        if pivot <= 0:
            raise ValueError(f"nonpositive leading minor of size {k + 1}")
        for i in range(k + 1, n):
            for j in range(i, n):
                numerator = data[i][j] * pivot - data[i][k] * data[k][j]
                value, remainder = divmod(numerator, previous)
                if remainder:
                    raise ArithmeticError("inexact Bareiss division")
                data[i][j] = data[j][i] = value
        previous = pivot


def pairings(indices):
    if not indices:
        yield ()
        return
    first, *others = indices
    for partner in others:
        remaining = [index for index in others if index != partner]
        for pairs in pairings(remaining):
            yield ((first, partner),) + pairs


def axis_contrast():
    """Six real vector indices ordered a,a,b,b,c,c."""
    pair_lists = list(pairings(range(6)))
    weights = {3: Fraction(16, 2835), 1: Fraction(-4, 945), 0: Fraction(1, 315)}
    coefficients = [weights[sum(i // 2 == j // 2 for i, j in pairs)]
                    for pairs in pair_lists]
    moments = {}
    for indices in itertools.product(range(3), repeat=6):
        moments[indices] = sum(weight for pairs, weight in zip(pair_lists, coefficients)
                               if all(indices[i] == indices[j] for i, j in pairs))
    # Each full contraction is 1 versus 1, an identical squared dot,
    # or B_plus - B_minus. Haar averaging preserves these contractions.
    for pairs in pair_lists:
        contraction = sum(value for indices, value in moments.items()
                          if all(indices[i] == indices[j] for i, j in pairs))
        expected = Fraction(2, 27) if all(i // 2 != j // 2 for i, j in pairs) else 0
        if contraction != expected:
            raise ValueError("inconsistent sixth-order moment")
    return moments


def choi_contrast():
    moments = axis_contrast()
    # Row-major vectorized Pauli matrices. Each (axis, e) entry stands for i**e.
    pauli_rows = (((2, 0),), ((0, 0), (1, 3)), ((0, 0), (1, 1)), ((2, 2),))
    rows = []
    for first, second, third in itertools.product(pauli_rows, repeat=3):
        entries = []
        for (a, i), (b, j), (c, k) in itertools.product(first, second, third):
            entries.append((a, b, c, (i + j + k) % 4))
        rows.append(entries)
    matrix = []
    for left in rows:
        output = []
        for right in rows:
            phases = [Fraction(0) for _ in range(4)]
            for a, b, c, i in left:
                for x, y, z, j in right:
                    phases[(i - j) % 4] += moments[a, x, b, y, c, z]
            if phases[1] != phases[3]:
                raise ValueError("unexpected imaginary Choi entry")
            output.append(Fraction(27, 64) * (phases[0] - phases[2]))
        matrix.append(output)
    return matrix


def read_witness():
    path = Path(__file__).with_name("three-axis-comb-witness.json")
    data = json.loads(path.read_text(encoding="utf-8"))
    sizes = [64, 32, 8, 2, 64, 16, 4]
    if data["sizes"] != sizes or len(data["blocks"]) != len(sizes):
        raise ValueError("bad witness dimensions")
    denominator = data["den"]
    matrices = []
    for size, packed in zip(sizes, data["blocks"]):
        if len(packed) != size * (size + 1) // 2:
            raise ValueError("bad upper triangle")
        matrix = identity(size)
        values = iter(packed)
        for i in range(size):
            for j in range(i, size):
                matrix[i][j] = matrix[j][i] = Fraction(next(values), denominator)
        matrices.append(matrix)
    return matrices, Fraction(data["dual_scalar"], denominator)


def correct_trace(matrix, predecessor):
    residue = combine(identity_tensor(predecessor), trace_first(matrix), -1)
    return combine(matrix, identity_tensor(residue), Fraction(1, 2))


def main():
    matrices, dual_bound = read_witness()
    effect, raw_s2, raw_s1, raw_s0, dual_y, dual_z, dual_w = matrices
    correction = (1 - sum(raw_s0[i][i] for i in range(2))) / 2
    s0 = combine(raw_s0, identity(2), correction)
    s1 = correct_trace(raw_s1, s0)
    s2 = correct_trace(raw_s2, s1)
    complement = combine(identity_tensor(s2), effect, -1)
    contrast = choi_contrast()
    for matrix in (s0, s1, s2, effect, complement, dual_y,
                   combine(dual_y, contrast, -1),
                   combine(identity_tensor(dual_z), trace_first(dual_y), -1),
                   combine(identity_tensor(dual_w), trace_first(dual_z), -1),
                   combine(multiply(identity(2), dual_bound), trace_first(dual_w), -1)):
        positive_definite(matrix)
    click_difference = sum(x * y for row, other in zip(effect, contrast)
                           for x, y in zip(row, other))
    lower = (1 + click_difference) / 2
    upper = (1 + dual_bound) / 2
    if (lower, upper) != (Fraction(112682188401179, 210000000000000),
                          Fraction(214632771581, 400000000000)):
        raise ValueError("unexpected certified interval")
    print(f"{lower} <= optimal success <= {upper}")


if __name__ == "__main__":
    main()
