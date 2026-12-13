"""Check the symbolic second-minor coefficient pattern and scalar factors."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial


def determinant_term(sign, i, j, k, l):
    # The linear term is the diagonal symbol d_i times the entry symbol a_kl.
    return [(sign, i, k, l)] if i == j else []


for rows, columns in product(combinations(range(5), 2), repeat=2):
    i, k = rows
    j, l = columns
    actual = sorted(
        determinant_term(1, i, j, k, l) + determinant_term(1, k, l, i, j)
        + determinant_term(-1, i, l, k, j) + determinant_term(-1, k, j, i, l)
    )
    common = set(rows) & set(columns)
    if rows == columns:
        expected = [(1, i, k, k), (1, k, i, i)]
    elif len(common) == 1:
        (h,) = common
        (u,) = set(rows) - common
        (v,) = set(columns) - common
        expected = [((-1)**(rows.index(h) + columns.index(h)), h, u, v)]
    else:
        expected = []
    assert actual == expected

for x in product((0, 1), repeat=5):
    trace = sum(x)
    s = sum(x[2:])
    delta = 2 - x[0] - x[1]
    score = 2 * sum(a * b for a, b in combinations(x, 2)) - 4 * trace + 6
    tail = 2 * sum(a * b for a, b in combinations(x[2:], 2))
    # All polynomials in this equality are multiaffine.
    assert score == tail + 2 * delta * (1 - s) + 2 * (1 - x[0]) * (1 - x[1])
    assert score == (6, 2, 0, 0, 2, 6)[trace]

phases = ((1, 0), (0, 1), (-1, 0), (0, -1))
for k in range(-2, 3):
    assert tuple(map(sum, zip(*(phases[k * j % 4] for j in range(4))))) == (
        4 if k == 0 else 0, 0
    )


def normalized_haar(i, j):
    return Q(15 * 4 * factorial(i) * factorial(j + 3), factorial(i + j + 4))


assert (normalized_haar(2, 0), normalized_haar(0, 2), normalized_haar(1, 1)) == (1, 10, 2)
# Coefficients of (D2, trace, tau, constant) in the quadratic cross term.
assert tuple(2 * q for q in (Q(2, 4), -4 + Q(4, 4), -Q(4, 4), 12)) == (1, -6, -2, 24)
print("100 symbolic minor coefficients, 32 cube vertices, phase frequencies and Haar factors passed.")
