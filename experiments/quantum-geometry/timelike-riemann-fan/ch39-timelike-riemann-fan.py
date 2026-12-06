"""Certify timelike Riemann reconstruction with rational arithmetic."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import factorial


BIVECTORS = tuple(combinations(range(4), 2))
ENTRIES = tuple(pair for pair in combinations_with_replacement(range(6), 2)
                if pair != (2, 3))
CORNERS = tuple(product((-1, 1), repeat=3))
DESIGN = (
    (0, 7), (1, 6), (2, 5), (3, 4), (0, 3), (1, 2), (0, 5), (3, 6),
    (1, 7), (2, 4), (4, 7), (5, 6), (0, 4), (3, 5), (2, 6), (0, 2),
    (4, 6), (1, 3), (5, 7), (6, 7),
)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def minkowski(left, right):
    return dot(left, right) - 2 * left[0] * right[0]


def probe(first, second):
    v, d = (2, *CORNERS[first]), (2, *CORNERS[second])
    w = tuple(a + b for a, b in zip(v, d))
    assert all(x[0] > 0 and minkowski(x, x) < 0 for x in (v, w, d))
    return v, w, d


def coefficient_row(v, w):
    p = tuple(v[i] * w[j] - v[j] * w[i] for i, j in BIVECTORS)
    coefficients = {(i, j): p[i] * p[j] * (1 if i == j else 2)
                    for i, j in ENTRIES}
    eliminated = 2 * p[2] * p[3]
    coefficients[0, 5] -= eliminated
    coefficients[1, 4] += eliminated
    return tuple(coefficients[pair] for pair in ENTRIES)


def invert(matrix):
    size = len(matrix)
    tableau = [list(map(Fraction, row)) + [Fraction(i == j) for j in range(size)]
               for i, row in enumerate(matrix)]
    determinant = Fraction(1)
    for column in range(size):
        pivot = next(i for i in range(column, size) if tableau[i][column])
        if pivot != column:
            tableau[column], tableau[pivot] = tableau[pivot], tableau[column]
            determinant = -determinant
        scale = tableau[column][column]
        determinant *= scale
        tableau[column] = [value / scale for value in tableau[column]]
        for row in range(size):
            if row != column:
                factor = tableau[row][column]
                tableau[row] = [a - factor * b for a, b in zip(tableau[row], tableau[column])]
    return determinant, tuple(tuple(row[size:]) for row in tableau)


def norm_infinity(matrix):
    return max(sum(map(abs, row)) for row in matrix)


def check_reconstruction(probes, design, inverse):
    independent = tuple(Fraction((-1)**i * (i + 2), i + 1)
                        for i in range(len(ENTRIES)))
    symmetric = dict(zip(ENTRIES, independent))
    symmetric[2, 3] = symmetric[1, 4] - symmetric[0, 5]
    indices = {pair: i for i, pair in enumerate(BIVECTORS)}

    def curvature(i, j, k, l):
        if i == j or k == l:
            return 0
        first = indices[tuple(sorted((i, j)))]
        second = indices[tuple(sorted((k, l)))]
        sign = 1 if (i < j) == (k < l) else -1
        return sign * symmetric[tuple(sorted((first, second)))]

    slots = tuple(product(range(4), repeat=4))
    assert all(curvature(i, j, k, l) + curvature(i, k, l, j) + curvature(i, l, j, k) == 0
               for i, j, k, l in slots)
    sectionals = tuple(
        sum(curvature(i, j, k, l) * v[i] * w[j] * v[k] * w[l]
            for i, j, k, l in slots)
        for v, w, _ in probes
    )
    assert sectionals == tuple(dot(row, independent) for row in design)
    assert tuple(dot(row, sectionals) for row in inverse) == independent

    scale = Fraction(1, 64)
    epsilon = Fraction(1, 10**12)
    worst_row = max(inverse, key=lambda row: sum(map(abs, row)))
    clean_estimates, noisy_estimates = [], []
    for i, ((_, _, d), sectional, weight) in enumerate(zip(probes, sectionals, worst_row)):
        baseline = minkowski(d, d)
        fifth = Fraction(i + 1, 7)
        noise_sign = 1 if weight >= 0 else -1

        def normalized_read(h, error):
            time_squared = -h**2 * baseline + h**4 * (sectional + h * fifth) / 3 + error
            assert time_squared > 0
            return 3 * (time_squared + h**2 * baseline) / h**4

        clean_estimates.append(2 * normalized_read(scale / 2, 0)
                               - normalized_read(scale, 0))
        noisy_estimates.append(2 * normalized_read(scale / 2, noise_sign * epsilon)
                               - normalized_read(scale, -noise_sign * epsilon))
    assert tuple(clean_estimates) == sectionals
    noisy_components = tuple(dot(row, noisy_estimates) for row in inverse)
    error = max(abs(a - b) for a, b in zip(noisy_components, independent))
    assert error == norm_infinity(inverse) * 99 * epsilon / scale**4
    print("Recovered all 20 nonzero components and certified the sharp two-scale noise factor.")


def check_de_sitter():
    v, w, d = probe(0, 7)
    sectional = minkowski(v, v) * minkowski(w, w) - minkowski(v, w)**2
    assert (minkowski(v, v), minkowski(w, w), minkowski(v, w)) == (-1, -16, -8)

    # cosh(tau) = (3 cosh(3h) - cosh(5h)) / 2 in unit de Sitter spacetime.
    coefficients = {order: Fraction(3 * 3**order - 5**order, 2 * factorial(order))
                    for order in (2, 4, 6)}
    # Invert 1 + tau²/2 + (tau²)²/24 + (tau²)³/720 through degree six.
    quadratic = 2 * coefficients[2]
    quartic = 2 * (coefficients[4] - quadratic**2 / 24)
    sextic = 2 * (coefficients[6] - quadratic * quartic / 12 - quadratic**3 / 720)
    assert quadratic == -minkowski(d, d) == 1
    assert quartic == Fraction(sectional, 3) == -16
    assert sextic == -16
    print("Unit de Sitter squared interval starts h² − 16 h⁴ − 16 h⁶.")


def main():
    probes = tuple(probe(*pair) for pair in DESIGN)
    design = tuple(coefficient_row(v, w) for v, w, _ in probes)
    determinant, inverse = invert(design)
    assert determinant == -3 * 2**95
    assert norm_infinity(design) == 160
    assert norm_infinity(inverse) == Fraction(27, 32)
    assert all(dot(row, column) == (i == j)
               for i, row in enumerate(design) for j, column in enumerate(zip(*inverse)))
    print(f"20 probes, det = {determinant}, infinity condition = "
          f"{norm_infinity(design) * norm_infinity(inverse)}.")
    check_reconstruction(probes, design, inverse)
    check_de_sitter()


if __name__ == "__main__":
    main()
