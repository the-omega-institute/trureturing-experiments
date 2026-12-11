"""Exact finite checks for the joint top-four crossing proof."""

from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, prod


def require(label, condition):
    if not condition:
        raise ValueError(label)


def positive(label, margin):
    require(label, margin > 0)


def check_identities():
    for n in range(6):
        defect = (n - 2) * (n - 3)
        require("five-cube defect", defect >= 2 * comb(n, 4) - 4 * comb(n, 5) >= 0)
    for n in range(5):
        require("four-cube defect", (n - 2) * (n - 3) >= 0)
        require("four-cube third product", comb(n, 3) >= n - 2)
    for n in range(4):
        require("three-cube product", comb(n, 3) >= n - 2)

    latitude = Q(1, 6)
    for degree, moment in enumerate((Q(1), Q(1, 5), Q(1, 15))):
        require("Haar quadrature moment", Q(1, 25) + Q(24, 25) * latitude**degree == moment)
    require("constant minor weight", 24 * latitude**4 == Q(1, 54))
    require("linear minor weight", 24 * latitude**3 * (1 - latitude) == Q(5, 54))

    for ones, expected in enumerate(((20, -20, 6), (12, -8, 2), (6, 0, 0),
                                     (2, 4, 0), (0, 4, 2))):
        remaining = 5 - ones
        coefficients = (remaining * (remaining - 1), (2 * ones - 4) * remaining,
                        ones * (ones - 1) - 4 * ones + 6)
        require("reciprocal profile polynomial", coefficients == expected)


def determinant_linear(diagonal, rows, cols, entry):
    """Coefficient of z in a minor with a single perturbation entry z."""
    result = 0
    for permutation in permutations(cols):
        positions = tuple(zip(rows, permutation))
        if entry in positions:
            inversions = sum(a > b for a, b in combinations(permutation, 2))
            result += (-1)**inversions * prod(
                diagonal[i] if i == j else 0 for i, j in positions if (i, j) != entry
            )
    return result


def check_minors():
    top = (0, 1, 2, 3)
    bottom = 4
    selected = {}
    for j in top:
        shared = tuple(i for i in top if i != j)
        with_bottom = shared + (bottom,)
        selected[with_bottom, top] = {(bottom, j): shared}
        selected[top, with_bottom] = {(j, bottom): shared}
    for j in (2, 3):
        principal = tuple(i for i in top if i != j) + (bottom,)
        selected[principal, principal] = {
            (i, i): tuple(other for other in principal if other != i) for i in principal
        }

    require("ten distinct minors", len(selected) == 10)
    # Integer diagonal fixtures exercise the polynomial coefficient identities.
    # Coincident top values and a zero discarded value exercise the degenerate cases.
    for diagonal in ((5, 4, 3, 2, 1), (5, 5, 3, 3, 1), (5, 5, 3, 3, 0)):
        for (rows, cols), monomials in selected.items():
            for entry in product(range(5), repeat=2):
                value = determinant_linear(diagonal, rows, cols, entry)
                expected = prod(diagonal[i] for i in monomials[entry]) if entry in monomials else 0
                coefficient = value if rows == cols else abs(value)
                require("selected minor coefficient", coefficient == expected)
    print("Selected minor identities: 10 minors, distinct and repeated values, zero fifth mode")


def check_cutoff():
    cutoff = Q(7177, 500)
    require("strict improvement target", cutoff < Q(8972, 625))
    A = 3 - cutoff / 5
    budget = Q(50, 3) * A**2
    s, gamma = Q(57, 200), Q(25, 24)
    y_min, y_max = Q(7, 50), Q(83, 200)
    R_min, R_max = Q(17, 100), Q(241, 500)
    b, t2 = Q(1, 25), Q(49, 50)
    k, retention = Q(31, 125), Q(5, 8)
    initial_v, final_v = Q(27, 125), Q(83, 400)
    require("scalar ranges", 0 < A < 3 and 0 < s < Q(1, 2))
    require("reciprocal cap range", 0 < final_v < initial_v <= Q(1, 4))
    positive("crossing lower count margin", 3 - A - A / s - 2)
    positive("crossing upper count margin", 4 - (3 + A * (1 / s - 1)))
    positive("initial reciprocal margin", 6 * initial_v**2 - budget)

    initial_K = 2 - 4 / (2 + 3 / initial_v)
    initial_cs = (2 + initial_K / 54) * s
    initial_y = initial_cs / (2 * gamma)
    initial_slack = budget - initial_cs * (1 - A - s) + gamma * initial_y**2
    require("preliminary square center", y_min < initial_y < y_max)
    positive("lower y exclusion", gamma * (y_min - initial_y)**2 - initial_slack)
    positive("upper y exclusion", gamma * (y_max - initial_y)**2 - initial_slack)
    positive("lower R margin", 1 - A - s - y_max - R_min)
    positive("upper R margin", R_max - budget / initial_cs)
    require("majorant order", 0 < 2 * b < R_min < R_max < 2 * t2 - 1 < 1)
    positive("fifth mode exclusion",
             2 * b * (1 - A - s - initial_y - b) - b**2 / gamma - initial_slack)
    positive("second mode exclusion", 2 * (1 - t2) * (t2 - R_max) - initial_slack)
    positive("fourth versus fifth gap", min(s, R_min - b) - b)
    positive("least off-diagonal weight floor", min(s * R_min, k / 2) - s * b)

    positive("two larger off-diagonal weights", t2**2 * min(s, R_min - b) - k / 2)
    strongest = t2**2 * s
    other = t2**2 * (R_min - b)
    positive("joint principal weight", retention * (strongest + other) - k)
    positive("single-principal comparison", k - retention * strongest)
    squared_error_per_minor = Q(1, 4) + (1 - t2)
    error_penalty = retention / (1 - retention) * 2 * squared_error_per_minor
    require("joint principal error penalty", error_penalty == Q(9, 10))

    positive("final reciprocal margin", 6 * final_v**2 - budget + gamma * y_min**2)
    K = 2 - 4 / (2 + 3 / final_v)
    cs = (2 + K / 54) * s
    rho = 5 * K / 54
    positive("marginal spread absorption", Q(5, 6) - rho * k / 4 * Q(2, 5) / y_min)
    positive("fifth mode absorption", 2 * (R_min - b) - rho * (s + k / 4 + error_penalty))

    switch = 1 - A - s - k / (2 * s)
    require("closed branch coverage", y_min < switch < y_max)
    require("branch agreement", s * (1 - A - s - switch) == k / 2)
    branches = ((y_min, switch, k / 2, 0), (switch, y_max, s * (1 - A - s), s))
    margins = []
    for left, right, term_constant, term_slope in branches:
        vertex = (cs + rho * (k / 4 + term_slope)) / (2 * gamma)
        y = min(right, max(left, vertex))
        lower = (gamma * y**2 + cs * (1 - A - s - y)
                 + rho * (k / 4 * (1 - A - y) + term_constant - term_slope * y))
        margin = lower - budget
        positive("closed-interval minimum excess", margin)
        margins.append(margin)
    print(f"Minimum exact excess: {min(margins)}")
    print(f"PASS: no feasible trace >= {cutoff}")


if __name__ == "__main__":
    check_identities()
    check_minors()
    check_cutoff()
