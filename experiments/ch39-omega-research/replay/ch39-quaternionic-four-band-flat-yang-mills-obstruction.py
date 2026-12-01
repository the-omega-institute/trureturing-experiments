"""Replay the BPST stress identity and Wilson witnesses with exact arithmetic."""

from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod


AXES = range(4)
PAIRS = tuple(combinations(AXES, 2))
# Twice the curvature components in an oriented round orthonormal coframe.
ASD = (((0, 1, 1), (2, 3, -1)),
       ((0, 2, 1), (1, 3, 1)),
       ((0, 3, 1), (1, 2, -1)))


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def gram(columns):
    return tuple(tuple(dot(left, right) for right in columns) for left in columns)


def stress_from_gram(metric):
    """Return 4T in the source orthonormal frame, with the round BPST scale."""
    trace = sum(metric[i][i] for i in AXES)
    pair_sum = sum(metric[i][i] * metric[j][j] - metric[i][j] ** 2 for i, j in PAIRS)
    return tuple(tuple(trace * metric[i][j] - dot(metric[i], metric[j])
                       - (Fraction(pair_sum, 2) if i == j else 0)
                       for j in AXES) for i in AXES)


def stress_from_pullback(columns):
    def twice_curvature(i, j):
        left, right = columns[i], columns[j]
        return tuple(sum(sign * (left[a] * right[b] - left[b] * right[a])
                         for a, b, sign in component) for component in ASD)

    curvature = tuple(tuple(twice_curvature(i, j) for j in AXES) for i in AXES)
    pair_sum = sum(dot(curvature[i][j], curvature[i][j]) for i, j in PAIRS)
    return tuple(tuple(sum(dot(curvature[i][k], curvature[j][k]) for k in AXES)
                       - (Fraction(pair_sum, 2) if i == j else 0)
                       for j in AXES) for i in AXES)


def wilson_jet(sine, cosine):
    d = (*sine, 1 + sum(cosine))
    derivatives = tuple(tuple(cosine[i] if j == i else 0 for j in AXES) + (-sine[i],)
                        for i in AXES)
    return d, derivatives


def wilson_gram(d, derivatives):
    norm_sq = dot(d, d)
    projection = tuple(dot(d, column) for column in derivatives)
    unnormalized = gram(derivatives)
    return tuple(tuple(Fraction(unnormalized[i][j], norm_sq)
                       - Fraction(projection[i] * projection[j], norm_sq**2)
                       for j in AXES) for i in AXES)


def determinant(matrix):
    size = len(matrix)
    terms = []
    for order in permutations(range(size)):
        inversions = sum(order[i] > order[j] for i, j in combinations(range(size), 2))
        terms.append((-1)**inversions * prod(matrix[i][j] for i, j in enumerate(order)))
    return sum(terms)


def format_tuple(values):
    return "(" + ",".join(map(str, values)) + ")"


def main():
    # Include both orientations, every rank, and a nondiagonal derivative.
    zero = (0, 0, 0, 0)
    for scales in product((-2, 0, 1, 2), repeat=4):
        columns = tuple(tuple(scales[i] if j == i else 0 for j in AXES) for i in AXES)
        stress = stress_from_pullback(columns)
        assert stress == stress_from_gram(gram(columns))
        rank = sum(value != 0 for value in scales)
        equal_lengths = len({value**2 for value in scales}) == 1
        assert all(row == zero for row in stress) == (rank <= 1 or equal_lengths)
    shear = ((1, 1, 0, 0), (0, 1, 2, 0), (0, 0, 1, -1), (1, 0, 1, 1))
    reflected = tuple((-col[0], *col[1:]) for col in shear)
    assert determinant(shear) == -determinant(reflected) != 0
    assert stress_from_pullback(shear) == stress_from_pullback(reflected) == stress_from_gram(gram(shear))
    print("BPST exact stress checks: 256 signed diagonal inputs and two reflected shear inputs")

    degree = {"north": 0, "south": 0}
    print("Wilson poles: pi_count multiplicity mass rank local_sign 4T_diagonal")
    for count in range(5):
        corners = [corner for corner in product((1, -1), repeat=4) if corner.count(-1) == count]
        mass = 5 - 2 * count
        signs = set()
        for cosine in corners:
            d, derivatives = wilson_jet(zero, cosine)
            metric = wilson_gram(d, derivatives)
            assert determinant(metric) == Fraction(1, mass**8)
            assert all(row == zero for row in stress_from_gram(metric))
            numerator = determinant((*derivatives, d))
            assert numerator == mass * prod(cosine)
            sign = 1 if numerator > 0 else -1
            signs.add(sign)
            degree["north" if mass > 0 else "south"] += sign
        assert signs == {(1 if mass > 0 else -1) * (-1)**count}
        print(count, len(corners), mass, 4, f"{signs.pop():+d}", format_tuple(zero))
    assert degree == {"north": 3, "south": 3}
    print(f"Wilson degree: north={degree['north']:+d} south={degree['south']:+d}")

    print("Wilson off poles: quarter_turn_count rank Jacobian_numerator 4T_eigenvalues")
    expected_stress = (
        (Fraction(-24, 4913),) + (Fraction(8, 4913),) * 3,
        (Fraction(-19, 2662), Fraction(-3, 2662)) + (Fraction(11, 2662),) * 2,
        (Fraction(9, 686),) * 2 + (Fraction(-9, 686),) * 2,
        zero,
    )
    for count, expected_rank, expected_numerator, expected in zip(
            range(1, 5), (4, 3, 2, 1), (1, 0, 0, 0), expected_stress):
        sine = (1,) * count + (0,) * (4 - count)
        cosine = tuple(1 - value for value in sine)
        d, derivatives = wilson_jet(sine, cosine)
        metric = wilson_gram(d, derivatives)
        scale = count + (5 - count)**2
        # The leading block is constant. Its all-ones eigenvector gives the
        # only nonzero eigenvalue of that block.
        eigenvalues = (Fraction(count**2, scale**2),) + (0,) * (count - 1)
        eigenvalues += (Fraction(1, scale),) * (4 - count)
        assert all(metric[i][j] == (Fraction(count, scale**2) if i < count and j < count
                                    else Fraction(i == j, scale)) for i in AXES for j in AXES)
        rank = sum(value != 0 for value in eigenvalues)
        numerator = prod(cosine) + sum(prod(cosine[j] for j in AXES if i != j) for i in AXES)
        assert numerator == determinant((*derivatives, d))
        stress = stress_from_gram(metric)
        stress_eigenvalues = (sum(stress[0][:count]),) + (stress[0][0] - stress[0][1],) * (count - 1)
        stress_eigenvalues += tuple(stress[i][i] for i in range(count, 4))
        assert (rank, numerator) == (expected_rank, expected_numerator)
        assert sorted(stress_eigenvalues) == sorted(expected)
        print(count, rank, numerator, format_tuple(sorted(stress_eigenvalues)))


if __name__ == "__main__":
    main()
