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
    assert 19 + Q(4, 13) * (coupling - Q(173, 16)) < Q(1771, 100)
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


def check_stronger_budget():
    multiplier = Q(13, 4)
    distinct = ((1, 3), (2, 3), (2, 3), (2, 3), (2, 1))
    coincident = ((1, 1), (2, 3), (2, 3), (2, 3), (2, 3))
    penalties = []
    for pairing in (distinct, coincident):
        upper, lower, squares = [], [], []
        for a, b in pairing:
            gap = min(Q(a+b), max(abs(a-b), multiplier))
            cross_square = (gap**2 - (a-b)**2) / 4
            assert 0 <= cross_square <= a*b
            upper.append((a+b+gap)/2)
            lower.append((a+b-gap)/2)
            squares.append(cross_square)
        assert min(upper) >= max(lower)
        penalties.append(multiplier * sum(upper) - sum(squares))
        if pairing == distinct:
            assert sum(upper) == 19
            assert sorted(upper, reverse=True)[1] == Q(33, 8) > 4
            assert sum(squares) == Q(173, 16)
            # The remaining A and B eigenvalues are 1 and (1,1), then zeros.
            assert sum(a for a, _ in pairing) + 1 == 10
            assert sum(b for _, b in pairing) + 2 == 15
            assert sum(b*b for _, b in pairing) + 2 == 39
    distinct_value, coincident_value = penalties
    assert distinct_value == Q(815, 16) > coincident_value
    assert 19 * multiplier - distinct_value == Q(173, 16)
    print("PASS paired 2-by-2 PSD relaxation at p5=19 and Q5=173/16")


def check_second_eigenvalue_budget():
    multiplier = Q(7, 2)
    distinct = ((1, 3), (2, 3), (2, 3), (2, 3), (2, 1))
    coincident = ((1, 1), (2, 3), (2, 3), (2, 3), (2, 3))

    def score(a, b):
        gap = min(Q(a+b), multiplier)
        return multiplier * (a+b+gap)/2 - (gap**2-(a-b)**2)/4

    vertex_bound = sum(score(a, b) for a, b in distinct)
    assert vertex_bound == Q(223, 4)
    assert sum(score(a, b) for a, b in coincident) == vertex_bound - Q(3, 2)
    # Constants in the concentration and rank-two compression proof.
    cutoff = Q(1, 8)
    spread_bound = cutoff + Q(1, 16)
    assert spread_bound == Q(3, 16) < Q(1, 4)
    assert 1 - spread_bound == Q(13, 16)
    assert spread_bound/(1-spread_bound) == Q(3, 13) < Q(1, 4)
    assert multiplier/2 - Q(3, 2) == Q(1, 4)
    assert multiplier/2 + (Q(3, 2)-3)/2 == 1
    assert multiplier/2 + (Q(5, 2)-2)/2 == 2
    assert Q(1, 2) - 2*spread_bound > 0
    assert Q(3, 2) - spread_bound >= 1
    assert 5 - 4*cutoff > multiplier
    # Young's inequality with coefficient norm squared at most two.
    rank_two_deficit = 2*((5+multiplier)/2 - 4)
    correction = (rank_two_deficit - Q(2, 8))/2
    assert correction == cutoff
    support_constant = vertex_bound - correction
    assert support_constant == Q(445, 8)
    assert 19*multiplier - support_constant == Q(87, 8)

    gaps = (multiplier, multiplier, Q(3), Q(3), Q(3))
    squares, roots = [], []
    for (a, b), gap in zip(distinct, gaps, strict=True):
        cross_square = (gap**2 - (a-b)**2)/4
        assert 0 <= cross_square <= a*b
        upper, lower = (a+b+gap)/2, (a+b-gap)/2
        assert upper+lower == a+b and upper*lower == a*b-cross_square
        assert lower >= 0
        squares.append(cross_square)
        roots.extend((upper, lower))
    assert squares == [Q(33, 16), Q(45, 16), Q(2), Q(2), Q(2)]
    # Uncoupled padding provides the full 10+15 dimensions.
    a_spectrum = sorted([a for a, _ in distinct] + [1] + [0]*4, reverse=True)
    b_spectrum = sorted([b for _, b in distinct] + [1, 1] + [0]*8, reverse=True)
    assert len(a_spectrum) == 10 and len(b_spectrum) == 15
    assert max(a_spectrum) == 2 and max(b_spectrum) == 3
    assert sum(a_spectrum[:5]) == 9 and sum(b_spectrum[:5]) == 13
    assert sum(a_spectrum) == 10 and sum(b_spectrum) == 15
    assert a_spectrum[4] == b_spectrum[4] == 1
    assert sum(a*a for a in a_spectrum) == 18
    assert sum(b*b for b in b_spectrum) == 39
    spectrum = sorted(roots + [1]*3 + [0]*12, reverse=True)
    assert len(spectrum) == 25 and spectrum[-1] >= 0
    assert spectrum[:5] == [Q(17, 4), Q(4), Q(4), Q(15, 4), Q(3)]
    assert sum(spectrum[:5]) == 19 and spectrum[1] == 4
    assert sum(squares) == Q(87, 8)
    assert sum(r*r for r in spectrum) == 57 + 2*sum(squares) == Q(315, 4)
    assert multiplier*sum(spectrum[:5]) - sum(squares) == support_constant
    assert 7 - (4+Q(1, 2))**2/5 == Q(59, 20) < spectrum[4]
    # Check both endpoints of the continuous relaxed perturbation in the article.
    for h in (Q(-1, 4), Q(1, 4)):
        trial_gaps = (multiplier+h, multiplier+h, Q(3), Q(3), Q(3))
        trial_upper = sorted(((a+b+g)/2 for (a, b), g in
                              zip(distinct, trial_gaps, strict=True)), reverse=True)
        trial_lower = [(a+b-g)/2 for (a, b), g in
                       zip(distinct, trial_gaps, strict=True)]
        assert min(trial_lower) >= 0 and min(trial_upper) >= max(1, *trial_lower)
        trial_squares = [(g*g-(a-b)**2)/4 for (a, b), g in
                         zip(distinct, trial_gaps, strict=True)]
        assert all(0 <= q <= a*b for (a, b), q in zip(distinct, trial_squares, strict=True))
        assert trial_upper[1] == 4 and sum(trial_upper) == 19+h
        assert sum(trial_squares) == Q(87, 8) + multiplier*h + h*h/2
        if h < 0:
            assert sum(trial_squares) == Q(321, 32)
            assert Q(87, 8) + Q(13, 4)*h - sum(trial_squares) == Q(1, 32)
    print("PASS shifted support (7/2)*p5-445/8 and capped minimizer at p5=19, Q5=87/8")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    check_table()
    asymmetric_witness(canonical_gram())
    check_stronger_budget()
    check_second_eigenvalue_budget()
    print("PASS conditional budget table and signed octonion attainment at 19")
