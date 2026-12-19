"""Replay eight singlet branches and a complete separable failure effect."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt
from collections import Counter
from pathlib import Path
from runpy import run_path

HERALD = run_path(str(Path(__file__).with_name("flat-product-fixed-herald-singlet.py")))
OCTONION_TABLE = HERALD["OCTONION_TABLE"]
filtered_gram = HERALD["filtered_gram"]

ZERO = (0, 0)
ONE = (1, 0)
I = (0, 1)


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def scale(q, x):
    return (q * x[0], q * x[1])


def conj(x):
    return (x[0], -x[1])


def mul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def dot(x, y):
    return (sum(a*c + b*d for (a, b), (c, d) in zip(x, y)),
            sum(a*d - b*c for (a, b), (c, d) in zip(x, y)))


def gram(columns):
    return [[dot(x, y) for y in columns] for x in columns]


def kron(a, b):
    return [[mul(a[i][k], b[j][l])
             for k, l in product(range(len(a)), range(len(b)))]
            for i, j in product(range(len(a)), range(len(b)))]


def check_fixture():
    table = OCTONION_TABLE
    labels = list(sum(table, ()))
    mult = [sum(abs(label) == k for label in labels) for k in range(1, 9)]
    assert sorted(mult, reverse=True) == [5, 4, 4, 4, 2, 2, 2, 2]
    assert sum(m*m for m in mult) == 89
    cells = list(product(range(5), repeat=2))

    def entry(i, j, k, l):
        a, b = table[i][j], table[k][l]
        return (1 if a == b else -1) if abs(a) == abs(b) else 0

    for (i, j), (k, l) in product(cells, repeat=2):
        assert entry(i, j, k, l) + entry(i, l, k, j) == 2 * ((i, j) == (k, l))
    assert all(abs(table[i][j]) <= 4 for i, j in product(range(4), repeat=2))
    assert all(table[i][4] == i + 5 for i in range(4))
    assert tuple(table[4]) == (5, -6, -7, -8, -1)
    negative_mass = sum(max(multiplicity - 2, 0) for multiplicity in mult)
    assert Q(2 * negative_mass, 25) == Q(18, 25)
    print("PASS trace 25, purity numerator 89, 625 parity entries, negativity bound 18/25")


def octonion_conjugate(x):
    return [x[0], *(scale(-1, z) for z in x[1:])]


def branch_gram(alice, bob):
    """Raw output Gram from columns with common denominator sqrt(2)."""
    matrices = []
    for columns in (alice, bob):
        rows = list(zip(*columns, strict=True))
        for part in (0, 1):
            matrices.append([tuple(entry[part] for entry in row) for row in rows])
    return [[scale(Q(1, 4), value) for value in row] for row in filtered_gram(*matrices)]


def trace(matrix):
    return sum(matrix[i][i][0] for i in range(len(matrix)))


def local_effect(columns):
    rows = [list(map(conj, row)) for row in zip(*columns)]
    return [[scale(Q(1, 2), v) for v in row] for row in gram(rows)]


def hermitian_pd(matrix):
    """Exact Schur elimination of an asserted Hermitian positive matrix."""
    a = [row[:] for row in matrix]
    n = len(a)
    pivots = []
    for k in range(n):
        pivot, imag = a[k][k]
        assert imag == 0 and pivot > 0, (k, a[k][k])
        pivots.append(pivot)
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = add(a[i][j], scale(-1 / pivot, mul(a[i][k], a[k][j])))
    return pivots


def check_quantitative_upper():
    e_coefficient, skew_coefficient = Q(156, 25), Q(8, 3)
    assert 49 - e_coefficient**2 - skew_coefficient**2 == Q(16601, 5625) > 0
    assert (Q(36, 35)**2 + 1) * Q(1, 6)**2 < Q(1, 4)**2
    assert Q(2, 25) / 49 == Q(2, 1225)

    h00, h01, h11 = Q(2, 25), Q(1, 25), Q(1, 50) - Q(2, 1225)
    trace = h00 + h11
    determinant = h00 * h11 - h01**2
    assert (trace, determinant) == (Q(241, 2450), -Q(4, 30625))
    assert trace**2 - 4 * determinant == Q(61217, 2450**2)
    assert 151**2 + 4*49*196 == 61217

    scale_root = 10**15
    root_lo = Q(247420694364881289, scale_root)
    root_hi = root_lo + Q(1, scale_root)
    assert root_lo**2 < 61217 < root_hi**2
    xi_lo, xi_hi = (root_lo-151)/98, (root_hi-151)/98
    assert Q(49, 50) < xi_lo < xi_hi < 1
    assert 2*(1+xi_lo)**2 > 4 + xi_hi**2

    eta = Q(3, 100)
    assert Q(2, 25) - 2*eta == Q(1, 50)

    def shifted_block(xi):
        norm = 4 + xi**2
        return (h00 - 8*eta/norm, h01 - 4*eta*xi/norm,
                h11 - eta*(1 + 2*xi**2/norm))

    a_lo, b_hi, c_hi = shifted_block(xi_lo)
    a_hi, b_lo, c_lo = shifted_block(xi_hi)
    assert 0 < a_lo < a_hi and 0 < b_lo < b_hi and c_lo < c_hi < 0
    discriminant_lo = (a_lo-c_hi)**2 + 4*b_lo**2
    discriminant_hi = (a_hi-c_lo)**2 + 4*b_hi**2
    lower_index = isqrt(int(discriminant_lo * scale_root**2))
    upper_index = isqrt(int(discriminant_hi * scale_root**2)) + 1
    low_root, high_root = Q(lower_index, scale_root), Q(upper_index, scale_root)
    assert low_root**2 <= discriminant_lo < discriminant_hi < high_root**2
    ceiling_lo = Q(12, 25) + 4*eta + a_lo + c_lo + low_root
    ceiling_hi = Q(12, 25) + 4*eta + a_hi + c_hi + high_root
    assert Q(672249354181, 10**12) < ceiling_lo < ceiling_hi < Q(672249354182, 10**12)
    print("PASS exact root brackets and complete SEP ceiling 672249354182/10^12")


def weight_four_plane(effect):
    return sum(effect[5*i+j][5*i+j][0] for i, j in product(range(4), repeat=2))


def weight_symmetric_one_fifth(effect):
    return sum((effect[5*i+4][5*i+4][0] + effect[20+i][20+i][0]
                + 2*effect[5*i+4][20+i][0]) / 2 for i in range(4))


def check_rank_two_leakage():
    cells = tuple(product(range(5), repeat=2))
    bob_signs = (1, -1, -1, -1, -1)
    rows = [
        {(i, j): bob_signs[j] * (int(OCTONION_TABLE[i][j] == k) - int(OCTONION_TABLE[i][j] == -k))
         for i, j in cells}
        for k in range(1, 9)
    ]

    def inner(left, right):
        return sum(left[cell] * right[cell] for cell in cells)

    assert all(rows[0][i, j] == (i == j) for i, j in cells)
    assert all(row[i, j] == -row[j, i] for row in rows[1:] for i, j in cells)
    assert all(not row[i, j] for row in rows[1:4] for i, j in cells if 4 in (i, j))
    assert all(not row[i, j] for row in rows[4:] for i, j in cells if (i < 4) == (j < 4))
    multiplicities = [inner(row, row) for row in rows]
    assert multiplicities == [5, 4, 4, 4, 2, 2, 2, 2]
    assert all(inner(left, right) == 0
               for i, left in enumerate(rows) for right in rows[i + 1:])

    four_plane = {(i, j): int(i == j and i < 4) for i, j in cells}
    for first, second in product(range(1, 4), repeat=2):
        assert all(sum(rows[first][i, k] * rows[second][k, j]
                       + rows[second][i, k] * rows[first][k, j] for k in range(5))
                   == -2 * int(first == second) * four_plane[i, j] for i, j in cells)
    # H + iJ has rank two by the idempotent relation and trace. Its symmetric
    # component attains the leakage bound q/4.
    leakage = {cell: four_plane[cell] - Q(4, 5) * rows[0][cell] for cell in cells}
    assert all(inner(leakage, row) == 0 for row in rows)
    assert inner(leakage, leakage) == Q(inner(four_plane, rows[0])**2, 4 * multiplicities[0])

    bell = {(0, 0): 0, (0, 1): 1, (1, 0): -1, (1, 1): 0}
    negative_vector = {cell: int(cell[0] == cell[1]) for cell in bell}
    assert all(sum(Q(bell[i, ell] * bell[k, j], 2) * negative_vector[k, ell] for k, ell in bell)
               == -Q(negative_vector[i, j], 2) for i, j in bell)
    negative_mass = [Q(multiplicity - 2, 25) for multiplicity in multiplicities[:4]]
    scalar_weight = negative_mass[0] - Q(1, 50)
    ceiling = 2 * (scalar_weight + sum(negative_mass[1:]))
    four_plane_ceiling = 2 * (scalar_weight * Q(4, 5) + sum(negative_mass[1:]))
    assert ceiling == Q(17, 25) and four_plane_ceiling == Q(16, 25)
    assert ceiling - Q(513, 800) == Q(31, 800)
    print(f"PASS exact skew rows, sharp scalar leakage, SEP ceiling {ceiling}, four-plane ceiling {four_plane_ceiling}")


def rectangle_remainder(residual, rectangles):
    remainder = [row[:] for row in residual]
    for (i, j), (k, l), coherence, weights in rectangles:
        first, second, cross_first, cross_second = weights
        assert min(weights) > 0
        assert first * second == cross_first * cross_second == coherence**2
        for (row, col), weight in zip(((i, j), (k, l), (i, l), (k, j)), weights, strict=True):
            index = 5*row + col
            remainder[index][index] = add(remainder[index][index], (-weight, 0))
        row, col = 5*i + j, 5*k + l
        remainder[row][col] = add(remainder[row][col], (-coherence, 0))
        remainder[col][row] = add(remainder[col][row], (-coherence, 0))
    assert all(remainder[i][j] == ZERO for i, j in product(range(25), repeat=2) if i != j)
    diagonal = [remainder[i][i] for i in range(25)]
    assert all(real >= 0 and imag == 0 for real, imag in diagonal)
    return [real for real, _ in diagonal]


def check_improved_completion():
    q = Q(5, 131)
    v = q**2
    loss = Q(131, 80)
    delta = loss * v
    z = Q(1, 410)
    slack = Q(1, 10**6)
    a = 1 / (2 * (loss - v/2 - z)) + slack
    b = loss - Q(3, 2) - slack
    c = loss - 2*a - slack
    cells = list(product(range(5), repeat=2))
    residual = [[(int(i == j), 0) for j in range(25)] for i in range(25)]
    for index, (i, j) in enumerate(cells):
        if i < 4 and j < 4:
            weight = 1 - delta - (Q(1, 2) if i in (1, 2) and j in (1, 2) else 0)
            assert 0 < weight < 1
            residual[index][index] = add(residual[index][index], (-weight, 0))

    # Substitute the square root into the signed-table output Gram exactly.
    # A common denominator sqrt(2) in the columns makes the fifth numerator
    # proportional to sqrt(2q). Each Gram entry has degree at most four.
    x = [ONE, I, ZERO, ZERO, ZERO]
    eta = [ZERO, ZERO, (-1, 0), conj(I), ZERO]
    zeta = [scale(-1, conj(entry)) for entry in eta]
    for theta in (1, -1):
        values = {}
        for t in (0, 1, -1, 2, -2):
            u = [add(h, mul((0, theta*q), j)) for h, j in zip(eta, zeta, strict=True)]
            u[4] = (t, theta*t)
            columns = [x, u]
            values[t] = branch_gram(columns, list(map(octonion_conjugate, columns)))
        assert values[1] == values[-1] and values[2] == values[-2]
        bell = (0, 1, -1, 0)
        t_squared = 2*q
        for i, j in product(range(4), repeat=2):
            at_zero, at_one, at_two = (values[t][i][j] for t in (0, 1, 2))
            from_zero = add(at_one, scale(-1, at_zero))
            quartic = scale(Q(1, 12), add(add(at_two, scale(-1, at_zero)), scale(-4, from_zero)))
            quadratic = add(from_zero, scale(-1, quartic))
            exact_entry = add(at_zero, add(scale(t_squared, quadratic), scale(t_squared**2, quartic)))
            assert exact_entry == (2 * (1+q) * bell[i] * bell[j], 0)

    # In these coordinates x is e_1. The fifth coordinate of u carries
    # one factor of sqrt(q), and the two sign choices cancel every odd power.
    for theta in (1, -1):
        u = (ZERO, ZERO, ONE, (0, theta*q), (1, theta))
        for row, (i, j) in enumerate(cells):
            for col, (k, l) in enumerate(cells):
                left = add(mul(u[i], conj(u[k])), (int(i == k == 1), 0))
                right = add(mul(u[j], conj(u[l])), (int(j == l == 1), 0))
                radical_power = (i, j, k, l).count(4)
                if radical_power % 2 == 0:
                    contribution = scale(q**(radical_power//2) / 4, mul(left, right))
                    residual[row][col] = add(residual[row][col], scale(-1, contribution))

    rectangles = (
        ((2, 2), (3, 3), v/2, (a*v, v/(4*a), v/2, v/2)),
        ((2, 3), (3, 2), -v/2, (v/2, v/2, a*v, v/(4*a))),
        ((2, 3), (4, 4), -v, (b*v, v/b, v, v)),
        ((3, 2), (4, 4), -v, (b*v, v/b, v, v)),
        ((2, 4), (4, 2), -q, (q, q, c*v, 1/c)),
        ((3, 4), (4, 3), -q**3, (q**3, q**3, z*v, v*v/z)),
    )
    assert min(rectangle_remainder(residual, rectangles)) == Q(1, 686440000)

    assert (1+q)**2 / 2 < 1
    probability = (16 * (1-delta) + 2*q) / 25
    assert probability == Q(2101, 3275) > Q(513, 800)
    print(f"PASS mixed singlet Grams and 625 completeness entries for eight success and 49 failure products, p={probability}")


def main():
    check_fixture()
    check_rank_two_leakage()
    epsilon = Q(1, 32)
    delta = 2 * epsilon**2
    x = [ONE, I, ZERO, ZERO, ZERO]
    y = [ZERO, ZERO, scale(-1, ONE), conj(I), ZERO]
    xp = list(map(conj, x))
    z = list(map(conj, y))
    z = list(map(lambda v: scale(-1, v), z))
    basis_branches = [(xp, z), (x, y)]
    eps_effect = [[ZERO] * 25 for _ in range(25)]

    def accumulate(effect, coefficient):
        for i, j in product(range(25), repeat=2):
            eps_effect[i][j] = add(eps_effect[i][j], scale(coefficient, effect[i][j]))

    raw_total = Q(0)
    for i, j in product(range(2), repeat=2):
        a, b = basis_branches[i], basis_branches[j]
        output = branch_gram(a, list(map(octonion_conjugate, b)))
        bell = (0, 1, -1, 0) if i == j else (1, 0, 0, -1)
        assert output == [[(2 * a * b, 0) for b in bell] for a in bell]
        weight = 1 - delta - (Q(1, 2) if (i, j) == (1, 1) else 0)
        assert weight > 0
        accumulate(kron(local_effect(a), local_effect(b)), weight)
        raw_total += weight * trace(output)

    for theta, sigma in product((1, -1), repeat=2):
        u = [add(v, mul((0, theta * epsilon), w)) for v, w in zip(y, z)]
        u[4] = scale(Q(sigma, 4), (1, theta))
        a = [x, u]
        output = branch_gram(a, list(map(octonion_conjugate, a)))
        raw_probability = 4 * (1 + epsilon)
        w = [0, 1, -1, 0]
        assert output == [[(raw_probability / 2 * i * j, 0) for j in w] for i in w]
        effect = kron(local_effect(a), local_effect(a))
        cost = weight_four_plane(effect)
        assert cost == (2 + epsilon**2)**2 < raw_probability
        assert cost + Q(2, 3) * weight_symmetric_one_fifth(effect) > raw_probability
        # The witness violation also has single-branch effect <= I25.
        single_residual = [[add((int(i == j), 0), scale(Q(-1, 4), effect[i][j]))
                            for j in range(25)] for i in range(25)]
        hermitian_pd(single_residual)
        accumulate(effect, Q(1, 8))
        raw_total += raw_probability / 8

    residual = [[add((int(i == j), 0), scale(-1, eps_effect[i][j]))
                 for j in range(25)] for i in range(25)]
    assert all(residual[i][j] == conj(residual[j][i]) for i, j in product(range(25), repeat=2))
    hermitian_pd(residual)

    e = [ZERO, ZERO, ZERO, ZERO, ONE]
    basis = [xp, x, y, z, e]
    pairs = list(product(range(5), repeat=2))
    product_basis = [[mul(left, right) for left, right in product(basis[i], basis[j])]
                     for i, j in pairs]
    h_count = [int(i != 4) + int(j != 4) for i, j in pairs]
    transformed = [[ZERO] * 25 for _ in range(25)]
    for a in range(25):
        for b in range(a, 25):
            left, right = product_basis[a], product_basis[b]
            source = [dot(list(map(conj, row)), right) for row in residual]
            value = dot(left, source)
            if value == ZERO:
                continue
            numerator_count = h_count[a] + h_count[b]
            assert numerator_count % 2 == 0
            coefficient = scale(Q(1, 2 ** (numerator_count//2)), value)
            transformed[a][b] = coefficient
            transformed[b][a] = conj(coefficient)

    # In the product basis (bar x, x, eta, zeta, e), specify diagonal weights
    # on the coherent pair and the two other corners of each product rectangle.
    rectangles = (
        ((2, 2), (3, 3), Q(1, 2048), (Q(3, 8192), Q(1, 1536), Q(1, 2048), Q(1, 2048))),
        ((2, 3), (3, 2), Q(-1, 2048), (Q(1, 2048), Q(1, 2048), Q(3, 8192), Q(1, 1536))),
        ((2, 3), (4, 4), Q(-1, 1024), (Q(1, 2048), Q(1, 512), Q(1, 1024), Q(1, 1024))),
        ((3, 2), (4, 4), Q(-1, 1024), (Q(1, 2048), Q(1, 512), Q(1, 1024), Q(1, 1024))),
        ((2, 4), (4, 2), Q(-1, 32), (Q(1, 32), Q(1, 32), Q(5, 4096), Q(4, 5))),
        ((3, 4), (4, 3), Q(-1, 32768), (Q(1, 32768),) * 4),
    )
    rectangle_remainder(transformed, rectangles)
    print("PASS six four-phase product rectangles and nonnegative diagonal separable remainder")
    transpose = [[residual[5*i+l][5*k+j] for k, l in product(range(5), repeat=2)]
                 for i, j in product(range(5), repeat=2)]
    hermitian_pd(transpose)
    print("PASS the remaining effect and its partial transpose are positive definite")
    assert raw_total / 25 == Q(513, 800) > Q(16, 25)

    # Coefficient identity in X, B, C and a after using a^2 = 4 B C.
    # Both sides have coefficients ordered as X^2, X, and the constant.
    # Use polynomial monomials (deg B, deg C, deg a).
    def polynomial_sum(*parts):
        result = Counter()
        for coefficient, monomial in parts:
            b, c, a = monomial
            while a >= 2:
                coefficient *= 4
                b, c, a = b + 1, c + 1, a - 2
            result[(b, c, a)] += coefficient
        return dict(result)

    assert polynomial_sum((1, (2, 0, 0)), (1, (0, 2, 0)), (2, (1, 1, 0)),
                          (Q(4, 3), (1, 0, 1)), (Q(4, 3), (0, 1, 1))) == polynomial_sum(
        (1, (2, 0, 0)), (1, (0, 2, 0)), (-2, (1, 1, 0)),
        (-Q(4, 3), (1, 0, 1)), (Q(4, 3), (0, 1, 1)),
        (Q(4, 9), (0, 0, 2)), (Q(5, 9), (0, 0, 2)), (Q(8, 3), (1, 0, 1)))
    assert (2, -2, -Q(4, 3)) == tuple(2 * v for v in (1, -1, -Q(2, 3)))
    assert Q(16) + Q(2, 3) * 4 == Q(56, 3)
    print(f"PASS single compressed violation raw={raw_probability} four-plane={cost}")
    print(f"PASS exact eight-branch residual is positive definite, p={raw_total / 25}")
    print("PASS rational dual coefficients, p <= 56/75 by analytic branch inequality")
    check_improved_completion()
    check_quantitative_upper()



def check_receiver_held_first_effect():
    # The inverse quaternion images of the row-major matrix units.
    units = (
        [ONE, scale(-1, I), ZERO, ZERO, ZERO],
        [ZERO, ZERO, ONE, scale(-1, I), ZERO],
        [ZERO, ZERO, scale(-1, ONE), scale(-1, I), ZERO],
        [ONE, I, ZERO, ZERO, ZERO],
    )
    assert gram(units) == [[scale(2*(i == j), ONE) for j in range(4)] for i in range(4)]
    rows = (units[:2], units[2:4])
    bob_rows = [tuple(octonion_conjugate(q) for q in row) for row in rows]
    singlet = (0, 1, -1, 0)
    target = [[(2*x*y, 0) for y in singlet] for x in singlet]
    for alice, bob in product(rows, bob_rows):
        assert branch_gram(alice, bob) == target
    raw_mass = Q(trace(target), 25)
    assert raw_mass == Q(4, 25)
    # The branch helper divides the Bob column by sqrt(2). Undo
    # that division to check the unit fifth-coordinate abort.
    bob_abort = ([ZERO, ZERO, ZERO, ZERO, ONE],)
    for alice in rows:
        abort = branch_gram(alice, bob_abort)
        assert [[scale(2, value) for value in row] for row in abort] == [
            [ONE, ZERO], [ZERO, ONE]]

    # Positive square-root scalings of the two columns multiply the
    # equal off-diagonal amplitudes by the same factor.
    row_weights = (Q(1, 2), Q(1, 4))
    column_weights = (Q(1), Q(1, 2))
    product_effect = tuple(f*d for f, d in product(row_weights, column_weights))
    bob_effect = column_weights*2
    assert product_effect == (Q(1, 2), Q(1, 4), Q(1, 4), Q(1, 8))
    assert all(0 < x <= 1 for x in (*product_effect, *bob_effect))
    success = 2*raw_mass*sum(row_weights)*column_weights[0]*column_weights[1]
    first = sum(product_effect)/5
    assert success == Q(3, 25) and success/first == Q(8, 15)

    nonproduct = (Q(1), Q(1, 2), Q(1, 2), Q(1))
    assert nonproduct[0]*nonproduct[3] - nonproduct[1]*nonproduct[2] == Q(3, 4)
    assert min(nonproduct) == Q(1, 2) and max(nonproduct) == 1
    refined = (Q(1, 2),)*4
    assert all(0 <= t <= e for t, e in zip(refined, nonproduct, strict=True))
    assert all(t/e <= 1 for t, e in zip(refined, nonproduct, strict=True))
    first = sum(nonproduct)/5
    refined_mass = sum(refined)/5
    branch = raw_mass/2
    success = 4*branch
    assert (first, refined_mass, branch, success) == (Q(3, 5), Q(2, 5), Q(2, 25), Q(8, 25))
    # Reject masses from the first complement, coarse residual or
    # terminal Alice complement, and Bob's fifth coordinate.
    assert (1-first, first-refined_mass, refined_mass-success) == (Q(2, 5), Q(1, 5), Q(2, 25))
    assert (1-first, first/5, 4*first/5-success) == (Q(2, 5), Q(3, 25), Q(4, 25))
    print("PASS fixed quaternion first effect 3/25, nonproduct obstruction, refined success 8/25")



def check_mixed_public_first_effect():
    x = [scale(Q(1, 2), ONE), scale(Q(1, 2), I), ZERO, ZERO, ZERO]
    branches = [(x, [ZERO, ZERO, scale(Q(1, 3), I), ZERO, (Q(sign, 3), 0)])
                for sign in (1, -1)]
    singlet = (0, 1, -1, 0)
    target = [[(Q(1, 9)*u*v, 0) for v in singlet] for u in singlet]
    eigenvalues = (Q(1, 2), Q(2, 9))
    high, low = eigenvalues
    nominal_amplitude = Q(2, 15)
    kernel_vector = (ZERO, ZERO, ZERO, ONE, ZERO)
    effects = []
    for columns in branches:
        partner = tuple(octonion_conjugate(v) for v in columns)
        raw = [[scale(4, value) for value in row] for row in branch_gram(columns, partner)]
        assert raw == target
        assert gram(columns) == [[(high, 0), ZERO], [ZERO, (low, 0)]]
        nominal_mass = Q(2, 25)*trace(raw)
        assert nominal_mass == nominal_amplitude**2 == Q(4, 225)
        effect = [[scale(2, value) for value in row] for row in local_effect(columns)]
        effects.append(effect)
        first_mass = trace(effect)/5
        assert first_mass == Q(13, 90) and nominal_mass/first_mass == Q(8, 65)

        # The decoder sends extra e3 mass to Alice's zero state.
        # branch_gram scales both inputs by 1/sqrt(2), while Bob uses sqrt(2).
        leakage = [[scale(Q(8, 25), value) for value in row]
                   for row in branch_gram((kernel_vector,), partner)]
        assert leakage == [[(Q(1, 25), 0), ZERO], [ZERO, (Q(4, 225), 0)]]
        acceptance = nominal_mass + trace(leakage)/100
        singlet_mass = nominal_mass + leakage[1][1][0]/200
        assert singlet_mass/acceptance == Q(402, 413) < Q(39, 40)

    opposite_partner = tuple(octonion_conjugate(v) for v in branches[1])
    cross = branch_gram(branches[0], opposite_partner)
    # Bob's optimized effect has twice the unscaled weight.
    assert scale(8, cross[3][3]) == (Q(16, 81), 0)

    combined = [[add(effects[0][i][j], effects[1][i][j]) for j in range(5)]
                for i in range(5)]
    assert all(
        combined[i][j] == add(scale(2, mul(x[i], conj(x[j]))),
                              (Q(2, 9), 0) if i == j and i in (2, 4) else ZERO)
        for i, j in product(range(5), repeat=2))
    assert combined[4][4] == (Q(2, 9), 0) and all(combined[i][4] == ZERO for i in range(4))
    assert trace(combined) == Q(13, 9)
    # The coarse spectrum is (1, 2/9, 2/9, 0, 0).
    assert 2*dot(x, x)[0] == 1
    assert all(combined[i][i] == (Q(2, 9), 0) for i in (2, 4))
    # E_+ <= E follows because the residual is exactly the other PSD effect.
    assert [[add(combined[i][j], scale(-1, effects[0][i][j])) for j in range(5)]
            for i in range(5)] == effects[1]
    print("PASS mixed public branches give 4/225 each and the private rank-three effect fails.")

    check_tight_perturbation(branches, combined)
    check_rank_two_calibrated_readout(branches)


def check_tight_perturbation(branches, combined):
    basis = tuple([scale(i == j, ONE) for i in range(5)] for j in range(5))
    identity = gram(basis)
    witness_delta = Q(1, 1000)
    kernels = []
    pooled_acceptance = pooled_singlet = Q(0)
    readouts = []
    singlet = (0, 1, -1, 0)
    for sign, columns in zip((1, -1), branches, strict=True):
        partner = tuple(octonion_conjugate(v) for v in columns)
        assert gram(partner) == [[(Q(1, 2), 0), ZERO], [ZERO, (Q(2, 9), 0)]]
        # Bob uses sqrt(2) times the partner. The squared singular values are 1 and 4/9.
        support = ([scale(2, v) for v in columns[0]],
                   [scale(3, v) for v in columns[1]])
        kernel = ([ONE, scale(-1, I), ZERO, ZERO, ZERO],
                  [ZERO, ZERO, I, ZERO, (-sign, 0)], basis[3])
        decoder_basis = (*support, *kernel)
        assert gram(decoder_basis) == [
            [scale(norm * (i == j), ONE) for j in range(5)]
            for i, norm in enumerate((2, 2, 2, 2, 1))
        ]
        projection = local_effect(support)
        kernels.append([[add(identity[i][j], scale(-1, projection[i][j]))
                         for j in range(5)] for i in range(5)])

        # Both marginals use the accepting Bob adjoint. The nonsinglet
        # marginal weights his |1> by 1/2 when Alice's decoder resets to |0>.
        full_gram = branch_gram(basis, partner)
        bob_zero = [[scale(Q(8, 25), full_gram[2*i][2*j])
                     for j in range(5)] for i in range(5)]
        bob_one = [[scale(Q(8, 25), full_gram[2*i+1][2*j+1])
                    for j in range(5)] for i in range(5)]
        for weight, diagonal, coupling in ((1, 13, 4), (Q(1, 2), 11, 2)):
            matrix = [[add(bob_zero[i][j], scale(weight, bob_one[i][j]))
                       for j in range(5)] for i in range(5)]
            assert [[scale(225, value) for value in row] for row in matrix] == [
                [(diagonal, 0), (0, 9), ZERO, ZERO, ZERO],
                [(0, -9), (diagonal, 0), ZERO, ZERO, ZERO],
                [ZERO, ZERO, (diagonal, 0), (0, -9), (0, -coupling*sign)],
                [ZERO, ZERO, (0, 9), (diagonal, 0), ZERO],
                [ZERO, ZERO, (0, coupling*sign), ZERO, (diagonal, 0)],
            ]
            # The off-diagonal block radii are 9 and sqrt(9^2 + coupling^2).
            assert 9**2 + coupling**2 < 10**2
        decoder_gram = branch_gram(decoder_basis, partner)
        # Each input row of the decoder has its own normalization.
        assert [
            [scale(Q(4, 25), add(decoder_gram[2*i][2*j], scale(Q(1, 2), decoder_gram[2*i+1][2*j+1])))
             for j in range(2)] for i in range(2)
        ] == [[(Q(2, 225), 0), ZERO], [ZERO, (Q(9, 225), 0)]]

        # For F = E + delta Q, the support Kraus is unchanged and the
        # three kernel Kraus terms add incoherently after the reset.
        bob_reset = [[ZERO, ZERO], [ZERO, ZERO]]
        for i, weight in zip(range(2, 5), (Q(1, 2), Q(1, 2), Q(1)), strict=True):
            for a, b in product(range(2), repeat=2):
                term = scale(Q(8, 25)*weight, decoder_gram[2*i+a][2*i+b])
                bob_reset[a][b] = add(bob_reset[a][b], term)
        assert bob_reset == [[(Q(4, 25), 0), ZERO], [ZERO, (Q(16, 225), 0)]]
        reset_trace = trace(bob_reset)
        reset_singlet = bob_reset[1][1][0]/2
        assert reset_trace - reset_singlet == Q(44, 225)
        nominal = [[scale(Q(8, 25), value) for value in row]
                   for row in branch_gram(columns, partner)]
        assert nominal == [[(Q(2, 225)*u*v, 0) for v in singlet] for u in singlet]
        # Same Bob effect, with a Z on his output, gives zero singlet mass.
        phase_flipped = (partner[0], [scale(-1, v) for v in partner[1]])
        flipped = branch_gram(columns, phase_flipped)
        assert trace(flipped)*Q(8, 25) == trace(nominal)
        assert sum(singlet[i]*singlet[j]*flipped[i][j][0]
                   for i, j in product(range(4), repeat=2)) == 0

        acceptance = trace(nominal) + witness_delta*reset_trace
        singlet_mass = trace(nominal) + witness_delta*reset_singlet
        # Verify the Born probability Tr(F C) independently of the output trace.
        effect_trace = ZERO
        # Divide the eigenvalues by the squared norms of the basis columns.
        effect_weights = (Q(1, 4), Q(1, 9), witness_delta/2, witness_delta/2, witness_delta)
        for vector, weight in zip(decoder_basis, effect_weights, strict=True):
            conditional = [add(dot(tuple(map(conj, a)), vector), dot(tuple(map(conj, b)), vector))
                           for a, b in zip(bob_zero, bob_one, strict=True)]
            effect_trace = add(effect_trace, scale(weight, dot(vector, conditional)))
        assert effect_trace == (acceptance, 0)
        assert acceptance == (4 + 52*witness_delta)/225
        assert singlet_mass == (4 + 8*witness_delta)/225
        pooled_acceptance += acceptance
        pooled_singlet += singlet_mass
        readouts.append(calibrated_readout(sign, columns, partner, bob_reset,
                                           effect_trace[0], witness_delta))

    # F_+ + F_- has these eigenvalues along the shared support line,
    # its conjugate, and e2, e3, e4, respectively.
    budget_eigenvalues = (1, 2*witness_delta, Q(2, 9)+witness_delta,
                          2*witness_delta, Q(2, 9)+witness_delta)
    shared_line = local_effect(([ONE, I, ZERO, ZERO, ZERO],))
    conjugate_line = local_effect(([ONE, scale(-1, I), ZERO, ZERO, ZERO],))
    for i, j in product(range(5), repeat=2):
        budget = add(combined[i][j], scale(witness_delta, add(kernels[0][i][j], kernels[1][i][j])))
        expected = add(shared_line[i][j], scale(budget_eigenvalues[1], conjugate_line[i][j]))
        if i == j and i >= 2:
            expected = add(expected, (budget_eigenvalues[i], 0))
        assert budget == expected
    assert all(0 <= value <= 1 for value in budget_eigenvalues)
    assert pooled_acceptance == Q(1013, 28125) > 0
    assert pooled_singlet == Q(1002, 28125)
    witness_fidelity = pooled_singlet / pooled_acceptance
    assert witness_fidelity == Q(1002, 1013) < Q(99, 100)

    row_bound = 1/Q(1, 2) + 1/Q(2, 9)
    support_error = Q(23, 225)*row_bound
    assert support_error == Q(299, 450) < Q(5, 6)**2
    assert Q(9, 225)*row_bound == Q(13, 50) < Q(51, 100)**2
    assert Q(44, 225)*witness_delta < Q(7, 500)**2
    rank_two_delta = Q(1, 100)
    gap = Q(2, 9) - rank_two_delta
    assert gap > 0
    for delta, rank_two, kernel_loss, mass_target, fidelity_target in (
        (witness_delta, False, (Q(7, 500) + Q(51, 100)*witness_delta)**2,
         Q(2809, 80000), Q(247, 250)),
        (rank_two_delta, True, Q(21, 225)*2*rank_two_delta**2/gap,
         Q(1, 32), Q(99, 100)),
    ):
        amplitude = Q(2, 15) - Q(5, 6)*delta
        assert amplitude > 0
        singlet_lower = amplitude**2
        nonsinglet_upper = support_error*delta**2 + kernel_loss
        assert 2*singlet_lower == mass_target
        fidelity_lower = singlet_lower/(singlet_lower + nonsinglet_upper)
        assert fidelity_lower >= fidelity_target
        if not rank_two:
            assert fidelity_lower == Q(1580062500, 1599070909) < witness_fidelity
        else:
            assert fidelity_lower == Q(26859375, 27124793)
        print(f"PASS tighter perturbation delta={delta} rank_two_required={rank_two}"
              f" pooled_acceptance>={mass_target} pooled_singlet_mass>={mass_target}"
              f" accepted_fidelity>={fidelity_target}")
    print(f"PASS rank-five witness p={pooled_acceptance} f={pooled_singlet}"
          f" accepted_fidelity={witness_fidelity}")


    analyzer_pass, analyzer_fail, born_accept = map(sum, zip(*readouts, strict=True))
    accepted = analyzer_pass + analyzer_fail
    assert 0 < analyzer_pass < accepted == born_accept
    assert accepted != 2*(Q(13, 90) + 3*witness_delta/5)
    branch_fractions = [passed/born for passed, _, born in readouts]
    pooled_fraction = analyzer_pass/accepted
    assert readouts[0][2] != readouts[1][2]
    assert min(branch_fractions) < pooled_fraction < max(branch_fractions)
    assert pooled_fraction != sum(branch_fractions)/2
    assert pooled_fraction > Q(9879, 10000)
    print(f"PASS calibrated two-sign readout p={accepted} equals pooled analyzer pass plus fail")


def calibrated_readout(sign, columns, partner, bob_reset, reference_accept, delta):
    # Adjoint columns for Alice diag(1,z) and Bob k diag(1,conj(z)).
    t = Q(1, 50000 if sign == 1 else 100000)
    z = ((1-t**2)/(1+t**2), 2*t/(1+t**2))
    k = 1-t
    eta = Q(1, 10000)
    assert mul(z, conj(z)) == ONE
    # |z-1| <= 2t and ||k diag(1,conj(z))-I|| <= 3t.
    assert (z[0]-1)**2 + z[1]**2 <= (2*t)**2
    assert (k*z[0]-1)**2 + (k*z[1])**2 <= (3*t)**2
    assert 3*t <= eta
    alice = (columns[0], [mul(conj(z), value) for value in columns[1]])
    bob = ([scale(k, value) for value in partner[0]],
           [mul(scale(k, z), value) for value in partner[1]])
    support = branch_gram(alice, bob)
    # The kernel resets to |0> and Bob's phase preserves its diagonal state.
    assert bob_reset[0][1] == bob_reset[1][0] == ZERO
    acceptance = Q(8, 25)*trace(support) + delta*k**2*trace(bob_reset)
    singlet = (Q(4, 25)*(support[1][1][0] + support[2][2][0] - 2*support[1][2][0])
               + delta*k**2*bob_reset[1][1][0]/2)
    assert singlet == k**2*(Q(4, 225)*z[0]**2 + Q(8, 225)*delta)
    # Bob's output unitary cancels in T†T, leaving k² D.
    born_accept = k**2*reference_accept
    assert acceptance == born_accept == k**2*Q(1013, 56250)
    analyzer_pass = (1-eta)*singlet
    analyzer_fail = (acceptance-singlet) + eta*singlet
    assert analyzer_fail > 0

    # Alice's nominal output Z also preserves the herald and flips the Bell line.
    flipped = branch_gram((columns[0], [scale(-1, value) for value in columns[1]]), partner)
    assert Q(8, 25)*trace(flipped) == Q(4, 225)
    assert flipped[1][1][0] + flipped[2][2][0] - 2*flipped[1][2][0] == 0
    return analyzer_pass, analyzer_fail, born_accept


def check_rank_two_calibrated_readout(branches):
    delta, tau, eta = Q(1, 100), Q(1, 8000), Q(1, 10000)
    target, k = Q(99, 100), 1-tau
    singlet = (0, 1, -1, 0)
    readouts = []
    for columns, r, t in zip(branches, (Q(99, 100), Q(1)),
                             (Q(1, 16000), Q(1, 32000)), strict=True):
        # F = r² E is rank two and dominated by E. T = k B is a contraction.
        z = ((1-t**2)/(1+t**2), 2*t/(1+t**2))
        assert 0 < r <= 1 and 0 < k <= 1
        assert (1-r**2)/2 <= delta and 1-k == tau
        assert mul(z, conj(z)) == ONE
        assert (z[0]-1)**2 + z[1]**2 <= (2*t)**2 <= tau**2
        # Scaling the second adjoint column by conj(z) phases Alice's output.
        alice = ([scale(r, v) for v in columns[0]],
                 [mul(scale(r, conj(z)), v) for v in columns[1]])
        bob = tuple([scale(k, v) for v in octonion_conjugate(column)]
                    for column in columns)
        raw = branch_gram(alice, bob)
        accepted = Q(8, 25)*trace(raw)
        born_accept = Q(4, 225)*r**2*k**2
        assert accepted == born_accept
        assert all(raw[i][j] == ZERO for i, j in product(range(4), repeat=2)
                   if i in (0, 3) or j in (0, 3))
        singlet_mass = Q(4, 25)*sum(singlet[i]*singlet[j]*raw[i][j][0]
                                   for i, j in product(range(4), repeat=2))
        assert singlet_mass == accepted/(1+t**2)
        # The occupied complement is the symmetric Bell line. Analyzer
        # no-clicks on the singlet also count toward its failure outcome.
        complement_mass = Q(4, 25)*(raw[1][1][0] + raw[2][2][0] + 2*raw[1][2][0])
        passed = (1-eta)*singlet_mass
        failed = complement_mass + eta*singlet_mass
        assert 0 < passed < accepted and failed > 0
        readouts.append((passed, failed, accepted))

    first, second = readouts
    assert first[2] != second[2]
    assert all(passed + failed == accepted for passed, failed, accepted in readouts)
    passed, failed, accepted = map(sum, zip(*readouts, strict=True))
    assert passed + failed == accepted == Q(1266947203801, 36000000000000) > 0
    alice_sign_mass = Q(13, 90)*(1 + Q(99, 100)**2)
    assert accepted < alice_sign_mass
    pooled = passed/accepted
    assert passed/alice_sign_mass < pooled
    assert pooled == Q(5190194285413381094400, 5190713369345280019801) > target
    branch_fractions = (first[0]/first[2], second[0]/second[2])
    assert min(branch_fractions) < pooled < max(branch_fractions)
    assert pooled != sum(branch_fractions)/2
    singlet_fraction = passed/((1-eta)*accepted)
    assert 0 < singlet_fraction-pooled <= eta
    print(f"PASS rank-two calibrated instrument p={accepted} analyzer_fraction={pooled}")

    # Use the same retention on each original sign, with two selection rules.
    retention = Q(1, 100)
    failure_first_pass = Q(0)
    retained = Q(0)
    for branch_pass, branch_fail, branch_accept in readouts:
        kept = retention*branch_accept
        assert 0 < branch_fail < kept <= branch_pass
        # Failure-first keeps branch_fail and fills from passes.
        # Pass-first can fill the entire retained mass from passes.
        failure_first_pass += kept-branch_fail
        retained += kept
    lower = failure_first_pass/retained
    assert retained == retention*accepted
    assert lower == 1-(1-pooled)/retention
    assert lower == Q(5138804976155387479701, 5190713369345280019801) < target
    assert min(1, pooled/retention) == 1
    print(f"PASS matched post-herald retention {retention} gives pass fractions {lower} and 1")


def check_map_analyzer_tolerances():
    tolerance = Q(1, 10000)
    shift = (Q(29, 200) + Q(79, 200))*tolerance
    assert shift == Q(27, 500000)
    for delta, rank_two, nonsinglet_amplitude, target, expected in (
        (Q(1, 1000), False, Q(727, 50000), Q(9879, 10000),
         (Q(87299, 2500000), Q(814309, 22500000), Q(21925209279031, 22193659690000))),
        (Q(1, 100), True, Q(1243, 100000), Q(99, 100),
         (Q(7429, 250000), Q(93139, 2250000), Q(39024815451707, 39418382930000))),
    ):
        effect_change = Q(13, 45)*delta
        first_sign_upper = Q(13, 90) + delta
        assert Q(4, 225) + effect_change <= Q(29, 200)**2
        assert first_sign_upper <= Q(79, 200)**2
        if rank_two:
            gap = Q(2, 9) - delta
            assert gap > 0
            kernel_loss = Q(21, 225)*2*delta**2/gap
        else:
            assert Q(44, 225)*delta < Q(7, 500)**2
            assert Q(13, 50) < Q(51, 100)**2
            kernel_loss = (Q(7, 500) + Q(51, 100)*delta)**2
        assert Q(299, 450)*delta**2 + kernel_loss < nonsinglet_amplitude**2
        amplitude = Q(2, 15) - Q(5, 6)*delta - shift
        assert amplitude > 0
        singlet_lower = 2*amplitude**2
        nonsinglet_upper = 2*(nonsinglet_amplitude + shift)**2
        fraction_lower = singlet_lower/(singlet_lower + nonsinglet_upper) - tolerance
        acceptance_change = 2*(effect_change + first_sign_upper*2*tolerance)
        p_min, p_max = Q(8, 225)-acceptance_change, Q(8, 225)+acceptance_change
        assert 0 < p_min <= p_max <= 1
        assert (p_min, p_max, fraction_lower) == expected
        assert fraction_lower > target
        print(f"PASS calibrated endpoints delta={delta} rank_two_required={rank_two}"
              f" p=[{p_min},{p_max}] analyzer_fraction>={fraction_lower} > {target}")

        if rank_two:
            check_joint_calibration(delta, nonsinglet_amplitude, tolerance)


def check_joint_calibration(delta, nonsinglet_amplitude, eta):
    tau, target = Q(1, 8000), Q(99, 100)
    displacement = Q(27, 50)*tau
    amplitude = Q(2, 15)-Q(5, 6)*delta
    assert amplitude > displacement > 0 and nonsinglet_amplitude > 0
    original_floor, retention_floor = Q(495001, 500000), Q(4999, 5000)
    for floor, expected_J, expected_margin in (
        (target, Q(85382113, 50000000000000),
         Q(80042011551661, 625000000000000000000000000)),
        (original_floor, Q(8380416251, 5000000000000000),
         Q(531864006053520001, 25000000000000000000000000000000)),
    ):
        # Compare the shared displacement against the unit cone normal.
        v = floor + eta
        assert 0 < v < 1
        J = amplitude**2*(1-v) - displacement**2 - nonsinglet_amplitude**2*v
        cross_margin = J**2 - 4*displacement**2*nonsinglet_amplitude**2*v
        assert J == expected_J > 0
        assert cross_margin == expected_margin > 0
    rectangular = (amplitude-displacement)**2/(
        (amplitude-displacement)**2 + (nonsinglet_amplitude+displacement)**2)
    assert target + eta - rectangular == Q(19322773, 2522290730000) > 0
    acceptance_change = 2*(Q(13, 45)*delta + (Q(13, 90)+delta)*min(1, 2*tau))
    p_min, p_max = Q(8, 225)-acceptance_change, Q(8, 225)+acceptance_change
    assert 0 < p_min == Q(53461, 1800000) < p_max == Q(74539, 1800000) < 1
    assert 0 < retention_floor <= 1
    assert 1 - (1-original_floor)/retention_floor == target
    print(f"PASS joint rank-two budgets tau={tau} eta={eta} p=[{p_min},{p_max}]"
          f" analyzer_fraction>{original_floor}")
    print(f"PASS same-law retention at least {retention_floor} gives retained_fraction>{target}")


def sqrt_interval(lo, hi=None):
    """Enclose square roots of [lo, hi] on a 10^-18 rational grid."""
    if hi is None:
        hi = lo
    grid = 10**18
    assert 0 <= lo <= hi
    lower = Q(isqrt(lo.numerator*grid**2//lo.denominator), grid)
    upper = Q(isqrt(hi.numerator*grid**2//hi.denominator)+1, grid)
    assert lower**2 <= lo <= hi < upper**2
    return lower, upper


def check_retention_bound():
    delta, tau, eta = Q(1, 100), Q(1, 8000), Q(1, 10000)
    high, low = Q(1, 2), Q(2, 9)
    mu1, mu2 = high-delta, low-delta
    gap1, gap2 = high-low-delta, min(mu2, high-low-delta)
    assert (mu1, mu2, gap1, gap2) == (Q(49, 100), Q(191, 900),
                                      Q(241, 900), Q(191, 900))
    eps1, eps2 = delta/gap1, delta/gap2
    assert (eps1, eps2) == (Q(9, 241), Q(9, 191))
    assert Q(9, 225)**2/2 < Q(29, 1000)**2
    n1 = (2+19*eps1**2)/225
    n2 = Q(9, 225)+2*Q(29, 1000)*eps2+Q(12, 225)*eps2**2
    support = Q(23, 225)*(1/high+1/low)*delta**2
    kernel = delta**2*(n1/mu1+n2/mu2)
    W = support+kernel
    assert support == Q(299, 4500000)
    assert kernel == Q(196586812921979, 8923655187899550000)
    assert W == Q(2631713747652497, 29745517292998500000)
    assert Q(4, 225)+Q(13, 45)*delta < Q(18, 125)**2
    assert (high+low+2*delta)/5 < Q(193, 500)**2
    d = tau*(Q(18, 125)+Q(193, 500))
    assert d == Q(53, 800000)

    root3_lo, root3_hi = sqrt_interval(Q(3))
    pF_lo = (4-delta*(4+9*root3_hi))/225
    pF_hi = (4-delta*(4+9*root3_lo))/225
    a_lo, a_hi = sqrt_interval(pF_lo, pF_hi)
    bob_shift = tau*Q(193, 500)
    assert 0 < bob_shift < a_lo
    p_lo, p_hi = (a_lo-bob_shift)**2, (a_hi-bob_shift)**2
    w_lo, w_hi = sqrt_interval(W)
    endpoint_lo = 100*(eta+(w_lo+d)**2/p_hi)
    endpoint_hi = 100*(eta+(w_hi+d)**2/p_lo)
    cutoff = Q(270543, 500000)
    assert Q(541085, 1000000) < endpoint_lo < endpoint_hi < cutoff
    original_floor = 1-endpoint_hi/100
    reserve = 1-endpoint_hi/(100*cutoff)-Q(99, 100)
    assert original_floor > Q(49729457, 50000000)
    assert reserve > Q(1, 200000000)
    print(f"PASS sharpened rank-two bound W={W} d={d} p_star in [{p_lo},{p_hi}]")
    print(f"PASS sufficient endpoint in [{endpoint_lo},{endpoint_hi}] below {cutoff}")
    print(f"PASS original pooled analyzer_fraction>{original_floor} "
          f"worst retention reserve>{reserve}>1/200000000")
    return kernel


def retention_readouts(t0, t1, tilt, axis):
    """Per-sign Born masses for the two rationally rotated effect lines."""
    delta, eta = Q(1, 100), Q(1, 10000)
    basis = tuple([scale(i == j, ONE) for i in range(5)] for j in range(5))
    zero = [ZERO]*5
    u = [ONE, I, ZERO, ZERO, ZERO]
    q = [ONE, scale(-1, I), ZERO, ZERO, ZERO]

    def rotation(t):
        return (1-t*t)/(1+t*t), 2*t/(1+t*t)

    def combine(c, a, h, b):
        return [add(scale(c, x), scale(h, y)) for x, y in zip(a, b, strict=True)]

    def quadratic(matrix, x, y):
        return dot(x, [dot(tuple(map(conj, row)), y) for row in matrix])

    c0, h0 = rotation(t0)
    c1, h1 = rotation(t1)
    assert c0*c0+h0*h0 == c1*c1+h1*h1 == 1
    displacements = (h0/2, Q(2, 9)*h1)
    assert all(0 < distance < delta for distance in displacements)
    a = combine(c0, u, h0, q)
    singlet = (0, 1, -1, 0)
    projector = [[(Q(x*y, 2), 0) for y in singlet] for x in singlet]
    identity = [[scale(i == j, ONE) for j in range(4)] for i in range(4)]
    analyzer = [[scale(1-eta, v) for v in row] for row in projector]
    fail_effect = [[add(identity[i][j], scale(-1, analyzer[i][j]))
                    for j in range(4)] for i in range(4)]
    # Exact effects in the singlet/complement eigenbasis. Check the
    # projector identity and the complete analyzer, including no-clicks.
    assert trace(projector) == 1
    assert all(dot(projector[i], projector[j]) == projector[i][j]
               for i, j in product(range(4), repeat=2))
    assert 0 < eta < 1
    assert all(add(analyzer[i][j], fail_effect[i][j]) == identity[i][j]
               for i, j in product(range(4), repeat=2))

    # Check the maximally mixed marginals directly on the signed rows.
    source_gram = [[scale(4, z) for z in row] for row in branch_gram(basis, basis)]
    for i, j in product(range(5), repeat=2):
        for indices in ([(5*i+k, 5*j+k) for k in range(5)],
                        [(5*k+i, 5*k+j) for k in range(5)]):
            assert (sum(source_gram[l][m][0] for l, m in indices),
                    sum(source_gram[l][m][1] for l, m in indices)) == scale(5*(i == j), ONE)
    assert trace(source_gram) == 25

    readouts = []
    for sign in (1, -1):
        v = [ZERO, ZERO, I, ZERO, (sign, 0)]
        k = combine(tilt, [ZERO, ZERO, I, ZERO, (-sign, 0)], axis, basis[3])
        assert gram((u, q, v, k)) == [
            [scale(2*(i == j), ONE) for j in range(4)] for i in range(4)]
        b = combine(c1, v, h1, k)
        assert gram((a, b)) == [[scale(2*(i == j), ONE) for j in range(2)] for i in range(2)]
        assert dot(u, a) == (2*c0, 0) and dot(v, b) == (2*c1, 0)
        assert a[2:] == zero[2:] and b[:2] == zero[:2]
        # The shared first eigenspace consumes exactly its projection.
        # On the disjoint last three coordinates the sum is <= 4I/9.
        assert 2*Q(1, 2) == 1 and 2*Q(2, 9) < 1
        columns = ([scale(Q(1, 2), z) for z in u],
                   [scale(Q(1, 3), z) for z in v])
        partner = tuple(octonion_conjugate(x) for x in columns)
        assert gram(partner) == [[(Q(1, 2), 0), ZERO], [ZERO, (Q(2, 9), 0)]]
        # Verify C and N on the nominal support, including the off-line
        # terms used in the refined acceptance and leakage estimates.
        full = branch_gram(basis, partner)
        C, N = [
            [[scale(Q(8, 25), add(full[2*i][2*j], scale(weight, full[2*i+1][2*j+1])))
              for j in range(5)] for i in range(5)] for weight in (1, Q(1, 2))]
        for matrix, diagonal, coupling in ((C, 13, 4), (N, 11, 2)):
            expected = [[scale(diagonal*(i == j), ONE) for j in range(5)] for i in range(5)]
            for i, j, value in ((0, 1, 9), (2, 3, -9), (2, 4, -coupling*sign)):
                expected[i][j] = scale(value, I)
                expected[j][i] = conj(expected[i][j])
            assert [[scale(225, z) for z in row] for row in matrix] == expected
            assert 9**2+coupling**2 < 100
        for matrix, eigenvalue in ((C, 4), (N, 2)):
            image_u = [dot(tuple(map(conj, row)), u) for row in matrix]
            image_v = [dot(tuple(map(conj, row)), v) for row in matrix]
            assert image_u == [scale(Q(eigenvalue, 225), z) for z in u]
            assert image_v == combine(Q(9, 225), v, Q(-9, 225), basis[3])
        # The compression of C-QCQ to the normalized v,e3 plane
        # has negative determinant and trace-norm square 243/225².
        assert 9**2+4*Q(9**2, 2) == 243
        assert quadratic(N, v, v) == (Q(18, 225), 0)
        assert Q(9, 225)**2/2 < Q(29, 1000)**2

        support = ([scale(c0/2, z) for z in a], [scale(c1/3, z) for z in b])
        reset0 = ([scale(h0/2, z) for z in a], zero)
        reset1 = ([scale(h1/3, z) for z in b], zero)
        # branch_gram divides by four, while Bob's adjoints carry sqrt(2).
        grams = [branch_gram(label, partner) for label in (support, reset0, reset1)]
        accepted_state = [
            [scale(Q(8, 25), add(add(grams[0][i][j], grams[1][i][j]), grams[2][i][j]))
             for j in range(4)] for i in range(4)]

        def born(effect):
            terms = [mul(effect[i][j], accepted_state[j][i])
                     for i, j in product(range(4), repeat=2)]
            assert sum(z[1] for z in terms) == 0
            return sum(z[0] for z in terms)

        p, f, m, n = trace(accepted_state), born(projector), born(analyzer), born(fail_effect)
        p_born = Q(1, 4)*quadratic(C, a, a)[0]+Q(1, 9)*quadratic(C, b, b)[0]
        assert p_born == p == m+n > 0
        assert m == (1-eta)*f and n == p-f+eta*f > 0
        readouts.append((p, f, m, n))

    assert readouts[0] == readouts[1]
    return readouts, displacements


def check_retention_witness():
    target = Q(99, 100)
    readouts, displacements = retention_readouts(
        Q(1, 100), Q(9, 400), Q(17, 19), Q(-12, 19)
    )
    assert displacements == (Q(100, 10001), Q(1600, 160081))
    p, f, m, n = map(sum, zip(*readouts, strict=True))
    assert p == Q(7524161312437903949768, 208188219890886729417225)
    assert m == Q(26678762296949761581690785225257391, 740974449137386494613234191446281250)
    assert n == Q(908145859516023876691184207493481, 6668770042236478451519107723016531250)
    assert p == m+n and m/p > target
    u = m/p
    r_w = 100*n/p
    alpha = 99*n/m
    assert r_w == Q(908145859516023876691184207493481, 2410170065320638781119082512348100)
    assert Q(376797, 10**6) < r_w < Q(376798, 10**6)
    assert alpha == Q(908145859516023876691184207493481, 2425342026995432871062798656841581)
    assert 0 < alpha < 1
    cells = []
    for ps, fs, ms, ns in readouts:
        # Joint probabilities conditional on H, still resolved by sign.
        row = (alpha*ms/p, (1-alpha)*ms/p, ns/p, Q(0))
        assert all(x >= 0 for x in row)
        assert row[0]+row[1] == ms/p and row[2]+row[3] == ns/p
        assert sum(row) == ps/p
        assert (row[0]+row[2])/(ps/p) == r_w
        cells.append(row)
    assert sum(map(sum, cells)) == 1
    retained = sum(row[0]+row[2] for row in cells)
    retained_pass = sum(row[0] for row in cells)
    assert retained == r_w and retained_pass/retained == target
    alice_sign_mass = Q(13, 90)
    abort = 1-2*alice_sign_mass
    rejects = [alice_sign_mass-ps for ps, _, _, _ in readouts]
    assert abort == Q(32, 45) and min(rejects) > 0
    assert abort+sum(rejects)+p == 1

    # Test the endpoints of the four-cell law, with both tiny and full
    # retentions as well as the sharp equality and strict counterexample.
    for r in (n/(2*p), Q(3, 8), r_w, Q(270543, 500000), Q(1)):
        for x in (max(Q(0), r+u-1), min(r, u)):
            joint = (x, u-x, r-x, 1-u-r+x)
            assert all(z >= 0 for z in joint) and sum(joint) == 1
            assert joint[0]+joint[1] == u and joint[0]+joint[2] == r
    test = 1-n/p/Q(3, 8)
    assert n/p < Q(3, 8) < r_w and test < target
    print(f"PASS physical rank-two witness p={p} f={f} m={m} n={n} u={u}")
    print(f"PASS complete analyzer and abort law abort={abort} Bob rejections={rejects}")
    print(f"PASS sharp fixed-law r={r_w} alpha={alpha} retained_pass={retained_pass/retained}")
    print(f"PASS sign-resolved joint given H {cells}")
    print(f"PASS at retention 3/8 failure-first fraction={test}. Uniform endpoint open.")
    return r_w


def retention_support_gram(sign):
    """Triplet Gram for the two rescaled support-column deviations."""
    basis = tuple([scale(i == j, ONE) for i in range(5)] for j in range(5))
    nominal = ([ONE, I, ZERO, ZERO, ZERO], [ZERO, ZERO, I, ZERO, (sign, 0)])
    denominators = (2, 3)
    partner = [[scale(Q(1, k), z) for z in octonion_conjugate(column)]
               for column, k in zip(nominal, denominators, strict=True)]
    full = branch_gram(basis, partner)
    # The symmetric 01/10 channel contributes to every block. The 00 and
    # 11 channels contribute to their own diagonal blocks.
    entries = []
    for j, i in product(range(2), range(5)):
        row = []
        for h, k in product(range(2), range(5)):
            triplet = scale(Q(1, 2), full[2*i+1-j][2*k+1-h])
            if j == h:
                triplet = add(triplet, full[2*i+j][2*k+h])
            row.append(scale(Q(4*denominators[j]*denominators[h], 25), triplet))
        entries.append(row)
    return entries


def check_improved_retention_bound(kernel):
    weights = (Q(183, 1000), Q(295, 1000))
    for sign in (1, -1):
        triplet_gram = retention_support_gram(sign)
        assert all(triplet_gram[i][j] == conj(triplet_gram[j][i])
                   for i, j in product(range(10), repeat=2))
        certificate = [
            [add(scale(weights[i//5]*(i == j), ONE), scale(-1, triplet_gram[i][j]))
             for j in range(10)] for i in range(10)
        ]
        pivots = hermitian_pd(certificate)
        assert len(pivots) == 10 and min(pivots) == Q(98703, 12949880)
        print(f"PASS sign={sign:+d} improved support Gram minimum Schur pivot={min(pivots)}")

    delta, tau, eta = Q(1, 100), Q(1, 8000), Q(1, 10000)
    support = sum(weights)
    assert support == Q(239, 500) < Q(299, 450)
    W = delta**2*support + kernel
    assert W == Q(62313753090357749, 892365518789955000000)
    root_w_hi, root_p_lo = Q(83565, 10**7), Q(1300276, 10**7)
    root3_hi = Q(1732051, 10**6)
    assert root_w_hi**2 > W and root3_hi**2 > 3
    assert root_p_lo**2 < (4-delta*(4+9*root3_hi))/225
    amplitude_lo = root_p_lo - tau*Q(193, 500)
    assert amplitude_lo > 0
    d = tau*(Q(18, 125)+Q(193, 500))
    failure_hi = eta + (root_w_hi+d)**2/amplitude_lo**2
    cutoff = 100*failure_hi
    reserve = Q(1, 100) - failure_hi/Q(43, 100)
    assert cutoff == Q(290528722820569, 675785257056900)
    assert cutoff < Q(43, 100) < Q(270543, 500000)
    assert reserve == Q(29468856949, 14529383026723350) > Q(1, 500000)
    print(f"PASS improved W={W} original failure<{failure_hi}")
    print(f"PASS strict 99/100 at retention={cutoff} and reserve at 43/100>{reserve}")
    return cutoff


def check_improved_retention_witness(old_witness, cutoff):
    readouts, _ = retention_readouts(
        Q(10001, 10**6), Q(2251, 10**5), Q(-23, 27), Q(20, 27)
    )
    p, f, m, n = map(sum, zip(*readouts, strict=True))
    r_w, alpha = 100*n/p, 99*n/m
    assert r_w == Q(
        226672531697869121975730741259193878218150998052639820538436338254051,
        589215589832042098191112559893806173059374666241282503660633825405100,
    )
    assert old_witness < Q(3847, 10000) < r_w < Q(3848, 10000) < cutoff
    assert 0 < alpha < 1
    cells = [(alpha*ms/p, (1-alpha)*ms/p, ns/p, Q(0)) for _, _, ms, ns in readouts]
    for (ps, _, ms, ns), row in zip(readouts, cells, strict=True):
        assert all(x >= 0 for x in row)
        assert row[0]+row[1] == ms/p and row[2]+row[3] == ns/p and sum(row) == ps/p
        assert (row[0]+row[2])/(ps/p) == r_w
    assert sum(map(sum, cells)) == 1
    retained = sum(row[0]+row[2] for row in cells)
    retained_pass = sum(row[0] for row in cells)/retained
    assert retained == r_w and retained_pass == Q(99, 100)
    abort = Q(32, 45)
    rejects = [Q(13, 90)-ps for ps, _, _, _ in readouts]
    assert min(rejects) > 0 and abort+sum(rejects)+p == 1
    probe = Q(19, 50)
    assert old_witness < probe < r_w and n/p < probe
    assert 1-n/p/probe < Q(99, 100)
    print(f"PASS improved witness p={p} f={f} m={m} n={n}")
    print(f"PASS improved witness abort={abort} Bob rejections={rejects}")
    print(f"PASS improved witness retention={r_w} alpha={alpha} retained_pass={retained_pass}")
    print(f"PASS improved witness at {probe} gives failure-first pass={1-n/p/probe}")
    return r_w


# Exact joint reference-acceptance and nonsinglet certificate.
RETENTION_BASIS = tuple(tuple(scale(i == j, ONE) for i in range(5)) for j in range(5))
RETENTION_ZERO5 = (ZERO, )*5
RETENTION_DELTA, RETENTION_TAU, RETENTION_ETA = Q(1, 100), Q(1, 8000), Q(1, 10000)
RETENTION_EIG = (Q(1, 2), Q(2, 9))


def retention_norm2(v):
    result, im = dot(v, v)
    assert im == 0
    return result


def retention_combine(c, u, h, v):
    return tuple(add(scale(c, x), scale(h, y)) for x, y in zip(u, v, strict=True))


def retention_matvec(matrix, x):
    return tuple(dot(tuple(map(conj, row)), x) for row in matrix)


def retention_lines(sign):
    u = (ONE, I, ZERO, ZERO, ZERO)
    v = (ZERO, ZERO, I, ZERO, (sign, 0))
    q = tuple(map(conj, u))
    z = (ZERO, ZERO, I, ZERO, (-sign, 0))
    return u, v, q, z


def retention_raw_product(left, right):
    out = [ZERO]*8
    for i, j in product(range(5), repeat=2):
        signed_label = OCTONION_TABLE[i][j]
        out[abs(signed_label)-1] = add(
            out[abs(signed_label)-1],
            scale(1 if signed_label > 0 else -1, mul(left[i], right[j])))
    return tuple(out)


def check_joint_retention_marginals():
    columns = [retention_raw_product(a, b) for a, b in product(RETENTION_BASIS, repeat=2)]
    source_gram = gram(columns)
    assert sum(source_gram[i][i][0] for i in range(25)) == 25
    for i, j in product(range(5), repeat=2):
        for keys in ([(5*i+h, 5*j+h) for h in range(5)],
                     [(5*h+i, 5*h+j) for h in range(5)]):
            assert (sum(source_gram[r][c][0] for r, c in keys),
                    sum(source_gram[r][c][1] for r, c in keys)) == (5*(i==j), 0)
    print("PASS trace 25 and both source marginals I/5")


def retention_direct_support_gram(sign):
    partner = [octonion_conjugate(col) for col in retention_lines(sign)[:2]]
    ks = (2, 3)
    columns = []
    for j, i in product(range(2), range(5)):
        trip = [(), (), ()]
        for b in range(2):
            x = retention_raw_product(RETENTION_BASIS[i], partner[b])
            trip[j+b] = tuple(scale(Q(ks[j], 5*ks[b]), z) for z in x)
        columns.append(tuple(col or (ZERO, )*8 for col in trip))
    out = []
    for x in columns:
        row = []
        for y in columns:
            row.append(add(add(dot(x[0], y[0]), dot(x[2], y[2])),
                           scale(Q(1, 2), dot(x[1], y[1]))))
        out.append(row)
    return out


def retention_marginal_effect(sign, reset):
    nominal = retention_lines(sign)[:2]
    bob = [tuple(scale(Q(1, k), x) for x in octonion_conjugate(col))
           for col, k in zip(nominal, (2, 3), strict=True)]
    full = branch_gram(RETENTION_BASIS, bob)
    weight = Q(1, 2) if reset else Q(1)
    matrix = [[scale(Q(8, 25), add(full[2*i][2*j], scale(weight, full[2*i+1][2*j+1])))
               for j in range(5)] for i in range(5)]
    diagonal, coupling = (11, 2) if reset else (13, 4)
    expected = [[scale(Q(diagonal, 225)*(i == j), ONE) for j in range(5)] for i in range(5)]
    for i, j, val in ((0, 1, 9), (2, 3, -9), (2, 4, -coupling*sign)):
        expected[i][j] = scale(Q(val, 225), I)
        expected[j][i] = conj(expected[i][j])
    assert matrix == expected
    return matrix


def retention_joint_pencil(P, C, L, c_raw, t, alpha, b, angles, weights, reset):
    dual = [[scale(-1, z) for z in row] for row in L]
    for h, eigen in enumerate(RETENTION_EIG):
        eps = angles[h]
        assert 0 < b < 1-eps**2
        a = b*eps**2/(1-b-eps**2)
        for i, j in product(range(5), repeat=2):
            p = P[i][j]
            q = add(scale(i == j, ONE), scale(-1, p))
            budget = add(scale(1+weights[h]*b, p), scale(1-weights[h]*a, q))
            change = add(scale(alpha[h], budget), scale(-reset[h]/eigen, q))
            change = add(change, scale(t/eigen, C[i][j]))
            dual[5*h+i][5*h+j] = add(dual[5*h+i][5*h+j], change)
    for row, term in zip(dual, c_raw, strict=True):
        row.append(scale(t, term))
    dual.append([scale(t, conj(term)) for term in c_raw]+
                [(2*(t*Q(4, 225)-sum(alpha)*RETENTION_DELTA**2), 0)])
    return dual


def check_joint_retention_bound(prior_cutoff):
    delta, tau, eta = RETENTION_DELTA, RETENTION_TAU, RETENTION_ETA
    eps0, eps1 = (delta/eigen for eigen in RETENTION_EIG)
    graph0, graph1 = Q(201, 10000), Q(451, 10000)
    assert graph0**2*(1-eps1**2) > eps0**2
    assert graph1**2*(1-eps1**2) > eps1**2
    kappa, n_upper, gamma = Q(283, 10000), Q(21, 225), Q(49, 50)
    assert kappa**2 > Q(9, 225)**2/2
    assert 9**2+2**2 < 10**2
    remainder = n_upper*graph1**2
    reset = (Q(2, 225)+remainder+kappa*graph0*gamma,
             Q(9, 225)+remainder+kappa*(2*graph1+graph0/gamma))
    family_reset = (Q(2, 225)+Q(20, 225)*graph0**2,
                    Q(9, 225)+remainder+2*kappa*graph1)
    weights = (Q(43, 25), Q(29, 10))
    family_weights = (Q(59, 20), weights[1])
    mu = RETENTION_EIG[1]-delta
    for eigen, lower, weight in (
        (RETENTION_EIG[0], mu, weights[0]),
        (RETENTION_EIG[1], mu, weights[1]),
        (RETENTION_EIG[0], RETENTION_EIG[0]-delta, family_weights[0]),
    ):
        assert 0 < weight-lower/eigen and (weight-lower/eigen)**2 < 4*lower/eigen
    t, family_t = Q(389, 100000), Q(773, 200000)
    alpha = (Q(19660, 10**5), Q(48751, 10**5))
    family_alpha = (Q(19498, 10**5), Q(48480, 10**5))
    for sign in (1, -1):
        u, v, _, _ = retention_lines(sign)
        C, N = retention_marginal_effect(sign, False), retention_marginal_effect(sign, True)
        assert retention_matvec(C, u) == retention_combine(Q(4, 225), u, 0, RETENTION_ZERO5)
        assert retention_matvec(C, v) == retention_combine(Q(9, 225), v, Q(-9, 225), RETENTION_BASIS[3])
        assert retention_matvec(N, u) == retention_combine(Q(2, 225), u, 0, RETENTION_ZERO5)
        assert retention_matvec(N, v) == retention_combine(Q(9, 225), v, Q(-9, 225), RETENTION_BASIS[3])
        assert (RETENTION_EIG[0]*Q(4, 225)+RETENTION_EIG[1]*Q(9, 225)) == Q(4, 225)
        # Nominal Alice support and Bob partner columns, with the shared
        # sqrt(2) Bob factor accounted for in the squared mass.
        nominal = [retention_combine(Q(1, k), col, 0, RETENTION_ZERO5)
                   for k, col in zip((2, 3), (u, v), strict=True)]
        partner = [octonion_conjugate(col) for col in nominal]
        x = [retention_raw_product(l, r) for l, r in product(nominal, partner)]
        triplet_middle = retention_combine(1, x[1], 1, x[2])
        assert all(retention_norm2(col) == 0 for col in (x[0], triplet_middle, x[3]))
        assert Q(2, 25)*sum(map(retention_norm2, x)) == Q(4, 225)
        P = [[scale(Q(1, 2), add(mul(u[i], conj(u[j])), mul(v[i], conj(v[j]))))
              for j in range(5)] for i in range(5)]
        L = retention_support_gram(sign)
        assert L == retention_direct_support_gram(sign)
        c_raw = retention_matvec(C, u)+retention_matvec(C, v)
        full = retention_joint_pencil(
            P, C, L, c_raw, t, alpha, Q(3, 10), (eps1, eps1), weights, reset)
        family = retention_joint_pencil(
            P, C, L, c_raw, family_t, family_alpha, Q(31, 100),
            (eps0, eps1), family_weights, family_reset)
        # In the family-diagonal model w_0 lies in coordinates 0,1 and
        # w_1 lies in coordinates 2,3,4. Keep the scalar coordinate 10.
        family_coordinates = (0, 1, 7, 8, 9, 10)
        family = [[family[i][j] for j in family_coordinates] for i in family_coordinates]
        for name, matrix in (("full", full), ("family-diagonal", family)):
            size = len(matrix)
            assert all(matrix[i][j] == conj(matrix[j][i])
                       for i, j in product(range(size), repeat=2))
            assert min(hermitian_pd(matrix)) > Q(1, 10**9)
            print(f"PASS {name} joint Schur certificate sign={sign:+d}: "
                  f"all {size} pivots > 1/1000000000")

    p_amplitude_lower = Q(1300276, 10**7)
    q_amplitude_upper = Q(193, 500)
    assert Q(1732051, 10**6)**2 > 3
    assert p_amplitude_lower**2 < (4-delta*(4+9*Q(1732051, 10**6)))/225
    assert (sum(RETENTION_EIG)+2*delta)/5 < q_amplitude_upper**2
    bob_loss = q_amplitude_upper*tau
    assert p_amplitude_lower > bob_loss
    cutoffs = []
    for threshold, root_upper in ((t, Q(623699, 10**7)), (family_t, Q(621692, 10**7))):
        assert root_upper**2 > threshold > 0
        ratio = ((root_upper+tau)*p_amplitude_lower+bob_loss)/(p_amplitude_lower-bob_loss)
        cutoffs.append(100*(eta+ratio**2))
    cutoff, family_cutoff = cutoffs
    assert cutoff == Q(42818023446721222233361, 105591446415140625000000)
    assert family_cutoff == Q(10637949381628318429501, 26397861603785156250000)
    landed_cutoff = Q(2149781185201960193, 5279572320757031250)
    assert family_cutoff < cutoff < landed_cutoff < Q(51, 125) < prior_cutoff
    print(f"PASS full original failure < {cutoff/100} and strict retained 99/100 at r >= {cutoff}")
    print(f"PASS family-diagonal sufficient retention r >= {family_cutoff}")
    return cutoff


def retention_rotation(t):
    c, h = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    assert c*c+h*h == 1
    return c, h


def retention_joint_witness_columns():
    t0, t1 = Q(10001, 10**6), Q(225114, 10**7)
    c0, h0 = retention_rotation(t0)
    c1, h1 = retention_rotation(t1)
    shifts = (h0/2, Q(2, 9)*h1)
    assert max(shifts) < RETENTION_DELTA
    x = Q(99, 500)
    tilt, axis = -(1-2*x*x)/(1+2*x*x), 4*x/(1+2*x*x)
    assert tilt*tilt+axis*axis/2 == 1
    bob_t0, bob_t1 = -RETENTION_TAU/2, 3*RETENTION_TAU/4
    b0, g0 = retention_rotation(bob_t0)
    b1, g1 = retention_rotation(bob_t1)
    a_cos, a_sin = retention_rotation(RETENTION_TAU/2)
    assert 2*(1-a_cos) < RETENTION_TAU**2
    assert 2*(1-b0) < RETENTION_TAU**2 and Q(8, 9)*(1-b1) < RETENTION_TAU**2
    assert 2*RETENTION_EIG[0] == 1 and 2*RETENTION_EIG[1] == Q(4, 9) < 1
    assert 0 < RETENTION_ETA < 1
    branches = []
    for sign in (1, -1):
        u, v, q, z = retention_lines(sign)
        z_alice = retention_combine(tilt, z, axis, RETENTION_BASIS[3])
        z_bob = retention_combine(Q(7, 11), z, Q(-12, 11), RETENTION_BASIS[3])
        assert Q(7, 11)**2+Q(-12, 11)**2/2 == 1
        twice_identity = [[(2*(i == j), 0) for j in range(4)] for i in range(4)]
        assert gram((u, q, v, z_alice)) == twice_identity == gram((u, q, v, z_bob))
        a, b = retention_combine(c0, u, h0, q), retention_combine(c1, v, h1, z_alice)
        assert retention_norm2(a) == retention_norm2(b) == 2
        assert a[2:] == RETENTION_ZERO5[2:] and b[:2] == RETENTION_ZERO5[:2]
        bob = [
            tuple(scale(Q(1, k), y) for y in octonion_conjugate(col))
            for k, col in ((2, retention_combine(b0, u, g0, q)), (3, retention_combine(b1, v, g1, z_bob)))
        ]
        assert gram(bob) == [[(RETENTION_EIG[i]*(i==j), 0) for j in range(2)] for i in range(2)]
        columns = [
            tuple(scale(c0/2, z) for z in a), tuple(scale(c1/3, z) for z in b),
            tuple(scale(h0/2, z) for z in a), RETENTION_ZERO5,
            tuple(scale(h1/3, z) for z in b), RETENTION_ZERO5,
        ]
        for i, j in ((0, 2), (1, 4)):
            first, second = columns[i], columns[j]
            columns[i] = retention_combine(a_cos, first, -a_sin, second)
            columns[j] = retention_combine(a_sin, first, a_cos, second)

        branches.append((sign, columns, bob))
    return shifts, branches


def retention_witness_readout(columns, bob, a, b):
    """Return acceptance and the Bell-vector mass for (a|01> + b|10>)/sqrt(2)."""
    p = bell = p_cross = bell_cross = Q(0)
    for label in range(3):
        left = columns[2*label:2*label+2]
        outputs = [retention_raw_product(l, r) for l, r in product(left, bob)]
        p += Q(2, 25)*sum(map(retention_norm2, outputs))
        bell += Q(1, 25)*retention_norm2(retention_combine(a, outputs[1], b, outputs[2]))
        g = branch_gram(left, bob)
        p_cross += Q(8, 25)*trace(g)
        bell_cross += Q(4, 25)*(a*a*g[1][1][0]+b*b*g[2][2][0]+2*a*b*g[1][2][0])
    assert (p, bell) == (p_cross, bell_cross)
    return p, bell


def check_joint_retention_witness(prior_witness, cutoff):
    shifts, branches = retention_joint_witness_columns()
    readouts = [retention_witness_readout(columns, bob, 1, -1)
                for _, columns, bob in branches]
    assert readouts[0] == readouts[1]
    p, f = map(sum, zip(*readouts, strict=True))
    m, n = (1-RETENTION_ETA)*f, p-(1-RETENTION_ETA)*f
    r, alpha = 100*n/p, 99*n/m
    assert r == Q(
        49224360187292405739799650282754636483899783178565959621593947697135357922952408167174916073001132538942425013532147201271298689571119729734467,
        127401489831180879217550843272819115963128546004114088356997500288885672807164837991676609945570856611316083869118459871722590748307454573446700,
    )
    probe = Q(193, 500)
    assert prior_witness < probe < Q(3863, 10000) < r < Q(3864, 10000) < cutoff
    assert n/p < probe and 1-n/p/probe < Q(99, 100)
    assert 0 < alpha < 1 and sum(RETENTION_EIG)/5 == Q(13, 90) and p == m+n
    abort, reject = 1-2*sum(RETENTION_EIG)/5, sum(RETENTION_EIG)/5-p/2
    assert abort == Q(32, 45) and reject > 0 and abort+2*reject+p == 1
    cells = (alpha*m/(2*p), (1-alpha)*m/(2*p), n/(2*p), Q(0))
    assert all(c>=0 for c in cells) and sum(cells) == Q(1, 2)
    assert cells[0]+cells[1] == m/(2*p) and cells[2]+cells[3] == n/(2*p)
    assert 2*(cells[0]+cells[2]) == r and cells[0]/(cells[0]+cells[2]) == Q(99, 100)
    print(f"PASS joint witness effect displacements={shifts[0]}, {shifts[1]} and both map distances < {RETENTION_TAU}")
    print(f"PASS two exact Born calculations; pooled p={p} f={f} m={m} n={n}")
    print(f"PASS retained 99/100 at r={r} alpha={alpha}")
    print(f"PASS joint witness complete law abort={abort} matched Bob reject per sign={reject}")
    print(f"PASS joint witness strict failure at retention {probe}")
    return r


def check_unrestricted_retention_witness(joint_witness, cutoff):
    # Rotate a common nominal-kernel plane with perpendicular raw vectors of norm sqrt(2).
    q = retention_lines(1)[2]
    z = tuple(mul((1, 1), v) for v in RETENTION_BASIS[3])
    assert gram((q, z)) == [[(2, 0), ZERO], [ZERO, (2, 0)]]
    c, h = retention_rotation(Q(1, 10**6))

    def rotate(column):
        a, b = scale(Q(1, 2), dot(q, column)), scale(Q(1, 2), dot(z, column))
        along_q = add(scale(c-1, a), scale(-h, b))
        along_z = add(scale(h, a), scale(c-1, b))
        return tuple(add(v, add(mul(along_q, qi), mul(along_z, zi)))
                     for v, qi, zi in zip(column, q, z, strict=True))

    c_bell, h_bell = retention_rotation(Q(-43, 10**8))
    eta = RETENTION_ETA
    weight = 1-eta+h_bell**2/eta
    assert 0 < weight <= 1 and weight*h_bell**2 <= eta*(weight-1+eta)
    readouts = []
    _, branches = retention_joint_witness_columns()
    for sign, columns, bob in branches:
        u, v = retention_lines(sign)[:2]
        assert all(dot(line, kernel) == ZERO for line, kernel in product((u, v), (q, z)))
        shrink = 1 if sign == 1 else 1-Q(1, 10**12)
        # Both columns on the second supported line acquire the same factor.
        scaled = [tuple(scale(shrink, x) for x in col) if j in (1, 4) else col
                  for j, col in enumerate(columns)]
        rotated = [rotate(col) for col in scaled]
        effect = local_effect(rotated)  # This routine returns half the physical effect.
        nominal = local_effect([tuple(scale(Q(1, k), x) for x in line)
                                for k, line in ((2, u), (3, v))])
        displacement = [[scale(2, add(f, scale(-1, e))) for f, e in zip(row_f, row_e, strict=True)]
                        for row_f, row_e in zip(effect, nominal, strict=True)]
        for direction in (1, -1):
            hermitian_pd([[add((RETENTION_DELTA*(i == j), 0), scale(direction, value))
                           for j, value in enumerate(row)] for i, row in enumerate(displacement)])
        assert effect[0][3] != ZERO
        alice_sign = 2*trace(effect)/5
        assert alice_sign == (RETENTION_EIG[0]+RETENTION_EIG[1]*shrink**2)/5
        p, bell = retention_witness_readout(rotated, bob, c_bell+h_bell, h_bell-c_bell)
        m = weight*bell
        assert 0 < m < p < alice_sign
        readouts.append((alice_sign, p, m, p-m))

    (q_plus, p_plus, _, _), (q_minus, p_minus, _, _) = readouts
    assert q_plus != q_minus and p_plus != p_minus
    _, p, m, n = map(sum, zip(*readouts, strict=True))
    r, alpha = 100*n/p, 99*n/m
    probe = Q(96593, 250000)
    assert joint_witness < probe < r < Q(386373, 10**6) < cutoff
    assert r-joint_witness > Q(7, 10**7) and n/p < probe
    assert 1-n/(p*probe) < Q(99, 100)
    assert 0 < alpha < 1 and p == m+n
    abort = 1-q_plus-q_minus
    assert abort > 0 and abort+sum(q_s-p_s for q_s, p_s, _, _ in readouts)+p == 1
    cells = [(alpha*m_s/p, (1-alpha)*m_s/p, n_s/p, Q(0))
             for _, _, m_s, n_s in readouts]
    for (keep, discard, fail, drop), (_, p_s, m_s, n_s) in zip(cells, readouts, strict=True):
        assert min(keep, discard, fail, drop) >= 0
        assert keep+discard == m_s/p and fail+drop == n_s/p
        assert keep+discard+fail+drop == p_s/p
    assert sum(cell[0]+cell[2] for cell in cells) == r
    assert sum(cell[0] for cell in cells)/r == Q(99, 100)
    print(f"PASS unrestricted witness retained 99/100 at r={r}")
    print(f"PASS gain > 7/10000000 over the joint witness and strict failure at retention {probe}")
    print("PASS two exact Born calculations and complete causal law with unequal sign masses")
    return r, abort, alpha, readouts, cells



if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    main()
    check_receiver_held_first_effect()
    check_mixed_public_first_effect()
    check_map_analyzer_tolerances()
    kernel = check_retention_bound()
    old_witness = check_retention_witness()
    cutoff = check_improved_retention_bound(kernel)
    prior_witness = check_improved_retention_witness(old_witness, cutoff)
    joint_cutoff = check_joint_retention_bound(cutoff)
    check_joint_retention_marginals()
    joint_witness = check_joint_retention_witness(prior_witness, joint_cutoff)
    check_unrestricted_retention_witness(joint_witness, joint_cutoff)
