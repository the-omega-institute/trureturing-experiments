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
    for k in range(n):
        pivot, imag = a[k][k]
        assert imag == 0 and pivot > 0, (k, a[k][k])
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = add(a[i][j], scale(-1 / pivot, mul(a[i][k], a[k][j])))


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

    # Both signed-table marginals are I/5 by the parity check in check_fixture.
    # Bound the error in the two support rows of the square-root instrument.
    assert sum(1/value for value in eigenvalues)/5 == Q(13, 10) <= Q(6, 5)**2
    for delta, rank_two, mass_target, fidelity_target in (
        (Q(1, 1000), False, Q(982081, 28125000), Q(29, 30)),
        (Q(1, 100), True, Q(8281, 281250), Q(39, 40)),
    ):
        error = Q(6, 5)*delta
        amplitude = nominal_amplitude - error
        assert amplitude > 0
        singlet_lower = amplitude**2
        kernel_trace = 3*delta
        if rank_two:
            gap = low - delta
            assert gap > 0
            kernel_trace = min(kernel_trace, 2*delta**2/gap)
        nonsinglet_upper = error**2 + kernel_trace/5
        assert 2*singlet_lower == mass_target
        assert (1 - fidelity_target)*singlet_lower >= fidelity_target*nonsinglet_upper
        print(f"PASS perturbation delta={delta} rank_two_required={rank_two}"
              f" pooled_acceptance>={mass_target} pooled_singlet_mass>={mass_target}"
              f" accepted_fidelity>={fidelity_target}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    main()
    check_receiver_held_first_effect()
    check_mixed_public_first_effect()
