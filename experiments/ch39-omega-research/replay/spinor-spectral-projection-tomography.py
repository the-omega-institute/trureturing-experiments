"""Exact native spinor analyzer ranks and Chebyshev radial energy replay."""

from fractions import Fraction
from itertools import combinations, product


def rank(matrix):
    rows = [[Fraction(x) for x in row] for row in matrix]
    ncols = len(rows[0])
    pivot_row = 0
    for column in range(ncols):
        pivot = next((i for i in range(pivot_row, len(rows))
                      if rows[i][column]), None)
        if pivot is None:
            continue
        rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
        divisor = rows[pivot_row][column]
        rows[pivot_row] = [entry / divisor for entry in rows[pivot_row]]
        for i, row in enumerate(rows):
            if i != pivot_row and row[column]:
                multiplier = row[column]
                rows[i] = [a - multiplier * b
                           for a, b in zip(row, rows[pivot_row])]
        pivot_row += 1
        if pivot_row == len(rows):
            break
    return pivot_row


axes = [tuple(Fraction(sign if i == j else 0)
              for i in range(4))
        for j in range(4) for sign in (-1, 1)]
axes.extend(tuple(Fraction(s, 2) for s in signs)
            for signs in product((-1, 1), repeat=4))
assert len(set(axes)) == 24
assert rank(axes) == 4

quadratic_rows = []
for q in axes:
    quadratic_rows.append(
        [q[i] ** 2 - q[3] ** 2 for i in range(3)] +
        [q[i] * q[j] for i, j in combinations(range(4), 2)]
    )
assert rank(quadratic_rows) == 9
for q in axes:
    assert q[1] * (q[2] ** 2 - q[3] ** 2) == 0
    assert q[1] * q[2] * (q[1] ** 2 - q[2] ** 2) == 0


def chebyshev_second(limit):
    polys = [[1], [0, 2]]
    for l in range(1, limit):
        nxt = [0] * (l + 2)
        for i, c in enumerate(polys[l]):
            nxt[i + 1] += 2 * c
        for i, c in enumerate(polys[l - 1]):
            nxt[i] -= c
        polys.append(nxt)
    return polys


def weighted_square(poly):
    return sum(
        (Fraction(2 * a * b, i + j + 1) -
         Fraction(2 * a * b, i + j + 3)
         for i, a in enumerate(poly) for j, b in enumerate(poly)
         if (i + j) % 2 == 0),
        Fraction(0),
    )


for l, polynomial in enumerate(chebyshev_second(32)):
    n = l + 1
    assert weighted_square(polynomial) == Fraction(4 * n * n, 4 * n * n - 1)

print("Native signed analyzer ranks:", rank(axes), rank(quadratic_rows))
print("Native blind harmonic degrees: signed 3, projective 4")
print("Verified exact radial norms multiplied by pi through degree 32.")
for l in (1, 2, 4, 8, 16, 32):
    print(f"L={l}: minimal axes={(l+1)**2}, radial norm*pi={Fraction(32,4*(l+1)**2-1)}")


def chebyshev_value(l, t):
    u, v = Fraction(1), 2 * t
    for _ in range(l):
        u, v = v, 2 * t * v - u
    return u


def multiply(left, right):
    return [[sum(a * b for a, b in zip(row, column))
             for column in zip(*right)] for row in left]


def gram(l, reps):
    return [[int(chebyshev_value(l, sum(a * b for a, b in zip(q, p))))
             for p in reps] for q in reps]


def characteristic_polynomial(matrix):
    """Faddeev-LeVerrier recurrence, followed by Cayley-Hamilton check."""
    size = len(matrix)
    current = [[int(i == j) for j in range(size)] for i in range(size)]
    coefficients = [1]
    for k in range(1, size + 1):
        product_matrix = multiply(matrix, current)
        trace = sum(product_matrix[j][j] for j in range(size))
        assert trace % k == 0
        coefficient = -trace // k
        coefficients.append(coefficient)
        current = [[product_matrix[i][j] + (coefficient if i == j else 0)
                    for j in range(size)] for i in range(size)]
    assert not any(entry for row in current for entry in row)
    return coefficients


def roots_to_polynomial(roots):
    coeff = [1]
    for root in roots:
        new = [0] * (len(coeff) + 1)
        for j, value in enumerate(coeff):
            new[j] += value
            new[j + 1] -= root * value
        coeff = new
    return coeff


representatives = [tuple(Fraction(int(i == j)) for i in range(4))
                   for j in range(4)]
representatives.extend((Fraction(1, 2),) +
                       tuple(Fraction(s, 2) for s in signs)
                       for signs in product((-1, 1), repeat=3))
expected_ranks = [1, 4, 9, 8, 11, 12, 10, 12, 12, 12, 11, 12]
for l in range(12):
    a = l + 1
    b = int(chebyshev_value(l, Fraction(1, 2)))
    c = int(chebyshev_value(l, Fraction(0)))
    if l % 2 == 0:
        spectrum = [a-c]*9 + [a+3*c-4*b]*2 + [a+3*c+8*b]
    else:
        spectrum = [a+4*b]*4 + [a-2*b]*8
    matrix = gram(l, representatives)
    assert characteristic_polynomial(matrix) == roots_to_polynomial(spectrum)
    assert rank(matrix) == expected_ranks[l]
    shifted = gram(l + 12, representatives)
    assert shifted == [[matrix[i][j] + (12 if i == j else 0)
                        for j in range(12)] for i in range(12)]
    print(f"Native degree {l}: spectrum={sorted(spectrum)}, rank={rank(matrix)}")


def quaternion_product(q, p):
    a, b, c, d = q
    e, f, g, h = p
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def conjugate(q):
    return (q[0], -q[1], -q[2], -q[3])


def projective_representative(q):
    return q if next(x for x in q if x) > 0 else tuple(-x for x in q)


def modular_rank(matrix, prime):
    rows = [row[:] for row in matrix]
    height = len(rows)
    pivot_row = 0
    for column in range(len(rows[0])):
        pivot = next((i for i in range(pivot_row, height)
                      if rows[i][column]), None)
        if pivot is None:
            continue
        rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
        inverse = pow(rows[pivot_row][column], -1, prime)
        rows[pivot_row] = [entry * inverse % prime for entry in rows[pivot_row]]
        for i in range(pivot_row + 1, height):
            coefficient = rows[i][column]
            if coefficient:
                for j in range(column, len(rows[0])):
                    rows[i][j] = (rows[i][j] -
                                  coefficient * rows[pivot_row][j]) % prime
        pivot_row += 1
        if pivot_row == height:
            break
    return pivot_row


def is_prime(n):
    divisor = 2
    while divisor * divisor <= n:
        if n % divisor == 0:
            return False
        divisor += 1
    return n > 1


def check_bilateral_seed(seed, prime):
    assert is_prime(prime)
    doubled = [tuple(int(2 * v) for v in q) for q in axes]
    orbit = sorted({
        projective_representative(
            quaternion_product(quaternion_product(a, seed), conjugate(b)))
        for a in doubled for b in doubled
    })
    assert len(orbit) == 144
    norm = 16 * sum(x*x for x in seed)
    assert all(sum(x*x for x in q) == norm for q in orbit)
    norm_inv = pow(norm, -1, prime)
    inner = [[sum(x*y for x, y in zip(q, p)) * norm_inv % prime
              for p in orbit] for q in orbit]
    previous = [[1] * len(orbit) for _ in orbit]
    current = [[2 * t % prime for t in row] for row in inner]
    for l in range(13):
        assert modular_rank(previous, prime) == min((l+1)**2, 144)
        previous, current = current, [
            [(2*t*b-a) % prime for t, b, a in zip(tr, br, ar)]
            for tr, br, ar in zip(inner, current, previous)
        ]
    print("Bilateral calibrated orbit: 144 axes; full harmonic ranks through degree 11.")


check_bilateral_seed((1, 3, 7, 11), 1000003)
check_bilateral_seed((1, 2, 3, 5), 10007)


def harmonic_basis_modulo(degree, prime):
    """Harmonic homogeneous extension of monomial Cauchy data at x0=0."""
    from math import factorial

    fac = [factorial(i) % prime for i in range(degree + 1)]
    inv = [pow(x, -1, prime) for x in fac]
    basis = []
    for parity in (0, 1):
        for i in range(degree - parity + 1):
            for j in range(degree - parity - i + 1):
                k = degree - parity - i - j
                terms = []
                for a, b, c in product(range(i//2 + 1), range(j//2 + 1),
                                       range(k//2 + 1)):
                    m = a + b + c
                    coefficient = ((-1)**m * fac[m] * inv[a] * inv[b] * inv[c] *
                                   inv[2*m + parity] * fac[i] * inv[i-2*a] *
                                   fac[j] * inv[j-2*b] * fac[k] * inv[k-2*c]) % prime
                    terms.append((coefficient, (2*m + parity, i-2*a, j-2*b, k-2*c)))
                basis.append(terms)
    assert len(basis) == (degree + 1)**2
    return basis


def harmonic_row(q, degree, basis, prime):
    powers = [[pow(x, i, prime) for i in range(degree + 1)] for x in q]
    return [sum(coefficient * powers[0][a] * powers[1][b] *
                powers[2][c] * powers[3][d]
                for coefficient, (a, b, c, d) in poly) % prime
            for poly in basis]


def incremental_ranks(seeds, degree, prime):
    basis = harmonic_basis_modulo(degree, prime)
    doubled = [tuple(int(2*v) for v in q) for q in axes]
    pivots = {}
    ranks = []
    for seed in seeds:
        orbit = sorted({
            projective_representative(
                quaternion_product(quaternion_product(a, seed), conjugate(b)))
            for a in doubled for b in doubled
        })
        assert len(orbit) == 144
        for q in orbit:
            row = harmonic_row(q, degree, basis, prime)
            for column, pivot in pivots.items():
                coefficient = row[column]
                if coefficient:
                    row = [(a-coefficient*b) % prime for a, b in zip(row, pivot)]
            column = next((j for j, value in enumerate(row) if value), None)
            if column is not None:
                inverse = pow(row[column], -1, prime)
                pivots[column] = [x*inverse % prime for x in row]
        ranks.append(len(pivots))
    return ranks


seeds = ((1, 3, 7, 11), (1, 2, 3, 5), (2, 5, 7, 13), (1, 4, 9, 15))
assert incremental_ranks(seeds, 12, 10007) == [144, 167, 168, 169]
print("Degree 12 cumulative orbit ranks: 144, 167, 168, 169.")
