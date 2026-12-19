#!/usr/bin/env python3
"""Flatness of the logarithmic Hessian metric of Heisenberg orbit arrangements,
of the cyclic Fermat arrangements and of Klein's arrangement of 21 lines.

For hyperplanes with normals a_1, ..., a_r in an n-dimensional space put

    N(x) = prod_k <a_k, x>,   G = Hess(-log N),   T_i = d_i G.

The metric G is flat if and only if T_i G^(-1) T_j is a symmetric matrix for all
i < j, identically in x.  The program evaluates this condition modulo a prime p
with p = 1 (mod 420), so that the roots of unity of order 3, 4, 5, 6 and 7 lie
in the prime field.

The entries of T_i G^(-1) T_j - T_j G^(-1) T_i are rational functions, with
coefficients in a ring of cyclotomic integers, of the point x and of the
parameters of the arrangement; the denominators are products of the linear
forms and of det G.  If an entry is nonzero modulo p at a point where the
linear forms and det G are nonzero modulo p, the entry is nonzero in
characteristic zero and the arrangement is curved.  Vanishing modulo p at the
sample points proves nothing; every arrangement reported as "zero" below is
identified separately.

Section E checks in exact arithmetic of Z[alpha], alpha^2 + alpha + 2 = 0, that
the 21 lines are the mirrors of 21 reflections that permute them, and counts
their multiple points.

Section F accompanies the classification of the orbits of level three over the
complex numbers.  Modulo two primes p = 1 (mod 9) it sorts all orbits by their
number of collinear triples and by the verdict of the test, identifies the
orbits with verdict zero, and checks the identities used in the proof: the
matrices that move the four triangles into each other, the equality of the
orbit form with the dual Hesse form in rescaled coordinates, and the position
of the centroids on the polar conic.
"""

import sys
from itertools import combinations
from math import gcd

LEVEL = 420
SMALL_PRIME_FROM = 400
LARGE_PRIME_FROM = 100000
BOX = 4
NINE_PRIMES = (109, 127)


# ---------------------------------------------------------------- prime fields

def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def first_prime(start):
    """The smallest prime p >= start with p = 1 (mod LEVEL)."""
    p = start + (1 - start) % LEVEL
    while not is_prime(p):
        p += LEVEL
    return p


def root_of_unity(m, p):
    """An element of exact order m modulo p."""
    prime_factors = [q for q in (2, 3, 5, 7) if m % q == 0]
    for g in range(2, p):
        z = pow(g, (p - 1) // m, p)
        if all(pow(z, m // q, p) != 1 for q in prime_factors):
            return z
    raise AssertionError("no root of unity of order %d modulo %d" % (m, p))


def normalize(point, p):
    """The projective point scaled to first nonzero coordinate 1."""
    lead = next(c for c in point if c % p)
    inv = pow(lead, -1, p)
    return tuple(c * inv % p for c in point)


def inverse_matrix(matrix, p):
    n = len(matrix)
    a = [row[:] + [1 if i == j else 0 for j in range(n)] for i, row in enumerate(matrix)]
    for c in range(n):
        pivot = next((r for r in range(c, n) if a[r][c]), None)
        if pivot is None:
            return None
        a[c], a[pivot] = a[pivot], a[c]
        inv = pow(a[c][c], -1, p)
        a[c] = [v * inv % p for v in a[c]]
        for r in range(n):
            if r != c and a[r][c]:
                f = a[r][c]
                a[r] = [(v - f * w) % p for v, w in zip(a[r], a[c])]
    return [row[n:] for row in a]


# ---------------------------------------------------------------- the flatness test

def asymmetry_count(normals, x, p):
    """Number of (i < j, r < c) with (T_i G^-1 T_j)[r][c] != (T_i G^-1 T_j)[c][r] at x.

    Returns None when a linear form or det G vanishes at x.
    """
    n = len(x)
    rng = range(n)
    g = [[0] * n for _ in rng]
    t = [[[0] * n for _ in rng] for _ in rng]
    for a in normals:
        value = sum(ai * xv for ai, xv in zip(a, x)) % p
        if value == 0:
            return None
        inv = pow(value, -1, p)
        r = [ai * inv % p for ai in a]
        for i in rng:
            if r[i] == 0:
                continue
            for j in rng:
                rij = r[i] * r[j] % p
                if rij == 0:
                    continue
                g[i][j] += rij
                tij = t[i][j]
                for k in rng:
                    tij[k] -= 2 * rij * r[k]
    g = [[v % p for v in row] for row in g]
    g_inv = inverse_matrix(g, p)
    if g_inv is None:
        return None
    t = [[[v % p for v in row] for row in ti] for ti in t]
    count = 0
    for i in rng:
        left = [[sum(t[i][r_][k] * g_inv[k][c] for k in rng) % p for c in rng] for r_ in rng]
        for j in range(i + 1, n):
            prod = [[sum(left[r_][k] * t[j][k][c] for k in rng) % p for c in rng] for r_ in rng]
            count += sum(1 for r_ in rng for c in range(r_ + 1, n) if prod[r_][c] != prod[c][r_])
    return count


def sample_points(n, p, seed):
    """An endless deterministic sequence of points of the prime field."""
    state = seed
    while True:
        point = []
        for _ in range(n):
            state = (state * 48271 + 12345) % 2147483647
            point.append(state % p)
        yield point


def classify(normals, p, seed=7, wanted=3):
    """('curved' | 'zero' | 'degenerate', counts at the admissible sample points used).

    Sampling stops at the first nonzero count, or after `wanted` admissible points.
    """
    counts = []
    tried = 0
    for x in sample_points(len(normals[0]), p, seed):
        tried += 1
        c = asymmetry_count(normals, x, p)
        if c is not None:
            counts.append(c)
            if c or len(counts) == wanted:
                break
        if tried == 60:
            break
    if not counts:
        return "degenerate", counts
    return ("curved" if counts[-1] else "zero"), counts


# ---------------------------------------------------------------- Heisenberg orbits

def heisenberg_orbit(origin, p):
    """The m^2 images of the origin under shifts and under x_j -> zeta^(k j) x_j."""
    m = len(origin)
    z = root_of_unity(m, p)
    points = []
    for shift in range(m):
        s = [origin[(j - shift) % m] % p for j in range(m)]
        for k in range(m):
            points.append([pow(z, k * j, p) * s[j] % p for j in range(m)])
    return points


def distinct(points, p):
    return frozenset(normalize(pt, p) for pt in points)


def show_tally(tally):
    for key in sorted(tally):
        print("     %d points, %-10s %d orbits" % (key[0], key[1] + ":", tally[key]))


def section_a(p_large, p_small):
    print("A. level 3: the nine points of a Heisenberg orbit in the plane")
    flat = []
    curved = 0
    for s0 in range(-BOX, BOX + 1):
        for s1 in range(-BOX, BOX + 1):
            for s2 in range(-BOX, BOX + 1):
                origin = (s0, s1, s2)
                lead = next((c for c in origin if c), 0)
                if lead <= 0 or gcd(gcd(abs(s0), abs(s1)), abs(s2)) != 1:
                    continue
                orbit = heisenberg_orbit(origin, p_large)
                kind, _ = classify(orbit, p_large)
                if kind == "curved":
                    curved += 1
                else:
                    flat.append((origin, len(distinct(orbit, p_large)), kind))
    print("   integer origins with coordinates of absolute value at most %d, modulo %d:" % (BOX, p_large))
    for origin, size, kind in flat:
        print("     %-12s %d distinct lines, %s" % (origin, size, kind))
    print("     curved: %d origins" % curved)
    assert flat == [((0, 0, 1), 3, "zero"), ((0, 1, -1), 9, "zero"), ((0, 1, 0), 3, "zero"), ((1, -1, 0), 9, "zero"),
                    ((1, 0, -1), 9, "zero"), ((1, 0, 0), 3, "zero"), ((1, 1, 1), 3, "zero")]
    assert curved == 282

    q = p_small
    w = root_of_unity(3, q)
    seen = bytearray(q * q + q + 1)

    def index(pt):
        if pt[0]:
            return pt[1] * q + pt[2]
        return q * q + pt[2] if pt[1] else q * q + q

    def all_points():
        for y in range(q):
            for z in range(q):
                yield (1, y, z)
        for z in range(q):
            yield (0, 1, z)
        yield (0, 0, 1)

    tally = {}
    zero_orbits = []
    for pt in all_points():
        if seen[index(pt)]:
            continue
        orbit = heisenberg_orbit(pt, q)
        members = distinct(orbit, q)
        for member in members:
            seen[index(member)] = 1
        kind, _ = classify(orbit, q)
        tally[(len(members), kind)] = tally.get((len(members), kind), 0) + 1
        if kind != "curved":
            zero_orbits.append(members)
    print("   all orbits in the plane over the field with %d elements:" % q)
    show_tally(tally)
    flexes = distinct(heisenberg_orbit((0, 1, -1), q), q)
    triangles = [distinct(heisenberg_orbit(v, q), q) for v in ((1, 0, 0), (1, 1, 1), (1, 1, w), (1, 1, w * w % q))]
    assert all(len(tr) == 3 for tr in triangles) and len(set(triangles)) == 4 and len(flexes) == 9
    assert tally == {(3, "zero"): 4, (9, "zero"): 1, (9, "curved"): (q * q + q + 1 - 12) // 9 - 1}
    assert sorted(map(sorted, zero_orbits)) == sorted(map(sorted, triangles + [flexes]))
    assert tally[(9, "curved")] == 19738
    print("   the orbits with verdict zero are the four triangles (1,0,0), (1,1,1), (1,1,w), (1,1,w^2) and the nine flexes")


def section_b(p_small):
    q = p_small
    print("B. level 4: O = (a, b, c, b) with 2 b^4 = a c (a^2 + c^2), all points over the field with %d elements" % q)
    table = {}
    for b in range(q):
        table.setdefault(pow(b, 4, q), []).append(b)
    half = pow(2, -1, q)
    parameters = [(0, 0, 1)]
    for c in range(q):
        target = c * (1 + c * c) % q * half % q
        for b in table.get(target, []):
            parameters.append((1, b, c))
    orbits = {}
    degenerate = set()
    degenerate_points = 0
    for a, b, c in parameters:
        orbit = heisenberg_orbit((a, b, c, b), q)
        members = distinct(orbit, q)
        orbits.setdefault(members, (orbit, (a, b, c)))
        if b == 0 or pow(b, 8, q) == pow(a * c, 4, q):
            degenerate.add(members)
            degenerate_points += 1
        else:
            lam = b * b * pow(a * c, -1, q) % q
            for x in orbit:
                assert (x[0] * x[0] + x[2] * x[2] - 2 * lam * x[1] * x[3]) % q == 0
                assert (x[1] * x[1] + x[3] * x[3] - 2 * lam * x[0] * x[2]) % q == 0
    tally = {}
    zero = []
    for members, (orbit, parameter) in orbits.items():
        kind, _ = classify(orbit, q)
        tally[(len(members), kind)] = tally.get((len(members), kind), 0) + 1
        if kind != "curved":
            zero.append((parameter, len(members), kind))
    assert all(size == 4 and kind == "zero" for _, size, kind in zero)
    print("   %d points of the parameter curve, %d distinct orbits:" % (len(parameters), len(orbits)))
    show_tally(tally)
    assert len(parameters) == 392 and tally == {(4, "zero"): 4, (16, "curved"): 96}
    assert degenerate == {members for members in orbits if len(members) == 4} and degenerate_points == 8
    print("   the orbits with verdict zero are the four orbits with b = 0 or lambda^4 = 1, lambda = b^2 / (a c); they have four points")


def section_c(p_small):
    q = p_small
    print("C. level 5: O = (0, a, b, -b, -a), all points (a : b) over the field with %d elements" % q)
    tally = {}
    zero = []
    for a, b in [(1, b) for b in range(q)] + [(0, 1)]:
        orbit = heisenberg_orbit((0, a, b, -b, -a), q)
        members = distinct(orbit, q)
        for x in orbit:
            for i in range(5):
                value = (a * b * x[i] * x[i] + b * b * x[(i + 1) % 5] * x[(i - 1) % 5]
                         - a * a * x[(i + 2) % 5] * x[(i - 2) % 5])
                assert value % q == 0
        kind, _ = classify(orbit, q)
        tally[(len(members), kind)] = tally.get((len(members), kind), 0) + 1
        if kind != "curved":
            zero.append(((a, b), len(members), kind))
    show_tally(tally)
    assert tally == {(25, "curved"): q + 1} and not zero
    assert distinct(heisenberg_orbit((0, 0, 1, -1, 0), q), q) == distinct(cyclic_fermat(5, q), q)
    assert distinct(heisenberg_orbit((0, 1, -1), q), q) == distinct(cyclic_fermat(3, q), q)
    print("   every member is curved; (a : b) = (0 : 1) is the cyclic Fermat arrangement with m = 5")


# ---------------------------------------------------------------- cyclic Fermat arrangements

def cyclic_fermat(m, p):
    """Normals of prod_{j mod m} (x_j^m - x_{j+1}^m)."""
    z = root_of_unity(m, p)
    normals = []
    for j in range(m):
        for k in range(m):
            v = [0] * m
            v[j] = 1
            v[(j + 1) % m] = -pow(z, k, p) % p
            normals.append(v)
    return normals


def section_d(p_large):
    print("D. cyclic Fermat arrangements prod_j (x_j^m - x_(j+1)^m), j modulo m, modulo %d" % p_large)
    verdicts = {}
    for m in (3, 4, 5, 6):
        kind, counts = classify(cyclic_fermat(m, p_large), p_large)
        verdicts[m] = (kind, counts)
        pairs = (m * (m - 1) // 2) ** 2
        print("   m = %d: %2d hyperplanes, %s, asymmetric pairs %s of %d" % (m, m * m, kind, counts, pairs))
    assert verdicts == {3: ("zero", [0, 0, 0]), 4: ("curved", [36]), 5: ("curved", [70]), 6: ("curved", [111])}


# ---------------------------------------------------------------- Klein's arrangement

ZERO = (0, 0)


def za_mul(x, y):
    """(a + b alpha)(c + d alpha) with alpha^2 = -alpha - 2."""
    a, b = x
    c, d = y
    return (a * c - 2 * b * d, a * d + b * c - b * d)


def za_conj(x):
    """Complex conjugation: alpha -> -1 - alpha."""
    return (x[0] - x[1], -x[1])


def za_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def za_sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def za_cross(u, v):
    return tuple(za_sub(za_mul(u[(i + 1) % 3], v[(i + 2) % 3]), za_mul(u[(i + 2) % 3], v[(i + 1) % 3])) for i in range(3))


def za_parallel(u, v):
    return all(c == ZERO for c in za_cross(u, v))


def hermitian(u, v):
    total = ZERO
    for ui, vi in zip(u, v):
        total = za_add(total, za_mul(ui, za_conj(vi)))
    return total


def klein_roots():
    one, alpha = (1, 0), (0, 1)
    roots = []
    for i in range(3):
        v = [ZERO] * 3
        v[i] = one
        roots.append(tuple(v))
    for i, j in ((0, 1), (0, 2), (1, 2)):
        for sign in (1, -1):
            v = [ZERO] * 3
            v[i] = one
            v[j] = (sign, 0)
            roots.append(tuple(v))
    for pos in range(3):
        rest = [k for k in range(3) if k != pos]
        for s1 in (1, -1):
            for s2 in (1, -1):
                v = [ZERO] * 3
                v[pos] = alpha
                v[rest[0]] = (s1, 0)
                v[rest[1]] = (s2, 0)
                roots.append(tuple(v))
    return roots


def reflection_matrix(r, b, p):
    """The reflection v -> v - 2 <v, r> / <r, r> r modulo p, with alpha -> b."""
    rv = [(c[0] + c[1] * b) % p for c in r]
    rc = [(za_conj(c)[0] + za_conj(c)[1] * b) % p for c in r]
    factor = 2 * pow(sum(x * y for x, y in zip(rv, rc)) % p, -1, p) % p
    return tuple(tuple(((1 if i == j else 0) - factor * rv[i] * rc[j]) % p for j in range(3)) for i in range(3))


def generated_group(generators, p, limit=5000):
    identity = tuple(tuple(1 if i == j else 0 for j in range(3)) for i in range(3))
    group = {identity}
    frontier = [identity]
    while frontier:
        new = []
        for m in frontier:
            for s in generators:
                prod = tuple(tuple(sum(m[i][k] * s[k][j] for k in range(3)) % p for j in range(3)) for i in range(3))
                if prod not in group:
                    group.add(prod)
                    new.append(prod)
        assert len(group) <= limit
        frontier = new
    return group


def section_e(p_large):
    print("E. Klein's arrangement: the lines sum_i conj(r_i) x_i = 0 for r = e_i, e_i +- e_j and (alpha, +-1, +-1), alpha in any position")
    roots = klein_roots()
    assert len(roots) == 21
    assert all(not za_parallel(roots[i], roots[j]) for i in range(21) for j in range(i + 1, 21))
    images = 0
    for r in roots:
        norm = hermitian(r, r)
        assert norm[1] == 0 and norm[0] > 0
        permutation = []
        for v in roots:
            coefficient = hermitian(v, r)
            twice = (2 * coefficient[0], 2 * coefficient[1])
            image = tuple(za_sub((norm[0] * vi[0], norm[0] * vi[1]), za_mul(twice, ri)) for vi, ri in zip(v, r))
            hits = [k for k, other in enumerate(roots) if za_parallel(image, other)]
            assert len(hits) == 1
            permutation.append(hits[0])
            images += 1
        assert sorted(permutation) == list(range(21))
    print("   each of the 21 reflections permutes the 21 lines (%d images, exact in Z[alpha])" % images)
    lines = [tuple(za_conj(c) for c in r) for r in roots]
    points = []
    for i in range(21):
        for j in range(i + 1, 21):
            pt = za_cross(lines[i], lines[j])
            assert any(c != ZERO for c in pt)
            for entry in points:
                if za_parallel(entry[0], pt):
                    entry[1].update((i, j))
                    break
            else:
                points.append([pt, {i, j}])
    multiplicities = {}
    for _, through in points:
        multiplicities[len(through)] = multiplicities.get(len(through), 0) + 1
    print("   points on exactly k lines: %s" % ", ".join("k = %d: %d" % kv for kv in sorted(multiplicities.items())))
    z = root_of_unity(7, p_large)
    beta = (z + z * z + pow(z, 4, p_large)) % p_large
    assert (beta * beta + beta + 2) % p_large == 0
    group = generated_group([reflection_matrix(r, beta, p_large) for r in roots], p_large)
    scalars = sum(1 for m in group if all(m[i][j] == (m[0][0] if i == j else 0) for i in range(3) for j in range(3)))
    print("   the reductions of the 21 reflections modulo %d generate a group of order %d with %d scalar matrices"
          % (p_large, len(group), scalars))
    assert len(group) == 336 and scalars == 2
    verdicts = []
    for b in (beta, (-1 - beta) % p_large):
        reduced = [[(c[0] + c[1] * b) % p_large for c in line] for line in lines]
        kind, counts = classify(reduced, p_large)
        verdicts.append((kind, counts))
        print("   alpha -> %6d modulo %d: %s, asymmetric pairs %s of 9" % (b, p_large, kind, counts))
    assert multiplicities == {3: 28, 4: 21} and verdicts == [("curved", [9]), ("curved", [9])]


# ---------------------------------------------------------------- level three, all orbits

def det3(a, b, c, p):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0])) % p


def mat_mul(a, b, p):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) % p for j in range(3)] for i in range(3)]


def mat_vec(a, v, p):
    return tuple(sum(a[i][k] * v[k] for k in range(3)) % p for i in range(3))


def plane_points(p):
    """The points of the projective plane over the prime field, first nonzero coordinate 1."""
    for y in range(p):
        for z in range(p):
            yield (1, y, z)
    for z in range(p):
        yield (0, 1, z)
    yield (0, 0, 1)


def level_three_tally(q):
    """Orbits of the plane over the field with q elements by (points, collinear triples, verdict)."""
    seen = set()
    tally = {}
    zero_nine = []
    for pt in plane_points(q):
        if pt in seen:
            continue
        orbit = heisenberg_orbit(pt, q)
        members = distinct(orbit, q)
        seen |= members
        kind, _ = classify(orbit, q)
        triples = sum(1 for triple in combinations(sorted(members), 3) if det3(*triple, q) == 0)
        key = (len(members), triples, kind)
        tally[key] = tally.get(key, 0) + 1
        if kind == "zero" and len(members) == 9:
            zero_nine.append(members)
    return tally, zero_nine


def dual_hesse_form(y, p):
    a, b, c = (pow(v, 3, p) for v in y)
    return (a - b) * (b - c) * (c - a) % p


def polar_conic_lines(q, lam):
    """On x^3 + y^3 + z^3 = 3 lam x y z over the field with q elements: (points, Q, lines through Q checked).

    For the first point Q off the coordinate triangle and every line through Q with two further points A, B of the
    curve, the centroid of A and B in a chart with Q at infinity lies on the polar conic of Q.
    """
    def cubic(x):
        return (pow(x[0], 3, q) + pow(x[1], 3, q) + pow(x[2], 3, q) - 3 * lam * x[0] * x[1] * x[2]) % q

    def gradient(x):
        return ((3 * x[0] * x[0] - 3 * lam * x[1] * x[2]) % q, (3 * x[1] * x[1] - 3 * lam * x[0] * x[2]) % q,
                (3 * x[2] * x[2] - 3 * lam * x[0] * x[1]) % q)

    assert pow(lam, 3, q) != 1
    curve = [pt for pt in plane_points(q) if cubic(pt) == 0]
    origin = next(pt for pt in curve if pt[0] * pt[1] * pt[2] % q)
    hessian = [[6 * origin[0], -3 * lam * origin[2], -3 * lam * origin[1]],
               [-3 * lam * origin[2], 6 * origin[1], -3 * lam * origin[0]],
               [-3 * lam * origin[1], -3 * lam * origin[0], 6 * origin[2]]]
    assert det3(hessian[0], hessian[1], hessian[2], q) != 0
    lines = 0
    for a, b in combinations([pt for pt in curve if pt != origin], 2):
        if det3(origin, a, b, q):
            continue
        for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1), (1, 2, 3)):
            z = ((origin[1] * v[2] - origin[2] * v[1]) % q, (origin[2] * v[0] - origin[0] * v[2]) % q,
                 (origin[0] * v[1] - origin[1] * v[0]) % q)
            za = sum(x * y for x, y in zip(a, z)) % q
            zb = sum(x * y for x, y in zip(b, z)) % q
            if za and zb:
                break
        centroid = tuple((x * pow(za, -1, q) + y * pow(zb, -1, q)) % q for x, y in zip(a, b))
        assert sum(x * y for x, y in zip(origin, gradient(centroid))) % q == 0
        lines += 1
    return len(curve), origin, lines


def section_f(primes):
    print("F. level 3: all orbits modulo primes congruent to 1 modulo 9, by collinear triples")
    expected = {109: {(3, 0, "zero"): 4, (9, 0, "curved"): 1110, (9, 3, "curved"): 132, (9, 9, "curved"): 80,
                      (9, 12, "zero"): 9},
                127: {(3, 0, "zero"): 4, (9, 0, "curved"): 1560, (9, 3, "curved"): 156, (9, 9, "curved"): 80,
                      (9, 12, "zero"): 9}}
    identity = [[int(i == j) for j in range(3)] for i in range(3)]
    for q in primes:
        assert is_prime(q) and q % 9 == 1
        w = root_of_unity(3, q)
        shift = [[1 if j == (k + 1) % 3 else 0 for k in range(3)] for j in range(3)]
        shift_inverse = [[shift[k][j] for k in range(3)] for j in range(3)]
        clock = [[pow(w, j, q) if j == k else 0 for k in range(3)] for j in range(3)]
        fourier = [[pow(w, j * k, q) for k in range(3)] for j in range(3)]
        fourier_inverse = [[pow(w, -j * k % 3, q) for k in range(3)] for j in range(3)]
        twist = [[(1, 1, w)[j] if j == k else 0 for k in range(3)] for j in range(3)]
        assert mat_mul(fourier, shift, q) == mat_mul(clock, fourier, q)
        assert mat_mul(fourier, clock, q) == mat_mul(shift_inverse, fourier, q)
        assert mat_mul(twist, clock, q) == mat_mul(clock, twist, q)
        assert mat_mul(twist, shift, q) == [[w * w * v % q for v in row]
                                            for row in mat_mul(clock, mat_mul(shift, twist, q), q)]
        assert mat_mul(fourier, fourier_inverse, q) == [[3 * v % q for v in row] for row in identity]
        probe = (2, 3, 5)
        group = [mat_mul(tk, si, q) for si in (identity, shift, mat_mul(shift, shift, q))
                 for tk in (identity, clock, mat_mul(clock, clock, q))]
        assert distinct(heisenberg_orbit(probe, q), q) == frozenset(normalize(mat_vec(m, probe, q), q) for m in group)

        tally, zero_nine = level_three_tally(q)
        print("   modulo %d:" % q)
        for key in sorted(tally):
            print("     %d points, %2d collinear triples, %-7s %d orbits" % (key + (tally[key],)))
        assert tally == expected[q]
        assert tally[(9, 3, "curved")] == 4 * (3 * (q - 1) - 27) // 9
        assert sum(key[0] * count for key, count in tally.items()) == q * q + q + 1

        ninth = [a for a in range(1, q) if pow(a, 9, q) == q - 1 and pow(a, 3, q) != q - 1]
        special = {normalize(v, q) for a in ninth for v in ((1, a, 0), (a, 0, 1), (0, 1, a))}
        on_triangles = set(special)
        move = fourier_inverse
        for _ in range(3):
            on_triangles |= {normalize(mat_vec(move, v, q), q) for v in special}
            move = mat_mul(twist, move, q)
        flexes = distinct(heisenberg_orbit((0, 1, -1), q), q)
        assert len(ninth) == 6 and len(special) == 18 and len(on_triangles) == 72 and len(flexes) == 9
        assert set().union(*zero_nine) == on_triangles | flexes
        print("     the nine orbits of nine points with verdict zero: the flexes and the orbits of the %d points" % len(on_triangles))
        print("     (1:a:0), (a:0:1), (0:1:a), a^9 = -1, a^3 != -1, and of their images on the other three triangles")

        for a in ninth:
            c = pow(a, 3, q)
            beta = next(b for b in range(1, q) if pow(b, 3, q) == -c % q)
            gamma = next(g for g in range(1, q) if pow(g, 3, q) == c * c % q)
            orbit = heisenberg_orbit((1, a, 0), q)
            ratios = set()
            used = 0
            for xi in sample_points(3, q, 11):
                value = 1
                for point in orbit:
                    value = value * sum(pi * xv for pi, xv in zip(point, xi)) % q
                hesse = dual_hesse_form((xi[0], beta * xi[1] % q, gamma * xi[2] % q), q)
                if value and hesse:
                    ratios.add(value * pow(hesse, -1, q) % q)
                    used += 1
                if used == 6:
                    break
            assert used == 6 and len(ratios) == 1
        print("     N_O / C_9(xi_0, beta xi_1, gamma xi_2) is constant at 6 sample points for each of the 6 values of a")

        size, origin, lines = polar_conic_lines(q, 2)
        print("     cubic with lambda = 2: %d points; centroids on the polar conic of %s for %d lines"
              % (size, origin, lines))
        assert (size, origin, lines) == {109: (99, (1, 2, 3), 48), 127: (135, (1, 2, 3), 66)}[q]


def main():
    p_small = first_prime(SMALL_PRIME_FROM)
    p_large = first_prime(LARGE_PRIME_FROM)
    print("primes: %d and %d, both congruent to 1 modulo %d" % (p_small, p_large, LEVEL))
    assert (p_small, p_large) == (421, 100801)
    section_a(p_large, p_small)
    section_b(p_small)
    section_c(p_small)
    section_d(p_large)
    section_e(p_large)
    section_f(NINE_PRIMES)
    print("all checks passed")


if __name__ == "__main__":
    sys.exit(main())
