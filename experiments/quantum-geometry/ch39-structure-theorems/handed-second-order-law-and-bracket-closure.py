#!/usr/bin/env python3
"""Finite checks for the handed second-order law on S^3 and for Lie algebras in
which X, Y, [X,Y] always span a subalgebra.

Sections 1, 2, 4, 5 and 6 use integers and Fractions only.  Section 3 evaluates
the law with its logarithm and exponential in floating point, with the
tolerance TOL.  Random samples come from a generator with a fixed seed.  The
statements and the proofs are in handed-second-order-law-and-bracket-closure.md.

Run: python3 experiments/quantum-geometry/ch39-structure-theorems/handed-second-order-law-and-bracket-closure.py
"""
import math
import random
import sys
from fractions import Fraction as F
from itertools import combinations, product

CHECKS = 0
FAILURES = 0
RND = random.Random(20261223)
TOL = 1e-9


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


class Bad(list):
    """Collects the first few exceptions to a statement; [] means none."""

    def test(self, ok, case):
        if not ok and len(self) < 3:
            self.append(case)


# --------------------------------------------------------------------------
# Quaternions and vectors, for any scalar type
# --------------------------------------------------------------------------

def mul(a, b):
    w, x, y, z = a
    p, q, r, s = b
    return (w * p - x * q - y * r - z * s, w * q + x * p + y * s - z * r,
            w * r - x * s + y * p + z * q, w * s + x * r - y * q + z * p)


def conj(a):
    return (a[0], -a[1], -a[2], -a[3])


def heap(x, y, z):
    """[x,y,z] = x y^{-1} z for unit quaternions."""
    return mul(mul(x, conj(y)), z)


def lin(*terms):
    return tuple(sum(c * v[i] for c, v in terms) for i in range(len(terms[0][1])))


def dot(a, b):
    return sum(p * q for p, q in zip(a, b))


def det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def star(a, b, c):
    """The vector N with <N, v> = det(a, b, c, v) for all v."""
    out = []
    for i in range(4):
        idx = [j for j in range(4) if j != i]
        out.append((-1) ** (3 + i) * det3([[r[j] for j in idx] for r in (a, b, c)]))
    return tuple(out)


def det4(a, b, c, d):
    return dot(star(a, b, c), d)


def rank(rows):
    a = [list(map(F, r)) for r in rows]
    if not a:
        return 0
    r = 0
    for c in range(len(a[0])):
        p = next((i for i in range(r, len(a)) if a[i][c] != 0), None)
        if p is None:
            continue
        a[r], a[p] = a[p], a[r]
        for i in range(r + 1, len(a)):
            if a[i][c] != 0:
                q = a[i][c] / a[r][c]
                a[i] = [x - q * y for x, y in zip(a[i], a[r])]
        r += 1
        if r == len(a):
            break
    return r


def rat_unit():
    """A rational unit quaternion: r^2/|r|^2 for a random integer quaternion r."""
    while True:
        r = tuple(F(RND.randint(-5, 5)) for _ in range(4))
        n = dot(r, r)
        if n:
            return tuple(t / n for t in mul(r, r))


def rat_angle():
    """(cos t, sin t) rational with 0 < t < pi."""
    while True:
        a, b = RND.randint(-7, 7), RND.randint(1, 7)
        s = F(2 * a * b, a * a + b * b)
        if s != 0:
            return F(b * b - a * a, a * a + b * b), abs(s)


BASIS = [tuple(F(int(i == k)) for i in range(4)) for k in range(4)]


def random_isometry(sign):
    """z -> p z q (determinant 1) or z -> p z* q (determinant -1)."""
    p, q = rat_unit(), rat_unit()
    if sign > 0:
        return lambda z: mul(mul(p, z), q)
    return lambda z: mul(mul(p, conj(z)), q)


# --------------------------------------------------------------------------
# 1. The law, its mirror image and the transports, exactly
# --------------------------------------------------------------------------

def check_law_exact():
    names = ["x_free = 2 cos(theta) x0 - x-",
             "Theorem 1: F = cos(phi) x_free + sin(phi)(cos(theta) n + sin(theta) nu)",
             "Theorem 1: the reversed law has -nu in place of nu",
             "sin(theta) nu is the star of x-, x0, n",
             "Theorem 1: a map of determinant -1 carries F to the reversed law",
             "Theorem 1: a map of determinant 1 carries F to F",
             "Theorem 4: [x0, exp(-Omega) at x-, x0] = cos(phi) x_free + sin(phi) n",
             "Theorem 4: the one-transfer law commutes with maps of determinant -1",
             "Theorem 4: left and right transport turn the orthogonal plane by theta and -theta",
             "Theorem 4: Levi-Civita transport fixes the orthogonal plane"]
    bad = [Bad() for _ in names]
    total = 400
    for _ in range(total):
        x0, g = rat_unit(), rat_unit()
        wh = mul(mul(g, BASIS[1]), conj(g))              # two orthonormal imaginary units
        nh = mul(mul(g, BASIS[2]), conj(g))
        (c, s), (cp, sp) = rat_angle(), rat_angle()      # cos, sin of theta and of phi
        if RND.random() < 0.5:
            sp = -sp                                     # phi may exceed pi
        n, nu = mul(nh, x0), mul(mul(wh, nh), x0)
        xm = lin((c, x0), (-s, mul(wh, x0)))
        e = lin((cp, x0), (sp, n))                       # exp_{x0}(Omega)
        xf = heap(x0, xm, x0)
        law, rev = heap(xf, x0, e), heap(e, x0, xf)
        bad[0].test(xf == lin((2 * c, x0), (-1, xm)), x0)
        bad[1].test(law == lin((cp, xf), (sp * c, n), (sp * s, nu)), x0)
        bad[2].test(rev == lin((cp, xf), (sp * c, n), (-sp * s, nu)), x0)
        bad[3].test(star(xm, x0, n) == tuple(s * t for t in nu), x0)
        for sign, k, target in ((-1, 4, rev), (1, 5, law)):
            t = random_isometry(sign)
            bad[k].test(det4(*[t(b) for b in BASIS]) == sign
                        and heap(heap(t(x0), t(xm), t(x0)), t(x0), t(e)) == t(target), x0)
        em = lin((cp, xm), (-sp, n))                     # exp_{x-}(-Omega)
        sym = heap(x0, em, x0)
        bad[6].test(sym == lin((cp, xf), (sp, n)), x0)
        t = random_isometry(-1)
        bad[7].test(heap(t(x0), t(em), t(x0)) == t(sym), x0)
        bad[8].test(heap(xf, x0, n) == lin((c, n), (s, nu))
                    and heap(n, x0, xf) == lin((c, n), (-s, nu)), x0)
        # Levi-Civita transport from x0 to q = m x0^{-1} m, m the midpoint
        m = lin((c, x0), (s, mul(wh, x0)))
        q = heap(m, x0, m)

        def mid(v):
            return mul(mul(mul(m, conj(x0)), v), mul(conj(x0), m))
        u, c2, s2 = mul(wh, x0), c * c - s * s, 2 * c * s
        bad[9].test(mid(n) == n and mid(nu) == nu and mid(u) == lin((c2, u), (-s2, x0))
                    and q == lin((c2, x0), (s2, u)), x0)
    for name, b in zip(names, bad):
        check("%s, %d rational configurations" % (name, total), b, [])

    bad = Bad()
    for _ in range(100):
        o, x, y, z = [rat_unit() for _ in range(4)]

        def j(v):
            return heap(o, v, o)
        bad.test(j(heap(x, y, z)) == heap(j(z), j(y), j(x)) and dot(j(x), j(y)) == dot(x, y)
                 and j(j(x)) == x, (o, x, y, z))
    check("Proposition 3: x -> [o,x,o] reverses the transfer and keeps the reading, 100 samples",
          bad, [])


# --------------------------------------------------------------------------
# 2. The star of three vectors
# --------------------------------------------------------------------------

def check_star():
    bad, bad2, bad3 = Bad(), Bad(), Bad()
    total = 300
    for _ in range(total):
        a, b, c = rat_unit(), rat_unit(), rat_unit()
        st = star(a, b, c)
        bad.test(dot(st, st) == det3([[dot(u, v) for v in (a, b, c)] for u in (a, b, c)]), (a, b, c))
        bad2.test(all(dot(st, v) == 0 for v in (a, b, c)), (a, b, c))
        for sign in (1, -1):
            t = random_isometry(sign)
            bad3.test(star(t(a), t(b), t(c)) == tuple(sign * v for v in t(st)), (sign, a, b, c))
    check("|*(a,b,c)|^2 is the Gram determinant, %d triples" % total, bad, [])
    check("*(a,b,c) is orthogonal to a, b, c, %d triples" % total, bad2, [])
    check("*(Qa,Qb,Qc) = det(Q) Q *(a,b,c), %d triples, both signs" % total, bad3, [])


# --------------------------------------------------------------------------
# 3. The complete law in floating point
# --------------------------------------------------------------------------

def norm(v):
    return math.sqrt(dot(v, v))


def log_at(p, q):
    c = dot(p, q)
    t = lin((1.0, q), (-c, p))
    n = norm(t)
    return tuple(math.atan2(n, c) * v / n for v in t)


def exp_at(p, v):
    n = norm(v)
    return p if n == 0 else lin((math.cos(n), p), (math.sin(n) / n, v))


def omega(xm, x0, y, eta):
    w, c = tuple(-t for t in log_at(x0, xm)), log_at(x0, y)
    return lin((eta * dot(w, w), c), (-eta * dot(w, c), w))


def law_f(xm, x0, y, eta):
    return heap(heap(x0, xm, x0), x0, exp_at(x0, omega(xm, x0, y, eta)))


def law_r(xm, x0, y, eta):
    return heap(exp_at(x0, omega(xm, x0, y, eta)), x0, heap(x0, xm, x0))


def law_s(xm, x0, y, eta):
    return heap(x0, exp_at(xm, tuple(-t for t in omega(xm, x0, y, eta))), x0)


def coefficients(xm, x0, y, eta):
    """alpha, beta, gamma, delta, psi of Theorem 1 from the three inner products."""
    a, b, e = dot(xm, x0), dot(x0, y), dot(xm, y)
    d = 1 - a * a - b * b - e * e + 2 * a * b * e
    st, th, ch = math.sqrt(1 - a * a), math.acos(a), math.acos(b)
    psi = eta * th * th * ch * math.sqrt(d) / (st * math.sin(ch))
    de, cp = st * math.sin(psi) / math.sqrt(d), math.cos(psi)
    return (-cp + de * a * (a * b - e) / (1 - a * a),
            2 * a * cp + de * a * (a * e - b) / (1 - a * a), a * de, de, psi)


def close(u, v, tol=TOL):
    return max(abs(p - q) for p, q in zip(u, v)) < tol


def check_law_float():
    names = ["F has the coefficients alpha, beta, gamma, delta",
             "the reversed law has alpha, beta, gamma, -delta",
             "F commutes with maps of determinant 1",
             "maps of determinant -1 carry F to the reversed law",
             "the one-transfer law commutes with maps of both determinants",
             "sine of the distance of F from the great 2-sphere is sin(theta)|sin(phi)|",
             "|F - F^rev| = 2 sin(theta)|sin(phi)|",
             "the one-transfer law stays in the great 2-sphere"]
    bad = [Bad() for _ in names]
    largest, total = 0.0, 500

    def unit():
        v = tuple(RND.gauss(0, 1) for _ in range(4))
        return tuple(t / norm(v) for t in v)

    for _ in range(total):
        xm, x0, y, p, q = [unit() for _ in range(5)]
        eta = RND.uniform(-1.5, 1.5)
        f, r, s = law_f(xm, x0, y, eta), law_r(xm, x0, y, eta), law_s(xm, x0, y, eta)
        st = star(xm, x0, y)
        al, be, ga, de, psi = coefficients(xm, x0, y, eta)
        bad[0].test(close(f, lin((al, xm), (be, x0), (ga, y), (de, st))), (xm, x0, y, eta))
        bad[1].test(close(r, lin((al, xm), (be, x0), (ga, y), (-de, st))), (xm, x0, y, eta))

        def rot(z):
            return mul(mul(p, z), q)

        def ref(z):
            return mul(mul(p, conj(z)), q)
        bad[2].test(close(law_f(rot(xm), rot(x0), rot(y), eta), rot(f)), (xm, x0, y, eta))
        image = law_f(ref(xm), ref(x0), ref(y), eta)
        bad[3].test(close(image, ref(r)), (xm, x0, y, eta))
        largest = max(largest, max(abs(u - v) for u, v in zip(image, ref(f))))
        bad[4].test(close(law_s(rot(xm), rot(x0), rot(y), eta), rot(s))
                    and close(law_s(ref(xm), ref(x0), ref(y), eta), ref(s)), (xm, x0, y, eta))
        sine = math.sqrt(1 - dot(xm, x0) ** 2) * abs(math.sin(psi))
        bad[5].test(abs(abs(dot(f, st)) / norm(st) - sine) < TOL, (xm, x0, y, eta))
        bad[6].test(abs(norm(lin((1, f), (-1, r))) - 2 * sine) < TOL, (xm, x0, y, eta))
        bad[7].test(abs(dot(s, st)) / norm(st) < TOL, (xm, x0, y, eta))
    for name, b in zip(names, bad):
        check("%s, %d triples, tolerance %g" % (name, total, TOL), b, [])
    check("some sampled mirror image differs from F by more than 1.5 in a coordinate",
          largest > 1.5, True)

    def triple(theta, r):
        """x-, x0, y with step theta and context at distance r orthogonal to the step."""
        return ((math.cos(theta), -math.sin(theta), 0.0, 0.0), (1.0, 0.0, 0.0, 0.0),
                (math.cos(r), 0.0, math.sin(r), 0.0))
    t = triple(2.0, math.pi / 4)
    check("eta = 1, theta = 2, |c_perp| = pi/4: phi = pi and F = -x_free",
          abs(norm(omega(*t, 1.0)) - math.pi) < TOL
          and close(law_f(*t, 1.0), tuple(-v for v in heap(t[1], t[0], t[1]))), True)
    eta = 1.01 / math.pi ** 2
    side = (math.pi / eta) ** (1 / 3)
    t = triple(side, side)
    check("eta = 1.01/pi^2: theta = |c_perp| = %.4f < pi gives phi = pi and F = -x_free" % side,
          side < math.pi and abs(norm(omega(*t, eta)) - math.pi) < TOL
          and close(law_f(*t, eta), tuple(-v for v in heap(t[1], t[0], t[1]))), True)

    # worked example of the book: step 60 degrees, context 45 degrees, right angle, eta = 1
    th = math.pi / 3
    xm, x0 = (1.0, 0.0, 0.0, 0.0), (math.cos(th), math.sin(th), 0.0, 0.0)
    y = mul(x0, (math.cos(math.pi / 4), 0.0, math.sin(math.pi / 4), 0.0))
    f, st = law_f(xm, x0, y, 1.0), star(xm, x0, y)
    check("worked example of the book, eight decimals", [round(v, 8) for v in f],
          [-0.32573138, 0.56418329, -0.37934031, 0.65703669])
    dist = math.asin(abs(dot(f, st)) / norm(st))
    check("worked example: distance from the great 2-sphere is arcsin(sqrt(3)/2 sin(pi^3/36)) = 41.0743 degrees",
          (abs(dist - math.asin(math.sin(th) * math.sin(math.pi ** 3 / 36))) < TOL,
           round(math.degrees(dist), 4)), (True, 41.0743))


# --------------------------------------------------------------------------
# 4. Lie algebras given by integer structure constants
# --------------------------------------------------------------------------

class Lie:
    """Structure constants as {(i, j): {k: c}} with both orders of i, j."""

    def __init__(self, n, table):
        self.n, self.c = n, {}
        for (i, j), v in table.items():
            v = {k: t for k, t in v.items() if t}
            if v:
                self.c[i, j] = v
                self.c[j, i] = {k: -t for k, t in v.items()}

    def br(self, x, y):
        out = [0] * self.n
        for (i, j), v in self.c.items():
            t = x[i] * y[j]
            if t:
                for k, s in v.items():
                    out[k] += t * s
        return out

    def jacobi(self):
        e = [[int(i == k) for i in range(self.n)] for k in range(self.n)]
        return all(not any(p + q + r for p, q, r in
                           zip(self.br(a, self.br(b, c)), self.br(b, self.br(c, a)),
                               self.br(c, self.br(a, b)))) for a, b, c in combinations(e, 3))

    def closed(self, x, y):
        z = self.br(x, y)
        s = [x, y, z]
        return rank(s + [self.br(x, z), self.br(y, z)]) == rank(s)

    def space_closed(self, u):
        w = u + [self.br(a, b) for a, b in combinations(u, 2)]
        return rank(w + [self.br(a, b) for a, b in combinations(w, 2)]) == rank(w)

    def vector(self, size):
        return [RND.randint(-size, size) for _ in range(self.n)]


def direct_sum(a, b):
    t = {k: v for k, v in a.c.items() if k[0] < k[1]}
    t.update({(i + a.n, j + a.n): {k + a.n: s for k, s in v.items()}
              for (i, j), v in b.c.items() if i < j})
    return Lie(a.n + b.n, t)


def extension(d, base):
    """R t acting on the algebra base by the matrix d (columns are images)."""
    t = {(i + 1, j + 1): {k + 1: s for k, s in v.items()}
         for (i, j), v in base.c.items() if i < j}
    for j in range(base.n):
        t[0, j + 1] = {i + 1: d[i][j] for i in range(base.n)}
    return Lie(base.n + 1, t)


def diagonal(*entries):
    return [[entries[i] if i == j else 0 for j in range(len(entries))] for i in range(len(entries))]


def matrix_algebra(basis):
    """Structure constants of the span of integer matrices, solved exactly."""
    flat = [[t for row in b for t in row] for b in basis]
    n, size = len(basis), len(basis[0])
    pivots, rows = [], [[F(flat[j][i]) for j in range(n)] + [i] for i in range(size * size)]
    for i in range(size * size):                         # choose n independent coordinates
        if rank([rows[k][:n] for k in pivots] + [rows[i][:n]]) == len(pivots) + 1:
            pivots.append(i)
    table = {}
    for i, j in combinations(range(n), 2):
        a, b = basis[i], basis[j]
        com = [sum(a[p][r] * b[r][q] - b[p][r] * a[r][q] for r in range(size))
               for p in range(size) for q in range(size)]
        m = [rows[k][:n] + [F(com[k])] for k in pivots]
        for c in range(n):
            p = next(r for r in range(c, n) if m[r][c] != 0)
            m[c], m[p] = m[p], m[c]
            m[c] = [t / m[c][c] for t in m[c]]
            for r in range(n):
                if r != c and m[r][c]:
                    m[r] = [s - m[r][c] * t for s, t in zip(m[r], m[c])]
        sol = [m[c][n] for c in range(n)]
        if [sum(s * v[q] for s, v in zip(sol, flat)) for q in range(size * size)] != com \
                or any(s.denominator != 1 for s in sol):
            raise ValueError("the matrices do not span an integral Lie algebra")
        table[i, j] = {k: int(s) for k, s in enumerate(sol)}
    return Lie(n, table)


def unit_matrix(n, i, j):
    return [[int((p, q) == (i, j)) for q in range(n)] for p in range(n)]


def minus(a, b):
    return [[s - t for s, t in zip(p, q)] for p, q in zip(a, b)]


def affine(gens, n):
    """The algebra generated by gens acting on R^n, together with R^n."""
    padded = [[row + [0] for row in g] + [[0] * (n + 1)] for g in gens]
    return matrix_algebra(padded + [unit_matrix(n + 1, i, n) for i in range(n)])


def so_basis(n):
    return [minus(unit_matrix(n, i, j), unit_matrix(n, j, i)) for i, j in combinations(range(n), 2)]


def check_lie_lists():
    su2 = Lie(3, {(0, 1): {2: 1}, (1, 2): {0: 1}, (2, 0): {1: 1}})
    sl2 = Lie(3, {(0, 1): {1: 2}, (0, 2): {2: -2}, (1, 2): {0: 1}})
    aff1 = Lie(2, {(0, 1): {1: 1}})
    heis3 = Lie(3, {(0, 1): {2: 1}})
    heis5 = Lie(5, {(0, 1): {4: 1}, (2, 3): {4: 1}})
    free3 = Lie(6, {(0, 1): {3: 1}, (0, 2): {4: 1}, (1, 2): {5: 1}})
    quat7 = Lie(7, {(0, 1): {4: 1}, (2, 3): {4: 1}, (0, 2): {5: 1}, (3, 1): {5: 1},
                    (0, 3): {6: 1}, (1, 2): {6: 1}})

    def line(k):
        return Lie(k, {})
    good = {
        "R^4": line(4), "Heis3 + R": direct_sum(heis3, line(1)), "Heis5": heis5,
        "free two-step on 3 generators": free3, "quaternionic Heisenberg, dim 7": quat7,
        "R on R^4 with D^2 = -1": extension([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]], line(4)),
        "R on R^3 with D = diag(1,1,-3)": extension(diagonal(1, 1, -3), line(3)),
        "R on R^4 with (D-1)^2 = 0": extension([[1, 1, 0, 0], [0, 1, 0, 0], [0, 0, 1, 1], [0, 0, 0, 1]], line(4)),
        "aff(1) + R^2": direct_sum(aff1, line(2)),
        "dilated Heis3": extension(diagonal(1, 1, 2), heis3),
        "dilated Heis5": extension(diagonal(1, 1, 1, 1, 2), heis5),
        "dilated free two-step": extension(diagonal(1, 1, 1, 2, 2, 2), free3),
        "dilated quaternionic Heisenberg": extension(diagonal(1, 1, 1, 1, 2, 2, 2), quat7),
        "su(2)": su2, "sl(2,R)": sl2}
    for name, g in good.items():
        ok = all(g.closed(g.vector(4), g.vector(4)) for _ in range(40))
        spaces = all(g.space_closed([g.vector(3) for _ in range(m)]) for m in (3, 4) for _ in range(6))
        check("Theorem 7, listed: %s satisfies Jacobi, closes on 40 pairs and on 12 subspaces" % name,
              (g.jacobi(), ok, spaces), (True, True, True))

    sl3 = matrix_algebra([unit_matrix(3, i, j) for i in range(3) for j in range(3) if i != j]
                         + [diagonal(1, -1, 0), diagonal(0, 1, -1)])
    bad = {
        "su(2) + R": direct_sum(su2, line(1)), "su(2) + su(2)": direct_sum(su2, su2),
        "so(4)": matrix_algebra(so_basis(4)), "so(5)": matrix_algebra(so_basis(5)), "sl(3,R)": sl3,
        "sl(2,R) + R": direct_sum(sl2, line(1)),
        "sl(2,R) on R^2": affine([diagonal(1, -1), unit_matrix(2, 0, 1), unit_matrix(2, 1, 0)], 2),
        "so(3) on R^3": affine(so_basis(3), 3),
        "oscillator algebra": Lie(4, {(0, 1): {2: 1}, (0, 2): {1: -1}, (1, 2): {3: 1}}),
        "three-step nilpotent, dim 4": Lie(4, {(0, 1): {2: 1}, (0, 2): {3: 1}}),
        "aff(1) + aff(1)": direct_sum(aff1, aff1), "Heis3 + aff(1)": direct_sum(heis3, aff1),
        "R on R^3 with D = diag(1,2,3)": extension(diagonal(1, 2, 3), line(3))}
    for name, g in bad.items():
        witness = any(not g.closed(g.vector(4), g.vector(4)) for _ in range(40))
        check("Theorem 7, not listed: %s satisfies Jacobi and has a pair that does not close" % name,
              (g.jacobi(), witness), (True, True))
    g = bad["su(2) + R"]
    x, y = [1, 0, 0, 0], [0, 1, 0, 1]
    check("su(2) + R: X = e1, Y = e2 + z give [Y,[X,Y]] = e1 and [X,[X,Y]] = -e2",
          (g.br(y, g.br(x, y)), g.br(x, g.br(x, y)), g.closed(x, y)),
          ([1, 0, 0, 0], [0, -1, 0, 0], False))


# --------------------------------------------------------------------------
# 5. Exhaustive families
# --------------------------------------------------------------------------

def check_families():
    pairs = []
    while len(pairs) < 40:
        p = tuple(tuple(RND.randint(-4, 4) for _ in range(4)) for _ in range(2))
        if rank(p) == 2:
            pairs.append(p)

    def closes(g):
        for x, y in pairs:
            z = g.br(x, y)
            n = star(x, y, z)
            if any(n) and (dot(n, g.br(x, z)) or dot(n, g.br(y, z))):
                return False
        return True

    flat, count, total, bad = Lie(3, {}), 0, 0, Bad()
    one = diagonal(1, 1, 1)
    for t in product((-1, 0, 1), repeat=9):
        a = [t[0:3], t[3:6], t[6:9]]
        a2 = [sum(a[i][r] * a[r][j] for r in range(3)) for i in range(3) for j in range(3)]
        quadratic = rank([sum(one, []), t, a2]) <= 2
        total += 1
        count += quadratic
        bad.test(closes(extension(a, flat)) == quadratic, a)
    check("R acting on R^3 by A, all %d matrices A over {-1,0,1}: closure on 40 pairs iff A satisfies a quadratic equation"
          % total, bad, [])
    check("number of quadratic cases", count, 741)

    heis3, count, total, bad = Lie(3, {(0, 1): {2: 1}}), 0, 0, Bad()
    for a, b, c, d in product(range(-2, 3), repeat=4):
        for r, s in product((-1, 0, 1), repeat=2):
            g = extension([[a, b, 0], [c, d, 0], [r, s, a + d]], heis3)
            scalar = b == c == 0 and a == d
            total += 1
            count += scalar
            bad.test(g.jacobi() and closes(g) == scalar, (a, b, c, d, r, s))
    check("R acting on Heis3 by all %d derivations of the family: closure on 40 pairs iff scalar on Heis3/centre"
          % total, bad, [])
    check("number of scalar cases", count, 45)

    # dimension 3: [e_i, e_j] = eps_ijk sum_l N_kl e_l
    def posdef(m):
        return (m[0][0] > 0 and m[0][0] * m[1][1] - m[0][1] * m[1][0] > 0 and det3(m) > 0)
    lies, strict_count, bad, jac = 0, 0, Bad(), Bad()
    basis = diagonal(1, 1, 1)
    for t in product((-1, 0, 1), repeat=9):
        n = [t[0:3], t[3:6], t[6:9]]
        g = Lie(3, {(0, 1): dict(enumerate(n[2])), (1, 2): dict(enumerate(n[0])),
                    (2, 0): dict(enumerate(n[1]))})
        axis = (t[5] - t[7], t[6] - t[2], t[1] - t[3])     # the vector a of the skew part of N
        is_lie = g.jacobi()
        jac.test(is_lie == (not any(sum(axis[k] * n[k][j] for k in range(3))
                                    for j in range(3))), n)
        if not is_lie:
            continue
        lies += 1
        sym = [[n[i][j] + n[j][i] for j in range(3)] for i in range(3)]
        strict = posdef(sym) or posdef([[-v for v in row] for row in sym])
        ad = [[g.br(e, f) for f in basis] for e in basis]        # ad[i][j] = [e_i, e_j]
        minus_killing = [[-sum(ad[i][p][q] * ad[j][q][p] for p in range(3) for q in range(3))
                          for j in range(3)] for i in range(3)]
        strict_count += strict
        bad.test(posdef(minus_killing) == strict, n)
    check("dimension 3, all N over {-1,0,1}: number of Lie algebras", lies, 1335)
    check("dimension 3: the Jacobi identity is the equation aN = 0, all 19683 matrices N", jac, [])
    check("dimension 3: X, Y, [X,Y] independent for all independent X, Y iff the Killing form is negative definite",
          bad, [])
    check("number of such algebras", strict_count, 2)


# --------------------------------------------------------------------------
# 6. Lemma 11 and the kernels
# --------------------------------------------------------------------------

def check_lemma_and_kernels():
    def wm(p, q):
        r = {}
        for a, s in p.items():
            for b, t in q.items():
                r[a + b] = r.get(a + b, 0) + s * t
        return r

    def sub(p, q):
        r = dict(p)
        for a, t in q.items():
            r[a] = r.get(a, 0) - t
        return {a: t for a, t in r.items() if t}
    a, b = {"A": 1}, {"B": 1}
    c = sub(wm(a, b), wm(b, a))
    check("Lemma 11: with C = AB - BA, CA - AC = 2ABA - BA^2 - A^2B in the free algebra",
          sub(wm(c, a), wm(a, c)), {"ABA": 2, "BAA": -1, "AAB": -1})

    def left(q):                                         # matrix of v -> q v, modulo 3
        cols = [mul(q, tuple(int(i == k) for i in range(4))) for k in range(4)]
        return [[cols[j][i] % 3 for j in range(4)] for i in range(4)]

    def mm(p, q):
        return [[sum(p[i][r] * q[r][j] for r in range(4)) % 3 for j in range(4)] for i in range(4)]

    def com(p, q):
        u, v = mm(p, q), mm(q, p)
        return [[(s - t) % 3 for s, t in zip(x, y)] for x, y in zip(u, v)]
    aa, bb, cc = left((0, -1, 0, 0)), left((0, 0, -1, 0)), left((0, 0, 0, -1))
    check("Lemma 11 fails in characteristic 3 for left multiplications by -i, -j, -k",
          (com(aa, bb) == cc, com(bb, cc) == aa, com(cc, aa) == bb,
           mm(aa, aa) == [[2 * int(i == j) for j in range(4)] for i in range(4)]),
          (True, True, True, True))

    def rotation(q):
        cols = [mul(mul(q, BASIS[k]), conj(q))[1:] for k in (1, 2, 3)]
        return [[cols[j][i] for j in range(3)] for i in range(3)]
    pts = [rat_unit() for _ in range(18)]
    bad = Bad()
    for p, q in combinations(pts[:9], 2):
        r, s, g = rotation(p), rotation(q), pts[10]
        trace = sum(r[i][k] * s[i][k] for i in range(3) for k in range(3))
        bad.test((1 + trace) / 4 == dot(p, q) ** 2
                 and dot(mul(g, p), mul(g, q)) == dot(p, q) == dot(mul(p, g), mul(q, g)), (p, q))
    check("SO(3): (1 + tr(R S^-1))/4 = <p,q>^2, invariant under both translations, 36 pairs", bad, [])
    gram = [[dot(p, q) for q in pts] for p in pts]
    for name, f, n in (("SU(2) with (1+<p,q>)/2", lambda t: (1 + t) / 2, 5),
                       ("SO(3) with <p,q>^2", lambda t: t * t, 10),
                       ("SU(2) with ((1+<p,q>)/2)^2", lambda t: (1 + t) ** 2 / 4, 14)):
        check("%s: Gram rank on 18 points" % name, rank([[f(t) for t in row] for row in gram]), n)


def main():
    check_law_exact()
    check_star()
    check_law_float()
    check_lie_lists()
    check_families()
    check_lemma_and_kernels()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
