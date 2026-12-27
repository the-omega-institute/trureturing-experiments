#!/usr/bin/env python3
"""Exact checks for rational-four-cycle-tables.md, on all 24 branches.

Requires python-flint 0.9.0. Run from the repository root:
    python experiments/quantum-geometry/appendix-j-tight-frames/rational-four-cycle-tables.py
"""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import isqrt

from flint import fmpq, fmpq_poly

from four_cycle import (ONE, WX, X, Curve, adj3, branches, coprime, det3,
                        mat_mul, rational_roots, sqfree, strip)
from seven_slot import SCALES, Checker, gram, inverse_mod, is_prime

check = Checker()
T73 = fmpq(7, 3)
ALL = list(branches())
tag = lambda key: "1%d r=%s s=%+d" % key


def frac(z):
    return Fraction(int(z.p), int(z.q))


def is_square(z):
    z = frac(z) if isinstance(z, fmpq) else z
    n = z.numerator * z.denominator
    return n >= 0 and isqrt(n) ** 2 == n


print("# 1. regularity at every rational anchor")
check("no two anchors of a branch can be parallel: a^2 != c^2 and a^2 != b^2",
      all(K.a ** 2 != K.c ** 2 and K.a ** 2 != K.b ** 2 for _, K in ALL))
for key, K in ALL:
    S = K.swapped()
    one, xy, e = K.el(1), K.x * K.y, K.el
    F = e(WX) * (one - K.y * K.y) - e(K.r * K.N) + e(K.r ** 2 * K.det ** 2) + e(2 * K.r) * (
        K.x * e(K.A) + K.y * e(K.B) - xy * e(K.C))
    ok = not F.P and not F.Q
    # discriminant of F in y is 4 D1 D2, a squarefree quartic
    ok &= K.F1 * K.F1 + 4 * WX * K.F0 == 4 * K.D1 * K.D2 and sqfree(K.D1 * K.D2)
    check(tag(key) + ": disc_y F = 4 D1 D2 is a squarefree quartic", ok)
    check(tag(key) + ": the four triple minors have no rational zero",
          not any(rational_roots(f) for f in (K.D1, K.D2, S.D1, S.D2)))
    m1 = (xy - e(K.r * K.b * K.c)).norm()
    m2 = (xy - e(K.r * K.a * K.d)).norm()
    check(tag(key) + ": the three cross minors have no rational zero",
          K.det != 0 and not rational_roots(m1) and not rational_roots(m2))
    g, g1, di = K.h(T73).norm(), K.h(fmpq(4, 3)).norm(), K.disc_h().norm()
    check.eq(tag(key) + ": degrees of the norms of h(7/3), h(4/3), disc h",
             (g.degree(), g1.degree(), di.degree()), (8, 8, 24))
    check(tag(key) + ": none of the three has a rational root",
          not (rational_roots(g) or rational_roots(g1) or rational_roots(di)))
    check(tag(key) + ": norm of h(7/3) squarefree, prime to disc h, 1-x^2 and D1 D2",
          sqfree(g) and coprime(g, di * WX * K.D1 * K.D2))

print("# 2. the two missing entries are rational")
exceptional = []
for key, K in ALL:
    check(tag(key) + ": A, B, C are nonzero", K.A != 0 and K.B != 0 and K.C != 0)
    # both irrational in the same class: y = -(A/B) x and x^2 = z rational
    kap = -K.A / K.B
    f = K.F0 + K.F1 * kap * X - WX * (kap * X) ** 2
    even = all(f[i] == 0 for i in (1, 3))
    check(tag(key) + ": y = -(A/B)x leaves no rational x^2",
          even and not rational_roots(fmpq_poly([f[0], f[2], f[4]])))
    for name, L in (("x", K.swapped()), ("y", K)):
        # the other entry equals B/C of L; the irrational one has rational square
        x0 = L.B / L.C
        sq = L.F0(x0) / (1 - x0 * x0)
        if abs(x0) <= 1 and 0 < sq <= 1:
            exceptional.append((key, name, L, x0, sq))
check.eq("branches where one irrational missing entry passes the Gram bounds",
         [(k, n) for k, n, *_ in exceptional],
         [((4, r, s), "y") for r in SCALES for s in (1, -1)])


def residue(z, p):
    z = frac(z)
    return z.numerator * pow(z.denominator, -1, p) % p


def cone_image(G, p):
    """Projective points (|l|^2 : (l.a_1)^2 : ... : (l.a_4)^2) for all l on the
    null cone of q - D^{-1} over F_p, for the unit anchor Gram matrix G."""
    Q = [row[:3] for row in G[:3]]
    Qi = inverse_mod(Q, p)
    v = [sum(Qi[i][k] * G[k][3] for k in range(3)) % p for i in range(3)]
    third = 7 * pow(3, -1, p)
    D = [[(third * Qi[i][k] - (i == k) - v[i] * v[k]) % p for k in range(3)] for i in range(3)]
    H = inverse_mod(D, p)
    cov = [Q[0], Q[1], Q[2], [G[3][k] for k in range(3)]]

    def d3(m):
        return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])) % p
    if any(d3(m) == 0 for m in combinations(cov, 3)):
        raise ValueError("dependent triple")
    for i, j, k, l in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        if (G[i][k] * G[j][l] - G[i][l] * G[j][k]) % p == 0:
            raise ValueError("cross minor")
    out = set()
    pts = [(1, y, z) for y in range(p) for z in range(p)] + [(0, 1, z) for z in range(p)] + [(0, 0, 1)]
    for l in pts:
        ql = sum(l[i] * Q[i][k] * l[k] for i in range(3) for k in range(3)) % p
        hl = sum(l[i] * H[i][k] * l[k] for i in range(3) for k in range(3)) % p
        if ql != hl:
            continue
        t = [ql] + [sum(c * z for c, z in zip(w, l)) ** 2 % p for w in cov]
        lead = pow(next(z for z in t if z), -1, p)
        out.add(tuple(z * lead % p for z in t))
    return out


primes = []
for key, name, K, x0, sq in exceptional:
    ok = not is_square(sq) and not is_square(K.r * sq)
    for p in filter(is_prime, range(7, 200)):
        try:
            r, x, y2, a, b, c, d = (residue(z, p) for z in (K.r, x0, sq, K.a, K.b, K.c, K.d))
        except ValueError:
            continue
        roots = lambda z: [t for t in range(p) if t * t % p == z]
        if not r or not y2 or not roots(r) or not roots(y2):
            continue
        h = roots(r)[0]
        try:
            im = [cone_image([[1, x, h * a, h * b], [x, 1, h * c, h * d],
                              [h * a, h * c, 1, y], [h * b, h * d, y, 1]], p) for y in roots(y2)]
        except ValueError:
            continue
        if not im[0] & im[1]:
            primes.append(p)
            break
    else:
        ok = False
    check(tag(key) + ": y^2 and r y^2 nonsquare; conjugate cone images disjoint at p=%d" % primes[-1], ok)
check.eq("the eight primes, in the order of the branches", primes, [41, 31, 41, 29, 13, 37, 37, 37])

print("# 3. one sign orbit")
for key, K in ALL:
    j, r, s = key
    e = K.el
    bad = tested = 0
    for t, ex, ey in product((1, -1), repeat=3):
        if (t, ex, ey) == (1, 1, 1):
            continue
        L = Curve(K.a, K.b, K.c, K.d * t, K.r)
        x, y = K.x * e(ex), K.y * e(ey)
        one = e(1)
        f = (one - x * x) * (one - y * y) - e(L.r * L.N) + e(L.r ** 2 * L.det ** 2) + e(2 * L.r) * (
            x * e(L.A) + y * e(L.B) - x * y * e(L.C))
        for x0 in rational_roots(f.norm()):
            if x0 == 0 or abs(x0) >= 1:
                continue
            tested += 1
            fy = [fmpq_poly([M.F0(z), M.F1(z) * w, z * z - 1]) for M, z, w in ((K, x0, 1), (L, ex * x0, ey))]
            c = fy[0].gcd(fy[1])
            bad += c.degree() > 0 and any(y0 != 0 for y0 in rational_roots(c))
    check(tag(key) + ": no second sign choice at a rational anchor (%d values of x substituted)" % tested, bad == 0)

print("# 4. zero readings")
for key, K in ALL:
    e = K.el
    M, W = K.M(), K.W()
    S = K.swapped()
    zeros = [rational_roots(K.F0), rational_roots(S.F0)]
    check(tag(key) + ": no rational anchor with x = 0 or y = 0",
          not [z for f in zeros for z in f if abs(z) < 1])
    MW = [[M[i][k] * e(W[k]) for k in range(4)] for i in range(4)]
    MWM = mat_mul(MW, M)
    U = [[e(T73) * M[i][k] - MWM[i][k] for k in range(4)] for i in range(4)]
    MWU = mat_mul(MW, U)
    g = K.h(T73)
    good = lambda f: not [z for z in rational_roots(f.norm()) if abs(z) < 1]
    check(tag(key) + ": no anchor orthogonal to two completing lines",
          all(good(e(fmpq(4, 3)) * U[i][i] - MWU[i][i]) for i in range(4)))
    check(tag(key) + ": no completing line orthogonal to two anchors",
          all(good(U[i][i] * U[k][k] - U[i][k] * U[i][k] - g * (M[i][i] * M[k][k] - M[i][k] * M[i][k]))
              for i, k in combinations(range(4), 2)))
    allgood = True
    for i, k in combinations(range(4), 2):
        ix = [i, k, min(set(range(4)) - {i, k})]
        Q3 = [[M[p][q] for q in ix] for p in ix]
        D3 = [[U[p][q] for q in ix] for p in ix]
        dq, dd, aq, H = det3(Q3), det3(D3), adj3(Q3), adj3(D3)
        k3 = [[dd * aq[p][q] - dq * H[p][q] for q in range(3)] for p in range(3)]
        B = [[H[1][2], H[2][2]], [-H[0][1], -H[0][2]]]
        k13 = [[k3[p][q] for q in (0, 2)] for p in (0, 2)]
        J = mat_mul([[B[0][0], B[1][0]], [B[0][1], B[1][1]]], mat_mul(k13, B))
        a0, a1, a2 = k3[1][1], e(2) * k3[1][2], k3[2][2]
        b0, b1, b2 = J[0][0], e(2) * J[0][1], J[1][1]
        m = a0 * b2 - a2 * b0
        R = m * m - (a0 * b1 - a1 * b0) * (a1 * b2 - a2 * b1)
        allgood &= good(R)
    check(tag(key) + ": no two orthogonal anchor-completion pairs without a common line", allgood)

print("# 5. the first direction orthogonal to one anchor: twelve branch points")
for (key, K0), swap in product(ALL, (False, True)):
    # x is the missing entry of the first pair; the marked anchor is in the last pair
    K = K0.swapped() if swap else K0
    e = K.el
    M, W = K.M(), K.W()
    g = K.h(T73)
    fs = []
    for i in (2, 3):
        Ui = [e(T73) * M[i][k] - sum((M[i][m] * e(W[m]) * M[m][k] for m in range(1, 4)),
                                     M[i][0] * e(W[0]) * M[0][k]) for k in range(4)]
        Li = e(fmpq(4, 3)) * Ui[i] - sum((M[i][m] * e(W[m]) * Ui[m] for m in range(1, 4)), M[i][0] * e(W[0]) * Ui[0])
        f = Li - Ui[i] + g * M[i][i]
        fs.append(f)
    ok = all(not f.Q and f.k == 0 and f.P.degree() == 2 and sqfree(f.P)
             and coprime(f.P, K.D1 * K.D2 * WX * g.norm()) for f in fs)
    check(tag(key) + (" exchanged" if swap else "") +
          ": both f_i are quadratics in one coordinate with 4 simple zeros on the curve, away from the other divisors", ok)

print("# 6. recovery of a completing line from four readings")
G = gram()
count = 0
for perm in permutations(range(4)):
    allok = True
    for r, s in product(SCALES, (1, -1)):
        p1, p2, p3, p4 = perm
        K = Curve(G[p1][p3], G[p1][p4], G[p2][p3], s * G[p2][p4], r)
        e = K.el
        M = K.M()
        Q = [row[:3] for row in M[:3]]
        C, delta = adj3(Q), det3(Q)
        t = [M[k][3] for k in range(3)]
        z = [C[i][0] * t[0] + C[i][1] * t[1] + C[i][2] * t[2] for i in range(3)]
        c3 = [C[0][1], C[0][2], C[1][2]]
        z3 = [z[0] * z[1], z[0] * z[2], z[1] * z[2]]
        h = [c3[1] * z3[2] - c3[2] * z3[1], c3[2] * z3[0] - c3[0] * z3[2], c3[0] * z3[1] - c3[1] * z3[0]]
        w = [e(1), e(1), e(K.r)]
        B = [[e(T73) * delta * C[i][k] - (delta * delta * w[i] if i == k else e(0)) - e(K.r) * z[i] * z[k]
              for k in range(3)] for i in range(3)]
        J = mat_mul(C, mat_mul(adj3(B), C))
        l0 = h[0] * J[0][1] + h[1] * J[0][2] + h[2] * J[1][2]
        rest = l0.norm() * det3(B).norm()
        allok &= coprime(K.D1, K.D2)
        for hi in h:
            allok &= strip(strip(hi.norm().gcd(rest) * ONE, K.D1), WX).degree() == 0
        count += 1
    check("anchor order %s: where some h_i = 0, det D and l_0 are nonzero (4 scales, 2 signs)"
          % "".join(str(i + 1) for i in perm), allok)
check.eq("cases of order, scale and sign", count, 192)
check.finish()
