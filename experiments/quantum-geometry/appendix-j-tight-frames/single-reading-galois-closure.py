#!/usr/bin/env python3
"""Residue certificates for single-reading-galois-closure.md: on each of the 24
branches and for both measured anchors, a residue anchor at which one squared
reading has the branch data that force the Galois closure group C_2^4 x| S_4.

Requires python-flint 0.9.0. Run from the repository root:
    python3 experiments/quantum-geometry/appendix-j-tight-frames/single-reading-galois-closure.py
"""
from itertools import product

from flint import nmod_mat, nmod_poly

from seven_slot import SCALES, Checker, gram, inverse_mod, is_prime

check = Checker()
G = gram()


def matmul3(A, B, p):
    return [[sum(A[i][m] * B[m][k] for m in range(3)) % p for k in range(3)] for i in range(3)]


def det3(m, p):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])) % p


def adj3(m, p):
    c = lambda i, j: (m[(i + 1) % 3][(j + 1) % 3] * m[(i + 2) % 3][(j + 2) % 3]
                      - m[(i + 1) % 3][(j + 2) % 3] * m[(i + 2) % 3][(j + 1) % 3])
    return [[c(j, i) % p for j in range(3)] for i in range(3)]


def form(A, u, v):
    return sum(u[i] * A[i][k] * v[k] for i in range(3) for k in range(3))


def quadratic_roots(a, b, c, sq, p):
    D = (b * b - 4 * a * c) % p
    i = pow(2 * a, -1, p)
    return sorted({(-b + w) * i % p for w in sq[D]})


def value_polynomial(g_num, g_den, mod, p):
    """prod (y - g_num(x_i)/g_den(x_i)) over the roots x_i of mod, or None if
    g_den vanishes at a root."""
    one, s, _ = g_den.xgcd(mod)
    if one.degree() != 0:
        return None
    g = (g_num * s * pow(int(one[0]), -1, p)) % mod
    n = mod.degree()
    X = nmod_poly([0, 1], p)
    cols = [((g * X ** k) % mod).coeffs() for k in range(n)]
    cols = [c + [0] * (n - len(c)) for c in cols]
    return nmod_mat(n, n, [int(cols[k][i]) for i in range(n) for k in range(n)], p).charpoly()


def squarefree(f):
    return f.degree() > 0 and f.gcd(f.derivative()).degree() == 0


def certificate(Q, H, U, q1, p, sq):
    """Branch data of f = (q1.l)^2/(l.Q.l) on the conic U and of the double cover
    branched at l.HadjUH.l, from a parametrization through a residue point l0."""
    HAH = matmul3(H, matmul3(adj3(U, p), H, p), p)
    X = nmod_poly([0, 1], p)
    dv = [nmod_poly([1], p), X, nmod_poly([0], p)]
    for t in range(p):
        for s in quadratic_roots(U[1][1], 2 * (t * U[0][1] + U[1][2]),
                                 t * t * U[0][0] + 2 * t * U[0][2] + U[2][2], sq, p):
            l0 = (t, s, 1)
            uvv = form(U, dv, dv)
            luv = sum(l0[i] * U[i][k] * dv[k] for i in range(3) for k in range(3))
            l = [uvv * l0[i] - 2 * luv * dv[i] for i in range(3)]
            lin = sum(q1[i] * l[i] for i in range(3))
            den, br = form(Q, l, l), form(HAH, l, l)
            num = lin * lin
            if not (form(U, l, l) == 0 and lin.degree() == 2 and den.degree() == 4 and br.degree() == 4
                    and squarefree(lin) and squarefree(den) and squarefree(br)
                    and num.gcd(den).degree() == 0):
                continue
            cr = 2 * lin.derivative() * den - lin * den.derivative()
            if cr.degree() != 4:
                continue
            CB = value_polynomial(num, den, cr, p)
            WB = value_polynomial(num, den, br, p)
            if CB is None or WB is None:
                continue
            if (squarefree(CB) and squarefree(WB) and CB.gcd(WB).degree() == 0
                    and int(CB[0]) != 0 and int(WB[0]) != 0):
                return l0, CB.coeffs(), WB.coeffs()
    return None


def anchor(a, b, c, d, r, first, p, sq):
    red = lambda z: z.numerator * pow(z.denominator, -1, p) % p
    a, b, c, d, r = map(red, (a, b, c, d, r))
    ir, third = pow(r, -1, p), 7 * pow(3, -1, p) % p
    for x in range(min(p, 31)):
        Q = [[1, x, a], [x, 1, c], [a, c, ir]]
        if not det3(Q, p):
            continue
        Qi = inverse_mod(Q, p)
        c2 = Qi[2][2] * ir * ir
        c1 = 2 * (Qi[0][2] * b + Qi[1][2] * d) * ir
        c0 = Qi[0][0] * b * b + 2 * Qi[0][1] * b * d + Qi[1][1] * d * d - ir
        if c2 % p == 0:
            continue
        ys = quadratic_roots(c2, c1, c0, sq, p)
        if len(ys) != 2:                     # a double root would be a singular point
            continue
        for y in ys:
            w = [b, d, y * ir % p]
            v = [sum(Qi[i][k] * w[k] for k in range(3)) % p for i in range(3)]
            D = [[(third * Qi[i][k] - ((1, 1, r)[i] if i == k else 0) - r * v[i] * v[k]) % p
                  for k in range(3)] for i in range(3)]
            try:
                H = inverse_mod(D, p)
            except ValueError:
                continue
            U = [[(Q[i][k] - H[i][k]) % p for k in range(3)] for i in range(3)]
            if not det3(U, p) or not U[1][1]:
                continue
            q1 = Q[0] if first == 0 else Q[1]
            cert = certificate(Q, H, U, q1, p, sq)
            if cert:
                return (x, y) + cert
    return None


squares = {}


def roots_table(p):
    if p not in squares:
        t = [[] for _ in range(p)]
        for z in range(p):
            t[z * z % p].append(z)
        squares[p] = t
    return squares[p]


for first, j, r, s in product((0, 1), (2, 3, 4), SCALES, (1, -1)):
    k, l = [i for i in (2, 3, 4) if i != j]
    a, b, c, d = G[0][k - 1], G[0][l - 1], G[j - 1][k - 1], s * G[j - 1][l - 1]
    found = None
    for p in filter(is_prime, range(89, 600)):
        if any(z.numerator % p == 0 or z.denominator % p == 0 for z in (r, a, b, c, d)):
            continue
        found = anchor(a, b, c, d, r, first, p, roots_table(p))
        if found:
            break
    if found:
        x, y, l0, CB, WB = found
        check("missing 1%d r=%s s=%+d, reading of anchor %d: p=%d, (x,y)=(%d,%d), l0=%s; four distinct "
              "nonzero critical values and four distinct nonzero branch values, disjoint"
              % (j, r, s, j if first else 1, p, x, y, l0), True)
    else:
        check("missing 1%d r=%s s=%+d, reading of anchor %d: no certificate found"
              % (j, r, s, j if first else 1), False)

# Riemann-Hurwitz for the eight-sheeted cover and for the Galois closure
types = [[2] * 4] + [[2, 2, 1, 1, 1, 1]] * 4 + [[2, 1, 1, 1, 1, 1, 1]] * 4
contrib = sum(sum(e - 1 for e in t) for t in types)
check.eq("ramification of the eight-sheeted cover: 2 - 2g(W) = 16 - %d" % contrib, 2 * 8 - contrib, 0)
order = 2 ** 4 * 24
check.eq("Galois closure: 2g - 2 = 384(-2 + 9/2)", order * (-2) + 9 * order // 2, 960)
check.finish()
