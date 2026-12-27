#!/usr/bin/env python3
"""Finite-field fibres for two-address-fibres.md: on each of the 24 branches and
for both orders of the two measured anchors, a residue anchor and a level of the
first reading with eight distinct ordered completions that have eight distinct
second readings.

Standard library only. Run from the repository root:
    python3 experiments/quantum-geometry/appendix-j-tight-frames/two-address-fibres.py
"""
from itertools import product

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


def form(A, u, v, p):
    return sum(u[i] * A[i][k] * v[k] for i in range(3) for k in range(3)) % p


def separable_cubic(B, U, p):
    """Is det(B - z U) a cubic in z without a repeated root over an extension?"""
    # interpolate at four points, then test the discriminant
    vals = [det3([[B[i][k] - z * U[i][k] for k in range(3)] for i in range(3)], p) for z in range(4)]
    i6, i2 = pow(6, -1, p), pow(2, -1, p)
    d1 = [vals[i + 1] - vals[i] for i in range(3)]
    d2 = [d1[1] - d1[0], d1[2] - d1[1]]
    d3 = d2[1] - d2[0]
    c3 = d3 * i6
    c2 = d2[0] * i2 - 3 * c3
    c1 = d1[0] - c2 - c3
    c0 = vals[0]
    disc = c2 * c2 * c1 * c1 - 4 * c3 * c1 ** 3 - 4 * c2 ** 3 * c0 + 18 * c3 * c2 * c1 * c0 - 27 * c3 * c3 * c0 * c0
    return c3 % p != 0 and disc % p != 0


def quadratic_roots(a, b, c, sq, p):
    """Distinct roots of a z^2 + b z + c for a != 0 mod p."""
    D = (b * b - 4 * a * c) % p
    i = pow(2 * a, -1, p)
    return sorted({(-b + w) * i % p for w in sq[D]})


def fibre(a, b, c, d, r, first, p, sq):
    """Search for a residue anchor (x, y) and a level f0 with eight good points."""
    red = lambda z: z.numerator * pow(z.denominator, -1, p) % p
    a, b, c, d, r = map(red, (a, b, c, d, r))
    ir, third = pow(r, -1, p), 7 * pow(3, -1, p) % p
    for x in range(min(p, 60)):
        Q = [[1, x, a], [x, 1, c], [a, c, ir]]
        dq = det3(Q, p)
        if not dq:
            continue
        Qi = inverse_mod(Q, p)
        # the fourth anchor (b, d, y/r) has norm 1/r
        c2 = Qi[2][2] * ir * ir
        c1 = 2 * (Qi[0][2] * b + Qi[1][2] * d) * ir
        c0 = Qi[0][0] * b * b + 2 * Qi[0][1] * b * d + Qi[1][1] * d * d - ir
        if c2 % p == 0:
            continue
        ys = quadratic_roots(c2, c1, c0, sq, p)
        if len(ys) != 2:                     # otherwise dF/dy = 0 or no point
            continue
        for y in ys:
            w = [b, d, y * ir % p]
            v = [sum(Qi[i][k] * w[k] for k in range(3)) % p for i in range(3)]
            D = [[(third * Qi[i][k] - (([1, 1, r][i]) if i == k else 0) - r * v[i] * v[k]) % p
                  for k in range(3)] for i in range(3)]
            try:
                H = inverse_mod(D, p)
            except ValueError:
                continue
            U = [[(Q[i][k] - H[i][k]) % p for k in range(3)] for i in range(3)]
            if not det3(U, p) or not U[1][1]:
                continue
            HAH = matmul3(H, matmul3(adj3(U, p), H, p), p)
            if not separable_cubic(HAH, U, p):
                continue
            q1, q2 = (Q[0], Q[1]) if first == 0 else (Q[1], Q[0])
            levels = {}
            for t in range(p):
                for s in quadratic_roots(U[1][1], 2 * (t * U[0][1] + U[1][2]),
                                         t * t * U[0][0] + 2 * t * U[0][2] + U[2][2], sq, p):
                    l = (t, s, 1)
                    nl = form(Q, l, l, p)
                    h = [sum(H[i][k] * l[k] for k in range(3)) % p for i in range(3)]
                    if not nl or not h[2]:
                        continue
                    f = sum(u * z for u, z in zip(q1, l)) ** 2 * pow(nl, -1, p) % p
                    ih = pow(h[2], -1, p)
                    m, n = (1, 0, -h[0] * ih % p), (0, 1, -h[1] * ih % p)
                    A = form(U, n, n, p)
                    if not A:
                        continue
                    for z in quadratic_roots(A, 2 * form(U, m, n, p), form(U, m, m, p), sq, p):
                        u = tuple((mi + z * ni) % p for mi, ni in zip(m, n))
                        nu = form(Q, u, u, p)
                        if not nu:
                            continue
                        g = sum(e * z1 for e, z1 in zip(q2, u)) ** 2 * pow(nu, -1, p) % p
                        levels.setdefault(f, []).append((l, u, g))
            for f0, pts in sorted(levels.items()):
                if len(pts) == 8 and len({l for l, _, _ in pts}) == 4 and len({g for *_, g in pts}) == 8:
                    # independent recheck of every equation
                    ok = all(form(U, l, l, p) == 0 == form(U, u, u, p) and form(H, l, u, p) == 0
                             and (sum(e * z1 for e, z1 in zip(q1, l)) ** 2 - f0 * form(Q, l, l, p)) % p == 0
                             for l, u, _ in pts)
                    return (x, y, f0, sorted(g for *_, g in pts)) if ok else None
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
        found = fibre(a, b, c, d, r, first, p, roots_table(p))
        if found:
            break
    check("missing 1%d r=%s s=%+d, first anchor %d: p=%d, (x,y)=(%d,%d), first reading %d, second readings %s"
          % ((j, r, s, j if first else 1, p) + found) if found else "no fibre found", bool(found))
check.finish()
