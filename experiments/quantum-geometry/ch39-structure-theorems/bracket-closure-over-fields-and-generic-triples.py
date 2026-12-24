#!/usr/bin/env python3
"""Finite checks for Lie algebras in which X, Y, [X,Y] always span a subalgebra.

(C)   span(X, Y, [X,Y]) is a subalgebra for all X, Y.
(C3)  it is a subalgebra of dimension 3 for all linearly independent X, Y.

Everything is exact: integers, fractions, finite fields and polynomials with
integer coefficients.  Random samples come from a generator with a fixed seed.
The statements and the proofs are in
bracket-closure-over-fields-and-generic-triples.md.

Run: python3 experiments/quantum-geometry/ch39-structure-theorems/bracket-closure-over-fields-and-generic-triples.py
"""
import random
import re
import sys
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt

CHECKS = 0
FAILURES = 0
RND = random.Random(20261224)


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
# 1. Theorem 1 over F_2: all algebras of dimension 4, extensions in dimension 5
#
# Vectors are bit masks.  A family of N algebras is stored in slices: one
# integer with N bits for each structure constant, so that one logical
# operation acts on all N algebras at once.
# --------------------------------------------------------------------------
PAIRS4 = list(combinations(range(4), 2))


def slice_variable(i, n):
    """The i-th of n Boolean variables as a truth table with 2^n bits."""
    width = 1 << (i + 1)
    v = ((1 << (1 << i)) - 1) << (1 << i)
    while width < 1 << n:
        v |= v << width
        width *= 2
    return v


def set_bits(v, n):
    out = []
    for m in re.finditer(rb"[^\0]", v.to_bytes((n + 7) // 8, "little")):
        byte = m.group()[0]
        out += [8 * m.start() + b for b in range(8) if byte >> b & 1]
    return out


def equals(w, c, full):
    """The slices on which the vector w (a list of slices) is the constant c."""
    r = full
    for m, s in enumerate(w):
        r &= s if c >> m & 1 else full ^ s
    return r


def in_span(w, z, constants, full):
    """The slices on which w lies in {constants} + {0, z}."""
    wz = [a ^ b for a, b in zip(w, z)]
    r = 0
    for c in constants:
        r |= equals(w, c, full) | equals(wz, c, full)
    return r


def f2_type(mul, d):
    """The first of the types 1, 2, 3 of Theorem 1 that a Lie algebra over F_2
    of dimension d has, straight from the definitions, or 0."""
    size, e = 1 << d, [1 << i for i in range(d)]
    if all(mul[mul[x][y]][z] == 0 for x in e for y in e for z in e):
        return 1
    third = False
    for h in range(1, size):
        n_set = {x for x in range(size) if bin(x & h).count("1") % 2 == 0}
        basis, span = [], {0}
        for x in sorted(n_set):
            if x not in span:
                basis.append(x)
                span |= {x ^ y for y in span}
        x0 = next(x for x in range(size) if x not in n_set)
        if any(mul[x0][v] not in n_set for v in basis):
            continue
        if all(mul[u][v] == 0 for u in basis for v in basis):
            for p, q in product((0, 1), repeat=2):
                if all(mul[x0][mul[x0][v]] ^ p * mul[x0][v] ^ q * v == 0 for v in basis):
                    return 2
        elif not third:
            for x in range(size):
                if x in n_set or any(mul[x][mul[x][v]] != mul[x][v] for v in basis):
                    continue                            # not (1 on V, 0 = 2 on W)
                w_set = [v for v in n_set if mul[x][v] == 0]
                if all(mul[u][v] in w_set for u in basis for v in basis) \
                        and all(mul[u][w] == 0 for u in basis for w in w_set):
                    third = True
                    break
    return 3 if third else 0


def f2_table(b):
    """Multiplication table on the 16 vectors from the six brackets b[i,j]."""
    t = [[0] * 16 for _ in range(16)]
    for x, y in product(range(16), repeat=2):
        for i, j in PAIRS4:
            if (x >> i & 1) * (y >> j & 1) ^ (x >> j & 1) * (y >> i & 1):
                t[x][y] ^= b[i, j]
    return t


def f2_dimension_four():
    n = 1 << 24
    full = (1 << n) - 1
    b = {}
    for t, (i, j) in enumerate(PAIRS4):
        b[i, j] = b[j, i] = [slice_variable(4 * t + k, 24) for k in range(4)]
    bad = 0
    for i, j, k in combinations(range(4), 3):
        for m in range(4):
            s = 0
            for p, q, r in ((i, j, k), (j, k, i), (k, i, j)):
                for l in range(4):
                    if l != r:
                        s ^= b[p, q][l] & b[l, r][m]
            bad |= s
    codes = set_bits(full ^ bad, n)
    check("F_2, dimension 4: 34336 of the 2^24 bracket tables are Lie algebras", len(codes), 34336)

    n = len(codes)
    full = (1 << n) - 1
    column = [int("".join("1" if c >> t & 1 else "0" for c in reversed(codes)), 2) for t in range(24)]
    b = {}
    for t, (i, j) in enumerate(PAIRS4):
        b[i, j] = b[j, i] = column[4 * t:4 * t + 4]

    def bracket(x, y):
        r = [0] * 4
        for i, j in PAIRS4:
            if (x >> i & 1) * (y >> j & 1) ^ (x >> j & 1) * (y >> i & 1):
                r = [u ^ v for u, v in zip(r, b[i, j])]
        return r
    closed = full
    for x in range(1, 16):
        ad = [bracket(x, 1 << l) for l in range(4)]
        for y in range(1, 16):
            if y < y ^ x:                               # y and x+y give the same span
                z = bracket(x, y)
                w = [0] * 4
                for l in range(4):
                    w = [u ^ (z[l] & v) for u, v in zip(w, ad[l])]
                closed &= in_span(w, z, (0, x, y, x ^ y), full)
    check("F_2, dimension 4: (C) holds for 1696 of them", bin(closed).count("1"), 1696)

    # isomorphism classes: orbits of GL(4,2), generated by a transvection and a 4-cycle
    index = {c: k for k, c in enumerate(codes)}
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for images in ((3, 2, 4, 8), (2, 4, 8, 1)):
        g = [0] * 16
        for x in range(16):
            for i in range(4):
                if x >> i & 1:
                    g[x] ^= images[i]
        inverse = [0] * 16
        for x in range(16):
            inverse[g[x]] = x
        recipe = []
        for i, j in PAIRS4:
            x, y = inverse[1 << i], inverse[1 << j]
            recipe.append([4 * t for t, (p, q) in enumerate(PAIRS4)
                           if (x >> p & 1) * (y >> q & 1) ^ (x >> q & 1) * (y >> p & 1)])
        for k, c in enumerate(codes):
            new = 0
            for t, shifts in enumerate(recipe):
                v = 0
                for s in shifts:
                    v ^= c >> s
                new |= g[v & 15] << 4 * t
            r, s = find(k), find(index[new])
            if r != s:
                parent[r] = s
    root = [find(k) for k in range(n)]
    reps = sorted(set(root))
    tables = {}
    for r in reps:
        tables[r] = f2_table({p: codes[r] >> 4 * t & 15 for t, p in enumerate(PAIRS4)})
    kind = {r: f2_type(tables[r], 4) for r in reps}
    check("F_2, dimension 4: 23 isomorphism classes, of which 2, 4, 1 have type 1, 2, 3 and 16 have none",
          (len(reps), [sum(1 for r in reps if kind[r] == t) for t in (1, 2, 3, 0)]), (23, [2, 4, 1, 16]))
    bad = Bad()
    for k in range(n):
        bad.test((closed >> k & 1 == 1) == (kind[root[k]] > 0), codes[k])
    check("F_2, dimension 4: (C) holds exactly for the types 1, 2, 3, on every one of the 34336 algebras", bad, [])
    return [tables[r] for r in reps]


def f2_kernel(equations, n):
    """Basis of the common kernel of linear forms on F_2^n, given as bit masks."""
    pivots = {}
    for q in equations:
        for p, r in pivots.items():
            if q >> p & 1:
                q ^= r
        if q:
            p = q.bit_length() - 1
            for s in pivots:
                if pivots[s] >> p & 1:
                    pivots[s] ^= q
            pivots[p] = q
    out = []
    for f in range(n):
        if f not in pivots:
            out.append((1 << f) | sum(1 << p for p, r in pivots.items() if r >> f & 1))
    return out


def f2_dimension_five(algebras):
    """All algebras F_2 t + N for a derivation D = ad t of N, dim N = 4."""
    total = closed_total = 0
    bad = Bad()
    for m in algebras:
        # unknown bit 4i+k is the coefficient of e_k in D e_i
        equations = []
        for i, j in PAIRS4:
            row = [0] * 4
            for l in range(4):
                for k in range(4):
                    if m[1 << i][1 << j] >> l & 1:
                        row[k] ^= 1 << (4 * l + k)
                    if m[1 << l][1 << j] >> k & 1:
                        row[k] ^= 1 << (4 * i + l)
                    if m[1 << i][1 << l] >> k & 1:
                        row[k] ^= 1 << (4 * j + l)
            equations += row
        kernel = f2_kernel(equations, 16)
        n = 1 << len(kernel)
        full = (1 << n) - 1
        total += n
        parameter = [slice_variable(i, len(kernel)) for i in range(len(kernel))]
        d = [[0] * 4 for _ in range(4)]
        for p, v in zip(parameter, kernel):
            for i, k in product(range(4), repeat=2):
                if v >> (4 * i + k) & 1:
                    d[i][k] ^= p

        def derive(x):
            r = [0] * 4
            for i in range(4):
                if x >> i & 1:
                    r = [u ^ v for u, v in zip(r, d[i])]
            return r

        def constant(x):
            return [full if x >> k & 1 else 0 for k in range(4)]
        closed = full
        for a in range(1, 32):                          # a = s t + x, bit 4 is s
            x, s = a & 15, a >> 4
            ad = [[u ^ v for u, v in zip(constant(m[x][1 << l]), d[l] if s else [0] * 4)] for l in range(4)]
            for b in range(1, 32):
                if not b < b ^ a:
                    continue
                y, s2 = b & 15, b >> 4
                z = constant(m[x][y])
                if s:
                    z = [u ^ v for u, v in zip(z, derive(y))]
                if s2:
                    z = [u ^ v for u, v in zip(z, derive(x))]
                w = [0] * 4
                for l in range(4):
                    w = [u ^ (z[l] & v) for u, v in zip(w, ad[l])]
                closed &= in_span(w, z, [c for c in (0, a, b, a ^ b) if c < 16], full)
        hits = set_bits(closed, n)
        closed_total += len(hits)
        for h in hits:
            mask = 0
            for i, v in enumerate(kernel):
                if h >> i & 1:
                    mask ^= v
            image = [0] * 16
            for x in range(16):
                for i in range(4):
                    if x >> i & 1:
                        image[x] ^= mask >> 4 * i & 15
            t = [[m[x & 15][y & 15] ^ (image[y & 15] if x >> 4 else 0) ^ (image[x & 15] if y >> 4 else 0)
                  for y in range(32)] for x in range(32)]
            bad.test(f2_type(t, 5) > 0, (m, mask))
    check("F_2, dimension 5: 72512 extensions of the 23 algebras by one derivation, (C) holds for 1624",
          (total, closed_total), (72512, 1624))
    check("F_2, dimension 5: every one of the 1624 is of type 1, 2 or 3", bad, [])


# --------------------------------------------------------------------------
# 2. Theorem 1 over F_4, F_5, F_7: extensions of the Heisenberg algebra
# --------------------------------------------------------------------------

def field(q):
    """(addition, multiplication, negation) of F_q as tables; F_4 = F_2[w]/(w^2+w+1)."""
    if q == 4:
        def times(a, b):
            r = (a if b & 1 else 0) ^ (a << 1 if b & 2 else 0)
            return r ^ 7 if r & 4 else r
        return ([[a ^ b for b in range(4)] for a in range(4)],
                [[times(a, b) for b in range(4)] for a in range(4)], list(range(4)))
    return ([[(a + b) % q for b in range(q)] for a in range(q)],
            [[a * b % q for b in range(q)] for a in range(q)], [-a % q for a in range(q)])


def heisenberg_extensions(q):
    """Basis t, x, y, z with [x,y] = z, [t,x] = a x + c y + r z, [t,y] = b x + d y + s z,
    [t,z] = (a+d) z.  Tests for every line KX whether the operator induced by ad X on
    g/KX has a monic quadratic equation."""
    add, mul, neg = field(q)
    lines = [v for v in product(range(q), repeat=4)
             if any(v) and next(c for c in v if c) == 1]
    prepared = []
    for v in lines:
        p = next(i for i in range(4) if v[i])
        prepared.append((v, p, [i for i in range(4) if i != p]))
    # lines through t first: they exclude most derivations at once
    prepared.sort(key=lambda t: -t[0][0])
    good = Bad()
    count = 0
    zero = [0] * 4
    for a, b, c, d, r, s in product(range(q), repeat=6):
        e = [[zero, [0, a, c, r], [0, b, d, s], [0, 0, 0, add[a][d]]],
             [None, zero, [0, 0, 0, 1], zero],
             [None, [0, 0, 0, neg[1]], zero, zero],
             [None, zero, zero, zero]]
        for i in (1, 2, 3):
            e[i][0] = [neg[t] for t in e[0][i]]
        ok = True
        for v, p, rest in prepared:
            m = []
            for j in rest:
                col = [0] * 4
                for i in range(4):
                    if v[i]:
                        mi = mul[v[i]]
                        col = [add[u][mi[w]] for u, w in zip(col, e[i][j])]
                f = neg[col[p]]                          # the pivot of X is 1
                m.append([add[col[i]][mul[f][v[i]]] for i in rest])
            m2 = [[add[add[mul[m[i][0]][m[0][k]]][mul[m[i][1]][m[1][k]]]][mul[m[i][2]][m[2][k]]]
                   for k in range(3)] for i in range(3)]
            for u in range(q):
                nu = mul[neg[u]]
                h = [[add[m2[i][k]][nu[m[i][k]]] for k in range(3)] for i in range(3)]
                if h[0][0] == h[1][1] == h[2][2] and not (h[0][1] or h[0][2] or h[1][0]
                                                          or h[1][2] or h[2][0] or h[2][1]):
                    break
            else:
                ok = False
                break
        count += ok
        good.test(ok == (b == 0 and c == 0 and a == d), (a, b, c, d, r, s))
    check("F_%d: of the %d extensions of the Heisenberg algebra by a derivation, all %d lines tested, (C) holds "
          "exactly for the %d with scalar action modulo the centre" % (q, q ** 6, len(lines), q ** 3),
          (list(good), count), ([], q ** 3))


# --------------------------------------------------------------------------
# 3. Polynomials with integer coefficients: {monomial: coefficient}, where a
#    monomial is an integer with four bits for the exponent of each variable
# --------------------------------------------------------------------------

def var(i):
    return {1 << 4 * i: 1}


def num(c):
    return {0: c} if c else {}


def padd(*ps):
    r = {}
    for p in ps:
        for m, c in p.items():
            s = r.get(m, 0) + c
            if s:
                r[m] = s
            else:
                del r[m]
    return r


def pscale(c, p):
    return {m: c * t for m, t in p.items()} if c else {}


def psub(p, q):
    return padd(p, pscale(-1, q))


def pmul(p, q):
    r = {}
    for a, s in p.items():
        for b, t in q.items():
            r[a + b] = r.get(a + b, 0) + s * t
    return {m: c for m, c in r.items() if c}


def pdet3(a, b, c):
    r = []
    for i, j, k, s in ((0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1), (0, 2, 1, -1), (2, 1, 0, -1), (1, 0, 2, -1)):
        r.append(pscale(s, pmul(pmul(a[i], b[j]), c[k])))
    return padd(*r)


# --------------------------------------------------------------------------
# 4. Theorem 1 over Q: exact decision for given algebras
# --------------------------------------------------------------------------

def structure(n, relations):
    """c[i][j] = coordinates of [e_i, e_j]."""
    c = [[[0] * n for _ in range(n)] for _ in range(n)]
    for (i, j), v in relations.items():
        for k, a in v.items():
            c[i][j][k] += a
            c[j][i][k] -= a
    return c


def br(c, x, y):
    n = len(c)
    r = [0] * n
    for i in range(n):
        if x[i]:
            for j in range(n):
                if y[j]:
                    t, row = x[i] * y[j], c[i][j]
                    for k in range(n):
                        if row[k]:
                            r[k] += t * row[k]
    return r


def is_lie(c, p=0):
    n = len(c)
    e = [[int(i == j) for j in range(n)] for i in range(n)]
    for i, j, k in combinations(range(n), 3):
        s = [u + v + w for u, v, w in zip(br(c, c[i][j], e[k]), br(c, c[j][k], e[i]), br(c, c[k][i], e[j]))]
        if any(t % p if p else t for t in s):
            return False
    return True


def rank(rows):
    a = [list(map(F, r)) for r in rows]
    r = 0
    for col in range(len(a[0]) if a else 0):
        p = next((i for i in range(r, len(a)) if a[i][col]), None)
        if p is None:
            continue
        a[r], a[p] = a[p], a[r]
        for i in range(r + 1, len(a)):
            if a[i][col]:
                q = a[i][col] / a[r][col]
                a[i] = [x - q * y for x, y in zip(a[i], a[r])]
        r += 1
    return r


def wedge_is_zero(c):
    """Is X ^ Y ^ [X,Y] ^ [X,[X,Y]] the zero polynomial in the coordinates of X and Y?"""
    n = len(c)
    x, y = [var(i) for i in range(n)], [var(n + i) for i in range(n)]

    def bracket(u, v):
        out = []
        for k in range(n):
            out.append(padd(*[pscale(c[i][j][k], psub(pmul(u[i], v[j]), pmul(u[j], v[i])))
                              for i, j in combinations(range(n), 2) if c[i][j][k]]))
        return out
    z = bracket(x, y)
    w = bracket(x, z)
    minor = {}
    for i, j in combinations(range(n), 2):
        minor[i, j] = (psub(pmul(x[i], y[j]), pmul(x[j], y[i])), psub(pmul(z[i], w[j]), pmul(z[j], w[i])))
    for i, j, k, l in combinations(range(n), 4):
        s = []
        for (p, q), (r, t), sign in (((i, j), (k, l), 1), ((i, k), (j, l), -1), ((i, l), (j, k), 1),
                                     ((j, k), (i, l), 1), ((j, l), (i, k), -1), ((k, l), (i, j), 1)):
            s.append(pscale(sign, pmul(minor[p, q][0], minor[r, t][1])))
        if padd(*s):
            return False
    return True


def witness(c):
    """An integer pair for which X, Y, [X,Y], [X,[X,Y]] are independent."""
    n = len(c)
    for _ in range(400):
        x, y = ([RND.randint(-3, 3) for _ in range(n)] for _ in range(2))
        z = br(c, x, y)
        if rank([x, y, z, br(c, x, z)]) == 4:
            return x, y
    return None


def by_matrix(d, extra=None):
    """[t, e_j] = sum_k d[k][j] e_k, together with the relations in extra."""
    rel = dict(extra or {})
    for j in range(len(d)):
        rel[0, j + 1] = {k + 1: d[k][j] for k in range(len(d)) if d[k][j]}
    return structure(len(d) + 1, rel)


HEIS = {(1, 2): {3: 1}}
SU2 = {(0, 1): {2: 1}, (1, 2): {0: 1}, (2, 0): {1: 1}}
SL2 = {(0, 1): {1: 2}, (0, 2): {2: -2}, (1, 2): {0: 1}}


def sl2_with_module(n):
    """sl(2) = span(h, e, f) acting on the irreducible module of dimension n + 1."""
    rel = dict(SL2)
    for i in range(n + 1):
        rel[0, 3 + i] = {3 + i: n - 2 * i}
        if i > 0:
            rel[1, 3 + i] = {2 + i: n - i + 1}
        if i < n:
            rel[2, 3 + i] = {4 + i: i + 1}
    return structure(4 + n, rel)


def rational_algebras():
    free = {(1, 2): {4: 1}, (1, 3): {5: 1}, (2, 3): {6: 1}}
    hyperbolic = {(1, 2): {5: 1}, (3, 4): {5: 1}, (0, 1): {1: 1}, (0, 2): {2: 1},
                  (0, 3): {3: 1}, (0, 4): {4: 1}, (0, 5): {5: 2}}
    graded = dict(free)
    graded.update({(0, i): {i: 1 if i <= 3 else 2} for i in range(1, 8)})
    other = dict(free)
    other.update({(0, i): {i: w} for i, w in ((1, 1), (2, 1), (3, 2), (4, 2), (5, 3), (6, 3))})
    double = dict(SU2)
    double.update({(i + 3, j + 3): {k + 3: a for k, a in v.items()} for (i, j), v in SU2.items()})
    closing = [
        ("K^4", structure(4, {})),
        ("Heisenberg + K", structure(4, HEIS)),
        ("D = 1", by_matrix([[1, 0, 0], [0, 1, 0], [0, 0, 1]])),
        ("D = diag(1,1,2)", by_matrix([[1, 0, 0], [0, 1, 0], [0, 0, 2]])),
        ("D = diag(1,0,0)", by_matrix([[1, 0, 0], [0, 0, 0], [0, 0, 0]])),
        ("D = diag(1,1,0)", by_matrix([[1, 0, 0], [0, 1, 0], [0, 0, 0]])),
        ("D = J2(1) + 1", by_matrix([[1, 1, 0], [0, 1, 0], [0, 0, 1]])),
        ("D = J2(0) + J2(0)", by_matrix([[0, 1, 0, 0], [0, 0, 0, 0], [0, 0, 0, 1], [0, 0, 0, 0]])),
        ("D = rotation + rotation", by_matrix([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]])),
        ("Heisenberg, weights 1,1,2", by_matrix([[1, 0, 0], [0, 1, 0], [0, 0, 2]], HEIS)),
        ("complex hyperbolic, dimension 6", structure(6, hyperbolic)),
        ("free 2-step nilpotent on 3 generators, plus K", structure(7, free)),
        ("graded free 2-step, one more vector of weight 2", structure(8, graded)),
    ]
    failing = [
        ("filiform, dimension 4", structure(4, {(0, 1): {2: 1}, (0, 2): {3: 1}})),
        ("D = diag(1,-1,0)", by_matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]])),
        ("D = diag(1,2,3)", by_matrix([[1, 0, 0], [0, 2, 0], [0, 0, 3]])),
        ("D = J2(1) + 2", by_matrix([[1, 1, 0], [0, 1, 0], [0, 0, 2]])),
        ("D = J2(0) + 1", by_matrix([[0, 1, 0], [0, 0, 0], [0, 0, 1]])),
        ("D = J3(1)", by_matrix([[1, 1, 0], [0, 1, 1], [0, 0, 1]])),
        ("D = rotation + 0", by_matrix([[0, -1, 0], [1, 0, 0], [0, 0, 0]])),
        ("D = rotation + 1", by_matrix([[0, -1, 0], [1, 0, 0], [0, 0, 1]])),
        ("Heisenberg, weights 1,0,1", by_matrix([[1, 0, 0], [0, 0, 0], [0, 0, 1]], HEIS)),
        ("Heisenberg, weights 1,-1,0", by_matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]], HEIS)),
        ("Heisenberg, weights 1,2,3", by_matrix([[1, 0, 0], [0, 2, 0], [0, 0, 3]], HEIS)),
        ("Heisenberg, weights 2,-1,1", by_matrix([[2, 0, 0], [0, -1, 0], [0, 0, 1]], HEIS)),
        ("Heisenberg, J2(1)", by_matrix([[1, 1, 0], [0, 1, 0], [0, 0, 2]], HEIS)),
        ("oscillator algebra", by_matrix([[0, -1, 0], [1, 0, 0], [0, 0, 0]], HEIS)),
        ("Heisenberg, 1 + rotation", by_matrix([[1, -1, 0], [1, 1, 0], [0, 0, 2]], HEIS)),
        ("aff(1,R) + aff(1,R)", structure(4, {(0, 1): {1: 1}, (2, 3): {3: 1}})),
        ("aff(1,C) as a real algebra",
         structure(4, {(0, 2): {2: 1}, (0, 3): {3: 1}, (1, 2): {3: 1}, (1, 3): {2: -1}})),
        ("su(2) + R", structure(4, SU2)),
        ("sl(2) + R", structure(4, SL2)),
        ("sl(2) with its 2-dimensional module", sl2_with_module(1)),
        ("sl(2) with its adjoint module", sl2_with_module(2)),
        ("su(2) + su(2)", structure(6, double)),
        ("free 2-step, weights 1,1,2", structure(7, other)),
    ]
    bad = Bad()
    for name, c in closing + failing:
        bad.test(is_lie(c), name)
    check("Jacobi identity for the 36 algebras of dimension 4 to 8 below", bad, [])
    for name, c in closing:
        check("%s: X^Y^[X,Y]^[X,[X,Y]] is the zero polynomial" % name, wedge_is_zero(c), True)
    for name, c in failing:
        check("%s: the polynomial is not zero, and an integer pair does not close" % name,
              (wedge_is_zero(c), witness(c) is not None), (False, True))


# --------------------------------------------------------------------------
# 5. Theorem 2: the matrix S, quaternion algebras, the algebras g_p
# --------------------------------------------------------------------------

def cross_poly(u, v):
    return [psub(pmul(u[(i + 1) % 3], v[(i + 2) % 3]), pmul(u[(i + 2) % 3], v[(i + 1) % 3])) for i in range(3)]


def strict_form():
    s = [[var(3 * i + j) for j in range(3)] for i in range(3)]
    x, y = [var(9 + i) for i in range(3)], [var(12 + i) for i in range(3)]

    def apply(v):
        return [padd(*[pmul(s[i][j], v[j]) for j in range(3)]) for i in range(3)]

    def bracket(u, v):
        return apply(cross_poly(u, v))
    e = [[num(int(i == j)) for j in range(3)] for i in range(3)]
    jac = [padd(*t) for t in zip(*[bracket(e[i], bracket(e[(i + 1) % 3], e[(i + 2) % 3])) for i in range(3)])]
    a = [psub(s[2][1], s[1][2]), psub(s[0][2], s[2][0]), psub(s[1][0], s[0][1])]
    check("[x,y] = S(x cross y): the Jacobi sum on the basis is S a, for symbolic S", jac, apply(a))
    z = cross_poly(x, y)
    check("[x,y] = S(x cross y): det(x, y, [x,y]) = z^T S z with z = x cross y, for symbolic S, x, y",
          pdet3(x, y, bracket(x, y)), padd(*[pmul(z[i], apply(z)[i]) for i in range(3)]))

    # quaternion algebra (a,b): variables a, b, x, y
    pa, pb = var(0), var(1)
    x, y = [var(2 + i) for i in range(3)], [var(5 + i) for i in range(3)]

    def pure_bracket(u, v):                             # basis i, j, k
        c = cross_poly(u, v)
        return [pscale(-2, pmul(pb, c[0])), pscale(-2, pmul(pa, c[1])), pscale(2, c[2])]

    def quaternion(u, v):                               # basis 1, i, j, k; k = ij
        unit = {(1, 1): (0, pa), (2, 2): (0, pb), (3, 3): (0, pscale(-1, pmul(pa, pb))),
                (1, 2): (3, num(1)), (2, 1): (3, num(-1)), (1, 3): (2, pa), (3, 1): (2, pscale(-1, pa)),
                (2, 3): (1, pscale(-1, pb)), (3, 2): (1, pb)}
        r = [[] for _ in range(4)]
        for i, j in product(range(4), repeat=2):
            k, c = unit[i, j] if i and j else (i + j, num(1))
            r[k].append(pmul(c, pmul(u[i], v[j])))
        return [padd(*t) for t in r]
    q1 = [[num(int(i == j)) for j in range(4)] for i in range(4)]
    check("quaternion algebra (a,b): (e_i e_j) e_k = e_i (e_j e_k) on all 64 basis triples, for symbolic a, b",
          all(quaternion(quaternion(u, v), w) == quaternion(u, quaternion(v, w))
              for u, v, w in product(q1, repeat=3)), True)
    u, v = [num(0)] + x, [num(0)] + y
    direct = [psub(s1, s2) for s1, s2 in zip(quaternion(u, v), quaternion(v, u))]
    t = pure_bracket(x, y)
    check("trace-zero part: xy - yx = S(x cross y) with S = diag(-2b, -2a, 2)", direct, [num(0)] + t)
    norm = padd(pscale(-1, pmul(pa, pmul(t[0], t[0]))), pscale(-1, pmul(pb, pmul(t[1], t[1]))),
                pmul(pmul(pa, pb), pmul(t[2], t[2])))
    check("trace-zero part: 2ab det(X, Y, [X,Y]) = n([X,Y]) for symbolic a, b, X, Y",
          pscale(2, pmul(pmul(pa, pb), pdet3(x, y, t))), norm)

    # finite fields: no table satisfies (C3)
    for q, symmetric in ((2, False), (3, False), (4, True), (5, True)):
        add, mul, neg = field(q)
        planes = [v for v in product(range(q), repeat=3) if any(v) and next(c for c in v if c) == 1]
        basis = {}
        for z in planes:
            kernel = [v for v in product(range(q), repeat=3)
                      if any(v) and add[add[mul[z[0]][v[0]]][mul[z[1]][v[1]]]][mul[z[2]][v[2]]] == 0]
            basis[z] = next((u, v) for u in kernel for v in kernel
                            if all(tuple(mul[c][t] for t in u) != v for c in range(q)))

        def cross(u, v):
            return [add[mul[u[i - 2]][v[i - 1]]][neg[mul[u[i - 1]][v[i - 2]]]] for i in range(3)]
        crosses = [(cross(*basis[z]), basis[z]) for z in planes]
        total = strict = 0
        for code in product(range(q), repeat=6 if symmetric else 9):
            if symmetric:
                s0, s1, s2, s3, s4, s5 = code
                m = ((s0, s1, s2), (s1, s3, s4), (s2, s4, s5))
            else:
                m = (code[:3], code[3:6], code[6:])
            total += 1
            for z, (u, v) in crosses:
                w = [add[add[mul[r[0]][z[0]]][mul[r[1]][z[1]]]][mul[r[2]][z[2]]] for r in m]
                n = cross(u, v)
                if add[add[mul[w[0]][n[0]]][mul[w[1]][n[1]]]][mul[w[2]][n[2]]] == 0:
                    break                               # the plane of u, v contains [u,v]
            else:
                strict += 1
        check("F_%d: all %d %s S; a plane contains the bracket of its vectors in every case, so (C3) fails"
              % (q, total, "symmetric" if symmetric else "matrices"), strict, 0)

    # the algebras g_p over Q
    primes = [p for p in range(3, 100, 4) if all(p % d for d in range(2, p))]
    bad = Bad()
    small = [v for v in product(range(-2, 3), repeat=3)]
    for p in (1, 3, 7, 11, 19):
        c = structure(3, {(0, 1): {2: 1}, (2, 0): {1: 1}, (1, 2): {0: p}})
        bad.test(is_lie(c), p)
        for u, v in combinations(small, 2):
            z = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
            if any(z):
                w = [p * z[0], z[1], z[2]]
                bad.test(sum(a * b for a, b in zip(z, w)) > 0, (p, u, v))
    check("g_p for p = 1, 3, 7, 11, 19: X, Y, [X,Y] independent for all independent X, Y in {-2..2}^3", bad, [])
    bad = Bad()
    for p in primes:
        bad.test(all((y * y + z * z) % p for y, z in product(range(p), repeat=2) if y or z), p)
        for q in [1] + primes:
            if q != p:
                bad.test(any((q * x * x + y * y + z * z) % p == 0
                             for x, y, z in product(range(2), range(p), range(p)) if x or y or z), (p, q))
    check("primes p = 3 mod 4 below 100 (%d): y^2 + z^2 has only the zero 0 modulo p, and q x^2 + y^2 + z^2 "
          "has another one for each q = 1 or prime q = 3 mod 4, q != p, below 100" % len(primes), bad, [])

    # characteristic 2: polynomials over F_2 as sets of exponent pairs (s, t)
    def square(z):
        return {(2 * i, 2 * j) for i, j in z}

    def shift(z, a, b):
        return {(i + a, j + b) for i, j in z}
    entries = [{m for k, m in enumerate(((0, 0), (1, 0), (0, 1), (1, 1))) if c >> k & 1} for c in range(16)]
    zeros = sum(1 for z in product(entries, repeat=3)
                if any(z) and not square(z[0]) ^ shift(square(z[1]), 1, 0) ^ shift(square(z[2]), 0, 1))
    check("F_2(s,t): z1^2 + s z2^2 + t z3^2 has no zero among the 4095 triples from span(1, s, t, st)", zeros, 0)
    bad = Bad()

    def times2(a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            a, b = a << 1, b >> 1
        return r

    def parts(a):                                       # a = a0^2 + t a1^2
        return [sum(1 << i for i in range(8) if a >> (2 * i + e) & 1) for e in (0, 1)]
    for abc in product(range(1, 16), repeat=3):
        (a0, a1), (b0, b1), (c0, c1) = map(parts, abc)
        z = (times2(b0, c1) ^ times2(b1, c0), times2(c0, a1) ^ times2(c1, a0), times2(a0, b1) ^ times2(a1, b0))
        if not any(z):                                  # all three pairs are proportional
            z = next((u, v, 0) for u, v in product(range(4), repeat=2)
                     if (u or v) and times2(a0, u) == times2(b0, v) and times2(a1, u) == times2(b1, v))
        value = 0
        for a, u in zip(abc, z):
            value ^= times2(a, times2(u, u))
        bad.test(value == 0, abc)
    check("F_2(t), [K:K^2] = 2: a z1^2 + b z2^2 + c z3^2 has an explicit zero for all 3375 triples of nonzero "
          "polynomials of degree at most 3", bad, [])


# --------------------------------------------------------------------------
# 6. Theorem 3: octonion algebras with symbolic parameters r, s, t
# --------------------------------------------------------------------------

def cd_mul(x, y, params):
    """Cayley-Dickson product (a,b)(c,d) = (ac + g d* b, da + b c*), g the last parameter."""
    if len(x) == 1:
        return [pmul(x[0], y[0])]
    h = len(x) // 2
    g, rest = params[-1], params[:-1]
    a, b, c, d = x[:h], x[h:], y[:h], y[h:]

    def star(v):
        return [v[0]] + [pscale(-1, t) for t in v[1:]]
    left = [padd(u, pmul(g, v)) for u, v in zip(cd_mul(a, c, rest), cd_mul(star(d), b, rest))]
    right = [padd(u, v) for u, v in zip(cd_mul(d, a, rest), cd_mul(b, star(c), rest))]
    return left + right


def octonions():
    params = [var(0), var(1), var(2)]

    def mul(x, y):
        return cd_mul(x, y, params)

    def sub(x, y):
        return [psub(a, b) for a, b in zip(x, y)]

    def com(x, y):
        return sub(mul(x, y), mul(y, x))
    e = [[num(int(i == j)) for j in range(8)] for i in range(8)]
    bad, nonzero, modulo3 = Bad(), 0, 0
    table = {(i, j): mul(e[i], e[j]) for i, j in product(range(8), repeat=2)}
    for i, j, k in product(range(1, 8), repeat=3):
        jac = [padd(*t) for t in zip(com(com(e[i], e[j]), e[k]), com(com(e[j], e[k]), e[i]),
                                     com(com(e[k], e[i]), e[j]))]
        associator = sub(mul(table[i, j], e[k]), mul(e[i], table[j, k]))
        bad.test(jac == [pscale(6, a) for a in associator], (i, j, k))
        nonzero += any(jac)
        modulo3 += any(c % 3 for a in jac for c in a.values())
    check("octonions, symbolic parameters: the Jacobi sum is 6 times the associator on all 343 basis triples", bad, [])
    check("octonions: 168 of the 343 sums are nonzero over Z, none modulo 3", (nonzero, modulo3), (168, 0))
    targets, bad = set(), Bad()
    for i, j in product(range(1, 8), repeat=2):
        if i != j:
            c = [(k, t) for k, t in enumerate(com(e[i], e[j])) if t]
            bad.test(len(c) == 1 and len(c[0][1]) == 1 and abs(list(c[0][1].values())[0]) == 2, (i, j))
            targets.add(c[0][0])
    check("octonions: [e_i, e_j] is 2 times a signed monomial times some e_k, and every e_k occurs",
          (list(bad), targets), ([], set(range(1, 8))))
    x = [num(0)] + [var(3 + i) for i in range(7)]
    y = [num(0)] + [var(10 + i) for i in range(7)]
    xx, xy, yx = mul(x, x), mul(x, y), mul(y, x)
    n = pscale(-1, xx[0])                                # x^2 = -n(x)
    b = pscale(-1, padd(xy[0], yx[0]))                   # xy + yx = -b(x,y)
    check("octonions: x^2 = -n(x) and xy + yx = -b(x,y) are scalars for trace-zero x, y",
          any(any(t) for t in (xx[1:], [padd(p, q) for p, q in zip(xy[1:], yx[1:])])), False)
    lhs = com(x, sub(xy, yx))
    rhs = [padd(pscale(-4, pmul(n, v)), pscale(2, pmul(b, u))) for u, v in zip(x, y)]
    check("octonions: [x,[x,y]] = -4 n(x) y + 2 b(x,y) x for symbolic parameters and trace-zero x, y", lhs, rhs)
    norms = [psub({}, mul(v, v)[0]) for v in e[1:]]
    parity = {tuple(m >> 4 * i & 1 for i in range(3)) for p in norms for m in p}
    check("octonions: the norms of e_1..e_7 are signed monomials in r, s, t with 7 different nonzero "
          "exponent vectors modulo 2",
          (all(len(p) == 1 and abs(list(p.values())[0]) == 1 for p in norms), len(parity), (0, 0, 0) in parity),
          (True, 7, False))


# --------------------------------------------------------------------------
# 7. Theorems 4 and 5: compact Lie algebras in orthogonal bases
# --------------------------------------------------------------------------

def from_matrices(basis, scale):
    """Structure constants and squared lengths for <A,B> = -scale tr(AB), basis orthogonal."""
    n, d = len(basis), len(basis[0])

    def mm(a, b):
        return [[sum(a[i][k] * b[k][j] for k in range(d) if a[i][k]) for j in range(d)] for i in range(d)]

    def form(a, b):
        return -scale * sum(a[i][k] * b[k][i] for i in range(d) for k in range(d))
    g = [form(a, a) for a in basis]
    assert all(form(a, b) == 0 for a, b in combinations(basis, 2))
    c = [[None] * n for _ in range(n)]
    for i, j in product(range(n), repeat=2):
        p, q = mm(basis[i], basis[j]), mm(basis[j], basis[i])
        m = [[u - v for u, v in zip(r, s)] for r, s in zip(p, q)]
        c[i][j] = [F(form(m, basis[k])) / g[k] for k in range(n)]
    return c, g


def so_basis(n):
    out = []
    for i, j in combinations(range(n), 2):
        a = [[0] * n for _ in range(n)]
        a[i][j], a[j][i] = 1, -1
        out.append(a)
    return out


def su3_basis():
    """su(3) as real 6 x 6 matrices: a + ib -> [[a, -b], [b, a]]."""
    def real(re, im):
        return [[re.get((i % 3, j % 3), 0) if i // 3 == j // 3 else
                 (im.get((i % 3, j % 3), 0) * (1 if i >= 3 else -1)) for j in range(6)] for i in range(6)]
    out = []
    for i, j in combinations(range(3), 2):
        out.append(real({(i, j): 1, (j, i): -1}, {}))
        out.append(real({}, {(i, j): 1, (j, i): 1}))
    out.append(real({}, {(0, 0): 1, (1, 1): -1}))
    out.append(real({}, {(0, 0): 1, (1, 1): 1, (2, 2): -2}))
    return out


def direct_sum(*parts):
    n = sum(len(g) for _, g in parts)
    c = [[[F(0)] * n for _ in range(n)] for _ in range(n)]
    metric, s = [], 0
    for d, g in parts:
        m = len(g)
        for i, j, k in product(range(m), repeat=3):
            c[s + i][s + j][s + k] = d[i][j][k]
        metric += g
        s += m
    return c, metric


def inner(g, x, y):
    return sum(a * p * q for a, p, q in zip(g, x, y))


def defect_squared(c, g, x, y):
    """(distance^2 of the unit-normalised [X,[X,Y]] from the span, |[X,[X,Y]]|^2) computed by
    orthogonal projection, for orthogonal x, y of any length."""
    z = br(c, x, y)
    w = br(c, x, z)
    a, b = inner(g, x, x), inner(g, y, y)
    base = []
    for v in (x, y, z):
        for u in base:
            t = F(inner(g, v, u)) / inner(g, u, u)
            v = [p - t * q for p, q in zip(v, u)]
        if any(v):
            base.append(v)
    r = w
    for u in base:
        t = F(inner(g, w, u)) / inner(g, u, u)
        r = [p - t * q for p, q in zip(r, u)]
    unit = F(1) / (a * a * b)
    return inner(g, r, r) * unit, inner(g, w, w) * unit, inner(g, z, z) / F(a * b)


def quadratic_on_quotient(c, x):
    """Does the operator induced by ad X on g/RX satisfy a monic quadratic equation?"""
    n = len(c)
    p = next(i for i in range(n) if x[i])
    rest = [i for i in range(n) if i != p]
    d = []
    for j in rest:
        col = br(c, x, [int(i == j) for i in range(n)])
        t = F(col[p]) / x[p]
        d.append([col[i] - t * x[i] for i in rest])
    m = n - 1
    d2 = [[sum(d[i][k] * d[k][j] for k in range(m) if d[i][k]) for j in range(m)] for i in range(m)]
    one = [[int(i == j) for j in range(m)] for i in range(m)]
    flat = [[t for r in a for t in r] for a in (one, d, d2)]
    keep = [k for k in range(m * m) if any(r[k] for r in flat)]
    return rank([[r[k] for k in keep] for r in flat]) < 3


def generated_dimension(c, x, y, p=1000003):
    n = len(c)
    t = [[[(F(v).numerator * pow(F(v).denominator, -1, p)) % p for v in r] for r in m] for m in c]
    rows, echelon = [], []

    def add(v):
        w = v[:]
        for q, r in echelon:
            if w[q]:
                f = w[q]
                w = [(a - f * b) % p for a, b in zip(w, r)]
        q = next((i for i in range(n) if w[i]), None)
        if q is None:
            return
        f = pow(w[q], -1, p)
        echelon.append((q, [a * f % p for a in w]))
        rows.append(v)
    add([a % p for a in x])
    add([a % p for a in y])
    done = 0
    while done < len(rows):                              # rows: iterated brackets with x or y
        for u in (rows[0], rows[1]):
            add([a % p for a in br(t, u, rows[done])])
        done += 1
    return len(rows)


def compact_algebras():
    so3, so5, so6 = (from_matrices(so_basis(n), F(1, 2)) for n in (3, 5, 6))
    su3 = from_matrices(su3_basis(), F(1, 4))
    line = ([[[F(0)]]], [F(1)])
    so3_wide = (so3[0], [9 * a for a in so3[1]])

    def vec(n, entries):
        return [entries.get(i, 0) for i in range(n)]
    # so(5): basis 12,13,14,15,23,24,25,34,35,45;  so(6): 12,13,14,15,16,23,24,25,26,34,...
    cases = [
        ("so(3) = su(2)", so3, vec(3, {0: 1}), vec(3, {1: 1}), None, 1),
        ("su(2) + R", direct_sum(so3, line), vec(4, {0: 1}), vec(4, {1: 1}), vec(4, {3: 1}), 1),
        ("su(2) + R^3", direct_sum(so3, line, line, line), vec(6, {0: 1}), vec(6, {1: 1}), vec(6, {3: 1}), 1),
        ("su(2) + su(2), metric 9 times larger on the second factor", direct_sum(so3, so3_wide),
         vec(6, {0: 1}), vec(6, {1: 1}), vec(6, {3: 1}), 1),
        ("su(3)", su3, vec(8, {6: 1}), vec(8, {0: 1}), vec(8, {7: 1}), 4),
        ("so(5)", so5, vec(10, {0: 1, 7: 1}), vec(10, {1: 1, 5: -1}), vec(10, {0: 1, 7: -1}), 2),
        ("so(6) + R", direct_sum(so6, line), vec(16, {0: 1, 9: 1}), vec(16, {1: 1, 6: -1}), vec(16, {15: 1}), 2),
    ]
    for name, (c, g), x, u, z, l2 in cases:
        n = len(g)
        bad = Bad()
        for i, j, k in product(range(n), repeat=3):
            bad.test(c[i][j][k] * g[k] == -g[j] * c[i][k][j], (i, j, k))
        bad.test(is_lie(c), "Jacobi")
        t2u = br(c, x, br(c, x, u))
        xx = inner(g, x, x)
        bad.test(t2u == [-l2 * xx * a for a in u] and inner(g, x, u) == 0, "ad_X^2 u = -L^2 u")
        if z:
            bad.test(not any(br(c, x, z)) and inner(g, x, z) == inner(g, u, z) == 0, "z commutes with X")
        check("%s: invariant metric; ad_X^2 u = -L^2 |X|^2 u with L^2 = %d%s"
              % (name, l2, "; [X,z] = 0" if z else ""), bad, [])
        bad = Bad()
        for _ in range(60 if n < 12 else 25):
            p = [RND.randint(-4, 4) for _ in range(n)]
            q = [RND.randint(-4, 4) for _ in range(n)]
            a = inner(g, p, p)
            if not a:
                continue
            t = F(inner(g, p, q)) / a
            q = [v - t * w for v, w in zip(q, p)]
            if not any(q):
                continue
            d2, w2, z2 = defect_squared(c, g, p, q)
            bad.test(z2 <= l2, "norm bound")
            bad.test(d2 == w2 - z2 * z2, "variance formula")
            bad.test(d2 == 0 if z is None else d2 <= F(l2 * l2, 4), "bound for the defect")
            bad.test(z2 == 0 or z is None or d2 < w2, "quotient below 1")
        check("%s, random orthogonal pairs: |[X,Y]|^2 <= L^2, defect^2 = |ad_X^2 Y|^2 - |ad_X Y|^4, defect %s"
              % (name, "0" if z is None else "at most L^2/2"), bad, [])
        if z is None:
            continue
        # Y = (u/|u| + z/|z|)/sqrt 2, for which <T^k Y, Y> is half the value for u/|u|, since T z = 0
        du, dz = inner(g, u, u), inner(g, z, z)
        ratio = F(du) / dz
        root = F(isqrt(ratio.numerator), isqrt(ratio.denominator))
        if root * root == ratio:                        # u + root z is a rational multiple of Y
            got = defect_squared(c, g, x, [a + root * b for a, b in zip(u, z)])[0]
        else:
            tu = br(c, x, u)
            got = inner(g, t2u, t2u) / F(2 * xx * xx * du) - (inner(g, tu, tu) / F(2 * xx * du)) ** 2
        check("%s: the pair X, (u+z)/sqrt(2) has defect exactly L^2/2" % name, got, F(l2 * l2, 4))
        bad = Bad()
        for m in (1, 3, 10, 1000):
            y = [a + m * b for a, b in zip(u, z)]
            d2, w2, _ = defect_squared(c, g, x, y)
            du, dz = inner(g, u, u), m * m * inner(g, z, z)
            bad.test(d2 / w2 == 1 - F(du) / (du + dz), m)
        check("%s: defect^2/|[X,[X,Y]]|^2 = 1 - eps for Y = sqrt(eps) u + sqrt(1-eps) z, four values of eps" % name,
              bad, [])
        bad = Bad()
        samples = [[int(i == j) for j in range(n)] for i in range(n)]
        samples += [[RND.randint(-3, 3) for _ in range(n)] for _ in range(8)]
        for p in samples:
            if any(any(br(c, p, [int(i == j) for j in range(n)])) for i in range(n)):
                bad.test(not quadratic_on_quotient(c, p), p)
        check("%s: no non-central X among the basis and 8 random vectors has [X,[X,Y]] in span(X, Y, [X,Y]) "
              "for all Y" % name, bad, [])
    check("su(2): the operator induced by ad X on g/RX is quadratic for 40 random X",
          all(quadratic_on_quotient(so3[0], [RND.randint(1, 9) for _ in range(3)]) for _ in range(40)), True)

    so4 = from_matrices(so_basis(4), F(1, 2))
    got, expected = [], []
    for part, s, centres in ((so3, 3, (0, 1, 2, 4)), (so4, 6, (0, 3)), (su3, 8, (0, 1)), (so5, 10, (0, 2)),
                             (so6, 15, (0,))):
        for k in centres:
            c, g = direct_sum(part, *[line] * k)
            n = len(g)
            got.append(max(generated_dimension(c, [RND.randint(-9, 9) for _ in range(n)],
                                               [RND.randint(-9, 9) for _ in range(n)]) for _ in range(3)))
            expected.append(s + min(2, k))
    check("dimension generated by a random pair in su(2) + R^k (k = 0, 1, 2, 4), so(4) + R^k (0, 3), su(3) + R^k "
          "(0, 1), so(5) + R^k (0, 2), so(6): dim [g,g] + min(2, k)", got, expected)


# --------------------------------------------------------------------------
# 8. Theorem 6: feature ranks of substructures generated by two and three points
# --------------------------------------------------------------------------

def qmul(a, b):
    w, x, y, z = a
    p, q, r, s = b
    return (w * p - x * q - y * r - z * s, w * q + x * p + y * s - z * r,
            w * r - x * s + y * p + z * q, w * s + x * r - y * q + z * p)


def three_points():
    def unit(plane):
        while True:
            r = [F(RND.randint(-9, 9)) for _ in range(4)]
            if plane:
                r[2:] = [F(0), F(0)]
            n = sum(t * t for t in r)
            if n and r[0] and any(r[1:]):
                return tuple(t / n for t in qmul(r, r))

    def dot(a, b):
        return sum(p * q for p, q in zip(a, b))
    # a point is a tuple of unit quaternions; circles are quaternions a + b i
    models = [
        ("SU(2)", (False,), lambda x, y: (1 + dot(x[0], y[0])) / 2, 3, 5),
        ("SO(3)", (False,), lambda x, y: dot(x[0], y[0]) ** 2, 3, 10),
        ("SU(2) x S^1", (False, True), lambda x, y: F(1, 2) + (dot(x[0], y[0]) + dot(x[1], y[1])) / 4, 5, 7),
        ("SU(2) x SU(2)", (False, False), lambda x, y: F(1, 2) + (dot(x[0], y[0]) + dot(x[1], y[1])) / 4, 5, 9),
        ("S^1 x S^1 x S^1", (True,) * 3,
         lambda x, y: F(1, 2) + (dot(x[0], y[0]) + dot(x[1], y[1]) + dot(x[2], y[2])) / 6, 7, 7),
    ]

    def transfer(x, y, z):
        return tuple(qmul(qmul(a, (b[0], -b[1], -b[2], -b[3])), c) for a, b, c in zip(x, y, z))
    for name, planes, kappa, two, three in models:
        got = []
        for k in (2, 3):
            gens = [tuple(unit(p) for p in planes) for _ in range(k)]
            points, last = list(gens), gens[0]
            while len(points) < 14:                      # a random walk p -> [p, g, h] on the substructure
                last = transfer(last, *RND.sample(gens, 2))
                if last not in points:
                    points.append(last)
            got.append(rank([[kappa(x, y) for y in points] for x in points]))
        check("%s: the readings on 14 points have rank %d if two points generate them, and %d for three points"
              % (name, two, three), tuple(got), (two, three))


def main():
    algebras = f2_dimension_four()
    f2_dimension_five(algebras)
    for q in (4, 5, 7):
        heisenberg_extensions(q)
    rational_algebras()
    strict_form()
    octonions()
    compact_algebras()
    three_points()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
