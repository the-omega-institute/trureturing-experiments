#!/usr/bin/env python3
"""Finite checks for readings on groups in which every point has one zero partner.

A reading is a function f on a group with f(1) = 1, f(1/g) = f(g), positive
semidefinite Gram matrices f(1/x_i * x_j), f >= 0, f(g) = 1 only for g = 1, and
f(k g / k) = f(g).  The statements and the proofs are in
unique-zero-partner-groups.md.

All arithmetic is exact: integers, fractions, residues modulo a prime, and
integer polynomials in a root of unity.  The only floating-point numbers are the
values cos(2 pi j / e) that decide the sign of a character value in one check;
that check demands a margin of 10^-6.  Pseudo-random choices use fixed seeds.

Run: python3 experiments/quantum-geometry/ch39-structure-theorems/unique-zero-partner-groups.py
"""
import math
import random
import sys
from fractions import Fraction as F
from itertools import combinations, product

CHECKS = 0
FAILURES = 0
HALF = F(1, 2)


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
# Exact linear algebra
# --------------------------------------------------------------------------

def psd_rank(k):
    """(positive semidefinite?, rank) of a symmetric matrix of fractions.

    Fraction-free symmetric elimination; every pivot is a principal minor."""
    den = 1
    for row in k:
        for x in row:
            den = den * x.denominator // math.gcd(den, x.denominator)
    a = [[int(x * den) for x in row] for row in k]
    left = list(range(len(a)))
    prev = 1
    rk = 0
    while left:
        if any(a[i][i] < 0 for i in left):
            return False, None
        p = next((i for i in left if a[i][i] > 0), None)
        if p is None:
            return all(a[i][j] == 0 for i in left for j in left), rk
        left.remove(p)
        rk += 1
        rp, piv = a[p], a[p][p]
        for i in left:
            ri, f = a[i], a[i][p]
            for j in left:
                ri[j] = (ri[j] * piv - f * rp[j]) // prev
        prev = piv
    return True, rk


BIG = 2 ** 61 - 1


def rank_mod(rows):
    """Rank modulo the prime 2^61-1; never larger than the true rank."""
    a = [[x.numerator * pow(x.denominator, -1, BIG) % BIG for x in r] for r in rows]
    r = 0
    for c in range(len(a[0])):
        p = next((i for i in range(r, len(a)) if a[i][c]), None)
        if p is None:
            continue
        a[r], a[p] = a[p], a[r]
        inv = pow(a[r][c], -1, BIG)
        top = [x * inv % BIG for x in a[r]]
        a[r] = top
        for i in range(r + 1, len(a)):
            q = a[i][c]
            if q:
                a[i] = [(x - q * y) % BIG for x, y in zip(a[i], top)]
        r += 1
        if r == len(a):
            break
    return r


def simplex_max(c, a, b):
    """max c.x with a x = b, x >= 0 in fractions (Bland's rule); None if infeasible."""
    m, n = len(a), len(a[0])
    t = []
    for i in range(m):
        s = -1 if b[i] < 0 else 1
        t.append([F(s * x) for x in a[i]] + [F(int(i == j)) for j in range(m)] + [F(s * b[i])])
    basis = [n + i for i in range(m)]

    def pivot(i, e):
        pv = t[i][e]
        t[i] = [x / pv for x in t[i]]
        for k in range(m):
            if k != i and t[k][e]:
                q = t[k][e]
                t[k] = [x - q * y for x, y in zip(t[k], t[i])]
        basis[i] = e

    def run(cost, ncols):
        while True:
            e = next((j for j in range(ncols)
                      if cost[j] - sum(cost[basis[i]] * t[i][j] for i in range(m) if t[i][j]) > 0), None)
            if e is None:
                return sum(cost[basis[i]] * t[i][-1] for i in range(m))
            rows = [(t[i][-1] / t[i][e], basis[i], i) for i in range(m) if t[i][e] > 0]
            if not rows:
                raise ValueError("unbounded")
            pivot(min(rows)[2], e)

    if run([F(0)] * n + [F(-1)] * m, n + m) < 0:
        return None
    for i in range(m):
        if basis[i] >= n:
            e = next((j for j in range(n) if t[i][j]), None)
            if e is not None:
                pivot(i, e)
    return run([F(x) for x in c] + [F(0)] * m, n)


# --------------------------------------------------------------------------
# Finite groups and exact character tables
# --------------------------------------------------------------------------

def is_prime(n):
    return n > 1 and all(n % q for q in range(2, math.isqrt(n) + 1))


def cyclotomic(n):
    """Coefficients of the n-th cyclotomic polynomial, constant term first."""
    num = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d == 0:
            den = cyclotomic(d)
            quo = []
            num = num[:]
            for i in range(len(num) - len(den), -1, -1):
                q = num[i + len(den) - 1]
                quo.append(q)
                for j, y in enumerate(den):
                    num[i + j] -= q * y
            num = quo[::-1]
    return num


class Group:
    """A finite group given by permutation generators; element 0 is the identity."""

    def __init__(self, name, gens):
        self.name = name
        one = tuple(range(len(gens[0])))
        seen, todo = {one}, [one]
        while todo:
            a = todo.pop()
            for g in gens:
                b = tuple(a[i] for i in g)
                if b not in seen:
                    seen.add(b)
                    todo.append(b)
        el = [one] + sorted(seen - {one})
        ix = {x: i for i, x in enumerate(el)}
        n = self.n = len(el)
        self.fix = [F(sum(i == x for i, x in enumerate(g)), len(one)) for g in el]
        self.mul = [[ix[tuple(a[i] for i in b)] for b in el] for a in el]
        self.inv = [row.index(0) for row in self.mul]
        self.cls = [-1] * n
        self.classes = []
        for g in range(n):
            if self.cls[g] < 0:
                c = sorted({self.mul[self.mul[k][g]][self.inv[k]] for k in range(n)})
                for x in c:
                    self.cls[x] = len(self.classes)
                self.classes.append(c)
        self.centre = [c[0] for c in self.classes if len(c) == 1]
        self.involutions = [g for g in range(1, n) if self.mul[g][g] == 0]
        self.central_involutions = [g for g in self.involutions if g in self.centre]
        self.table()

    def power(self, g, k):
        r = 0
        for _ in range(k):
            r = self.mul[r][g]
        return r

    def table(self):
        """Irreducible characters by the method of Burnside and Dixon.

        chi[l][c][j] is the multiplicity of the eigenvalue zeta^j of the l-th
        irreducible representation on class c, zeta = exp(2 pi i / e)."""
        n, r = self.n, len(self.classes)
        reps = [c[0] for c in self.classes]
        size = [len(c) for c in self.classes]
        order = []
        for g in reps:
            k, x = 1, g
            while x:
                x = self.mul[x][g]
                k += 1
            order.append(k)
        e = 1
        for k in order:
            e = e * k // math.gcd(e, k)
        self.e = e
        p = 20011
        while not (is_prime(p) and p % e == 1 % e):
            p += 1
        rnd = random.Random(5)
        # a[i][j][k] = number of (x, y) in C_i x C_j with x y = reps[k]
        a = [[[0] * r for _ in range(r)] for _ in range(r)]
        for x in range(n):
            for k in range(r):
                a[self.cls[x]][self.cls[self.mul[self.inv[x]][reps[k]]]][k] += 1
        while True:
            w = [rnd.randrange(p) for _ in range(r)]
            m = [[sum(w[i] * a[i][j][k] for i in range(r)) % p for k in range(r)] for j in range(r)]
            v = [rnd.randrange(p) for _ in range(r)]
            kry = [v]
            for _ in range(r):
                u = kry[-1]
                kry.append([sum(x * y for x, y in zip(row, u)) % p for row in m])
            # solve sum_{i<r} c_i M^i v = -M^r v
            s = [[kry[i][j] for i in range(r)] + [-kry[r][j] % p] for j in range(r)]
            ok = True
            for c in range(r):
                q = next((i for i in range(c, r) if s[i][c]), None)
                if q is None:
                    ok = False
                    break
                s[c], s[q] = s[q], s[c]
                iv = pow(s[c][c], -1, p)
                s[c] = [x * iv % p for x in s[c]]
                for i in range(r):
                    if i != c and s[i][c]:
                        f = s[i][c]
                        s[i] = [(x - f * y) % p for x, y in zip(s[i], s[c])]
            if not ok:
                continue
            poly = [s[i][r] for i in range(r)] + [1]
            roots = []
            for x in range(p):
                h = 0
                for c in reversed(poly):
                    h = (h * x + c) % p
                if h == 0:
                    roots.append(x)
            if len(roots) == r:
                break
        gen = next(g for g in range(2, p) if all(pow(g, (p - 1) // q, p) != 1
                                                 for q in range(2, p) if (p - 1) % q == 0 and is_prime(q))) if e > 1 else 1
        zeta = pow(gen, (p - 1) // e, p)
        invc = [self.cls[self.inv[g]] for g in reps]
        powers = [[self.cls[self.power(g, k)] for k in range(e)] for g in reps]
        chars = []
        for x in roots:
            quo = [0] * r                               # poly / (t - x)
            h = 0
            for i in range(r, 0, -1):
                h = (h * x + poly[i]) % p
                quo[i - 1] = h
            om = [sum(quo[i] * kry[i][j] for i in range(r)) % p for j in range(r)]
            iv = pow(om[0], -1, p)
            om = [y * iv % p for y in om]
            nrm = sum(om[k] * om[invc[k]] * pow(size[k], -1, p) for k in range(r)) % p
            d2 = n * pow(nrm, -1, p) % p
            d = next(d for d in range(1, n + 1) if d * d % p == d2)
            val = [d * om[k] * pow(size[k], -1, p) % p for k in range(r)]
            ie = pow(e, -1, p)
            row = []
            for k in range(r):
                row.append(tuple(sum(val[powers[k][t]] * pow(zeta, -j * t % e, p) for t in range(e)) * ie % p
                                 for j in range(e)))
            chars.append((d, row))
        chars.sort(key=lambda t: (t[0], [tuple(-y for y in x) for x in t[1]]))
        self.deg = [d for d, _ in chars]
        self.chi = [row for _, row in chars]
        self.bar = [next(j for j in range(r) if self.chi[j] == [tuple(x[-t % e] for t in range(e)) for x in row])
                    for row in self.chi]
        self.size = size
        self.triv = next(i for i in range(r) if self.deg[i] == 1 and all(x[0] == 1 for x in self.chi[i]))
        # reduction of zeta^j modulo the cyclotomic polynomial
        phi = cyclotomic(e)
        self.red = []
        cur = [1] + [0] * (len(phi) - 2)
        for _ in range(e):
            self.red.append(cur)
            top = cur[-1]
            cur = [0] + cur[:-1]
            cur = [x - top * y for x, y in zip(cur, phi)]

    def algebraic(self, mult):
        """The number sum_j mult[j] zeta^j in the basis 1, zeta, ..., of Q(zeta)."""
        out = [0] * len(self.red[0])
        for j, m in enumerate(mult):
            if m:
                for i, y in enumerate(self.red[j]):
                    out[i] += m * y
        return out

    def orthonormal(self):
        """Exact row orthogonality, multiplicities summing to the degree, sum d^2 = n."""
        r, e = len(self.classes), self.e
        if sum(d * d for d in self.deg) != self.n:
            return False
        for i in range(r):
            if any(sum(x) != self.deg[i] for x in self.chi[i]):
                return False
            for j in range(i, r):
                tot = [0] * e
                for k in range(r):
                    for s, x in enumerate(self.chi[i][k]):
                        if x:
                            for t, y in enumerate(self.chi[j][k]):
                                if y:
                                    tot[(s - t) % e] += self.size[k] * x * y
                val = self.algebraic(tot)
                if val != [self.n if i == j else 0] + [0] * (len(val) - 1):
                    return False
        return True

    def real_parts(self):
        """Re chi as fractions if all of them are rational, else None."""
        out = []
        for row in self.chi:
            line = []
            for x in row:
                v = self.algebraic([x[t] + x[-t % self.e] for t in range(self.e)])
                if any(v[1:]):
                    return None
                line.append(F(v[0], 2))
            out.append(line)
        return out

    def odd(self, z):
        c = self.cls[z]
        return [i for i in range(len(self.deg)) if self.chi[i][c][0] == 0]

    def faithful(self, s):
        """No class except the identity lies in all kernels."""
        return all(any(self.chi[i][k][0] != self.deg[i] for i in s) for k in range(1, len(self.classes)))

    def orbits(self, s):
        return sorted({tuple(sorted({i, self.bar[i]})) for i in s})

    def cost(self, orbs):
        return sum(self.deg[i] ** 2 for o in orbs for i in o)

    def least(self, z):
        """1 + least sum of d^2 over conjugation-closed jointly faithful odd sets."""
        orb = sorted(self.orbits(self.odd(z)), key=lambda o: self.cost([o]))
        best = self.n
        for k in range(1, len(orb) + 1):
            if sum(self.cost([o]) for o in orb[:k]) >= best:
                break
            for s in combinations(orb, k):
                w = self.cost(s)
                if w < best and self.faithful([i for o in s for i in o]):
                    best = w
        return 1 + best

    def gram(self, f):
        return [[f[self.mul[self.inv[x]][y]] for y in range(self.n)] for x in range(self.n)]

    def is_class(self, f):
        return all(f[g] == f[self.classes[self.cls[g]][0]] for g in range(self.n))

    def is_kernel(self, f):
        """One-sided reading: returns (is one, rank)."""
        if f[0] != 1 or min(f) < 0 or any(x == 1 for x in f[1:]):
            return False, None
        if any(f[self.inv[g]] != f[g] for g in range(self.n)):
            return False, None
        return psd_rank(self.gram(f))


def cyc(n):
    return tuple((i + 1) % n for i in range(n))


def direct(*gs):
    out, total, off = [], sum(len(g[0]) for g in gs), 0
    for g in gs:
        d = len(g[0])
        for q in g:
            out.append(tuple(range(off)) + tuple(off + x for x in q) + tuple(range(off + d, total)))
        off += d
    return out


def dih(n):
    return [cyc(n), tuple(-i % n for i in range(n))]


def matrices(q, *gens):
    """Regular permutation representation of a matrix group over F_q."""
    d = len(gens[0])

    def mm(a, b):
        return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(d)) % q for j in range(d)) for i in range(d))
    gens = [tuple(tuple(x % q for x in row) for row in g) for g in gens]
    one = tuple(tuple(int(i == j) for j in range(d)) for i in range(d))
    el, i = [one], 0
    seen = {one}
    while i < len(el):
        for g in gens:
            h = mm(el[i], g)
            if h not in seen:
                seen.add(h)
                el.append(h)
        i += 1
    ix = {x: i for i, x in enumerate(el)}
    return [tuple(ix[mm(x, g)] for x in el) for g in gens]


def dic(n):
    """Dicyclic group of order 4n: a^(2n) = 1, x^2 = a^n, x a = a^(-1) x."""
    el = [(i, s) for i in range(2 * n) for s in range(2)]

    def mul(u, v):
        return ((u[0] + (-v[0] if u[1] else v[0]) + (n if u[1] and v[1] else 0)) % (2 * n), (u[1] + v[1]) % 2)
    ix = {x: i for i, x in enumerate(el)}
    return [tuple(ix[mul(x, g)] for x in el) for g in ((1, 0), (0, 1))]


def kron(a, b):
    return [[x * y for x in ra for y in rb] for ra in a for rb in b]


def finite_groups():
    """The test groups: Cn cyclic of order n, Dn dihedral of order 2n, Dicn dicyclic of order 4n, Q16 = Dic4,
    2O binary octahedral, C4*D4 central product, M16 = <a, b | a^8 = b^2 = 1, b a b = a^5>,
    2^(1+4)+ and 2^(1+4)- the extraspecial groups of order 32."""
    c2 = [cyc(2)]
    sx, sz, iy, one = [[0, 1], [1, 0]], [[1, 0], [0, -1]], [[0, 1], [-1, 0]], [[1, 0], [0, 1]]
    q8 = dic(2)
    specs = [("C%d" % n, [cyc(n)]) for n in range(2, 13)]
    specs += [("C2^2", direct(c2, c2)), ("C2^3", direct(c2, c2, c2)), ("C2^4", direct(c2, c2, c2, c2)),
              ("C2xC4", direct(c2, [cyc(4)])), ("C2xC6", direct(c2, [cyc(6)])),
              ("S3", dih(3)), ("D4", dih(4)), ("D5", dih(5)), ("D6", dih(6)), ("D8", dih(8)),
              ("Q8", q8), ("Dic3", dic(3)), ("Q16", dic(4)), ("Dic5", dic(5)),
              ("A4", [(1, 2, 0, 3), (1, 0, 3, 2)]), ("S4", [(1, 2, 3, 0), (1, 0, 2, 3)]),
              ("A5", [(1, 2, 0, 3, 4), (0, 1, 3, 4, 2)]),
              ("SL(2,3)", matrices(3, [[1, 1], [0, 1]], [[1, 0], [1, 1]])),
              ("GL(2,3)", matrices(3, [[1, 1], [0, 1]], [[1, 0], [1, 1]], [[2, 0], [0, 1]])),
              ("2O", matrices(17, [[2, 0], [0, 9]], [[11, 11], [10, 7]])),
              ("SL(2,5)", matrices(5, [[1, 1], [0, 1]], [[1, 0], [1, 1]])),
              ("C4*D4", matrices(5, sx, sz, [[2, 0], [0, 2]])),
              ("M16", matrices(17, [[2, 0], [0, -2]], sx)),
              ("C2xS3", direct(c2, dih(3))), ("C2xD4", direct(c2, dih(4))), ("C2xQ8", direct(c2, q8)),
              ("S3xC4", direct(dih(3), [cyc(4)])),
              ("C2xA4", direct(c2, [(1, 2, 0, 3), (1, 0, 3, 2)])),
              ("C2xS4", direct(c2, [(1, 2, 3, 0), (1, 0, 2, 3)])),
              ("2^(1+4)+", matrices(5, kron(sx, one), kron(sz, one), kron(one, sx), kron(one, sz))),
              ("2^(1+4)-", matrices(5, kron(sx, one), kron(sz, one), kron(one, iy),
                                    kron(one, [[2, 0], [0, -2]])))]
    return [Group(name, gens) for name, gens in specs]


# least ranks 1 + m(G, z), one entry for every central involution z
EXPECTED = {
    "C2": [2], "C3": [], "C4": [3], "C5": [], "C6": [3], "C7": [], "C8": [3], "C9": [], "C10": [3], "C11": [],
    "C12": [3], "C2^2": [3] * 3, "C2^3": [4] * 7, "C2^4": [5] * 15, "C2xC4": [4, 4, 5], "C2xC6": [4] * 3,
    "S3": [], "D4": [5], "D5": [], "D6": [5], "D8": [5], "Q8": [5], "Dic3": [5], "Q16": [5], "Dic5": [5],
    "A4": [], "S4": [], "A5": [], "SL(2,3)": [5], "GL(2,3)": [9], "2O": [5], "SL(2,5)": [5], "C4*D4": [9],
    "M16": [9], "C2xS3": [5], "C2xD4": [6, 6, 9], "C2xQ8": [6, 6, 9], "S3xC4": [9], "C2xA4": [10],
    "C2xS4": [10], "2^(1+4)+": [17], "2^(1+4)-": [17]}


def explicit(p, zg, c):
    """f_z(g) of Theorem 1 from p(g), p(zg) and c = p(z)."""
    return HALF + ((1 + p) ** 2 - (1 + zg) ** 2) / (2 * (4 - (1 + c) ** 2))


def check_theorem_1(groups):
    bad = {k: Bad() for k in ("start", "kernel", "zero", "rank", "central", "single")}
    central = other = 0
    for G in groups:
        if G.n > 48:
            continue
        third = F(1, 3)
        delta = [F(int(g == 0)) for g in range(G.n)]
        cen = [F(int(g in G.centre)) for g in range(G.n)]
        starts = [delta, [(x + y) / 2 for x, y in zip(delta, cen)], [third + 2 * third * x for x in G.fix]]
        if G.n > 24:
            starts = starts[:1] + starts[2:]
        single = [c[0] for c in G.classes if len(c) == 1 and c[0] and G.inv[c[0]] == c[0]]
        bad["single"].test(single == G.central_involutions, G.name)
        for p in starts:
            ok, r = G.is_kernel(p)
            bad["start"].test(ok and G.is_class(p), G.name)
            for z in G.involutions:
                f = [explicit(p[g], p[G.mul[z][g]], p[z]) for g in range(G.n)]
                ok, rf = G.is_kernel(f)
                bad["kernel"].test(ok, (G.name, z))
                bad["zero"].test([g for g in range(G.n) if f[g] == 0] == [z], (G.name, z))
                bad["rank"].test(ok and rf <= 1 + (r + 1) * (r + 2) // 2, (G.name, z))
                bad["central"].test(G.is_class(f) == (z in G.centre), (G.name, z))
                central += z in G.centre
                other += z not in G.centre
    n = sum(G.n <= 48 for G in groups)
    check("%d groups of order at most 48: the starting functions p are readings" % n, bad["start"], [])
    check("(p, z) with z an involution: 178 cases with z central and 332 with z not central", (central, other), (178, 332))
    check("f_z is a one-sided reading in every case", bad["kernel"], [])
    check("f_z has the single zero z in every case", bad["zero"], [])
    check("rank f_z <= 1 + (r+1)(r+2)/2 in every case", bad["rank"], [])
    check("f_z is a class function exactly when z is central", bad["central"], [])
    check("inverse-closed classes with one element other than 1 are exactly the central involutions", bad["single"], [])


# --------------------------------------------------------------------------
# Quaternions, rotations
# --------------------------------------------------------------------------

RND = random.Random(20261224)


def qm(a, b):
    return (a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
            a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
            a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
            a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0])


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def rq(size=5):
    """A rational unit quaternion."""
    u = [F(RND.randint(-size, size), RND.randint(1, 4)) for _ in range(3)]
    s = sum(t * t for t in u)
    return ((1 - s) / (1 + s),) + tuple(2 * t / (1 + s) for t in u)


def rotation(q):
    """Matrix of the rotation v -> q v q^{-1} for an integer quaternion q."""
    n = dot(q, q)
    conj = (q[0], -q[1], -q[2], -q[3])
    cols = []
    for e in ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)):
        cols.append([F(x, n) for x in qm(qm(q, e), conj)[1:]])
    return tuple(tuple(cols[j][i] for j in range(3)) for i in range(3))


def tmul(a, b):
    """a^T b."""
    return tuple(tuple(sum(a[k][i] * b[k][j] for k in range(3)) for j in range(3)) for i in range(3))


def check_lie_examples():
    bad = Bad()
    count = 0
    for q in product(range(-3, 4), repeat=4):
        if any(q):
            g = rotation(q)
            f = (1 + (g[0][0] + g[1][1]) / 2) / 2
            bad.test(0 <= f <= 1 and (f == 1) == (not any(q[1:])) and (f == 0) == (not any(q[:3])), q)
            count += 1
    check("SO(3), f = (1+(g11+g22)/2)/2 on %d integer quaternions: 1 only at 1, 0 only at diag(-1,-1,1)" % count,
          bad, [])
    rots = [rotation(tuple(RND.randint(-4, 4) for _ in range(3)) + (RND.randint(1, 4),)) for _ in range(12)]
    gram = [[(1 + (h[0][0] + h[1][1]) / 2) / 2 for h in (tmul(x, y) for y in rots)] for x in rots]
    check("SO(3): this one-sided reading has a positive semidefinite Gram matrix of rank 7 on 12 rotations",
          psd_rank(gram), (True, 7))
    z = ((-1, 0, 0), (0, -1, 0), (0, 0, 1))

    def p3(g):
        return (1 + F(g[0][0] + g[1][1] + g[2][2]) / 3) / 2

    def fz3(g):
        return explicit(p3(g), p3(tmul(z, g)), p3(z))
    bad = Bad()
    for q in product(range(-2, 3), repeat=4):
        if any(q):
            f = fz3(rotation(q))
            bad.test(0 <= f <= 1 and (f == 1) == (not any(q[1:])) and (f == 0) == (not any(q[:3])), q)
    check("SO(3), f_z from p = (1+tr/3)/2 and z = diag(-1,-1,1): 1 only at 1, 0 only at z", bad, [])
    check("the same f_z is positive semidefinite on 12 rotations",
          psd_rank([[fz3(tmul(x, y)) for y in rots] for x in rots])[0], True)
    k = rotation((1, 1, 1, 1))
    ktz = tmul(k, z)
    conj = tuple(tuple(sum(ktz[i][m] * k[m][j] for m in range(3)) for j in range(3)) for i in range(3))
    check("and it is not a class function: its value at another half-turn", fz3(conj) > 0, True)

    # SU(2)^k
    def sample(f, k, count):
        pts = [tuple(rq() for _ in range(k)) for _ in range(count)]
        return rank_mod([[f([dot(a, b) for a, b in zip(x, y)]) for y in pts] for x in pts])

    bad = Bad()
    for i in range(-20, 21):
        x = F(i, 20)
        bad.test(explicit((1 + x) / 2, (1 - x) / 2, F(0)) == (1 + x) / 2, x)
    check("SU(2): starting from p = (1+Re q)/2 the formula returns p", bad, [])
    check("SU(2): (1+Re q)/2 has rank 5 on 9 sample points", sample(lambda n: (1 + n[0]) / 2, 1, 9), 5)

    def two(n):
        return explicit((1 + (n[0] + n[1]) / 2) / 2, (1 + (-n[0] + n[1]) / 2) / 2, HALF)
    check("SU(2)^2, z = (-1,1), p = (1+(n1+n2)/2)/2: f_z has rank 21, the least possible", sample(two, 2, 30), 21)
    for k in (1, 2, 3):
        def cells(n):
            r = F(1)
            for x in n:
                r *= x
            return (1 + r) / 2
        check("N = %d cells: the reading (1+n1...nN)/2 has rank 1+4^N" % k, sample(cells, k, 4 ** k + 6), 1 + 4 ** k)
    bad = Bad()
    seen = []
    for k in (1, 2, 3):
        for mask in range(1, 2 ** k):
            A = [i for i in range(k) if mask >> i & 1]
            B = [i for i in range(k) if i not in A]

            def f(n):
                return (1 + (sum(n[i] for i in A) + sum(n[j] * n[A[0]] for j in B)) / k) / 2
            want = 1 + 4 * len(A) + 16 * len(B)
            seen.append(want)
            bad.test(sample(f, k, want + 4) == want, (k, mask))
            zeros = [s for s in product((1, -1), repeat=k) if f([F(x) for x in s]) == 0]
            bad.test(zeros == [tuple(-1 if i in A else 1 for i in range(k))], (k, mask))
    check("SU(2)^k, k <= 3: the reading of Theorem 3 has rank 1+4a+16(k-a) and vanishes at z only among sign vectors",
          (bad, len(seen)), ([], 11))


# --------------------------------------------------------------------------
# Theorem 2 on finite groups
# --------------------------------------------------------------------------

def check_theorem_2(groups):
    bad = Bad()
    for G in groups:
        bad.test(G.orthonormal(), G.name)
    check("%d finite groups: character tables satisfy the orthogonality relations exactly" % len(groups), bad, [])
    got = {G.name: sorted(G.least(z) for z in G.central_involutions) for G in groups}
    for name, want in EXPECTED.items():
        check("%s: %s" % (name, "least ranks 1+m(G,z) over the central involutions z are %s" % want if want
                          else "no central involution"), got[name], want)
    bad = Bad()
    five = 0
    for G in groups:
        if len(G.centre) == G.n:
            continue
        for z in G.central_involutions:
            r = G.least(z)
            # a faithful self-conjugate irreducible of dimension 2 with z -> -1
            small = any(G.deg[i] == 2 and G.bar[i] == i and G.faithful([i]) for i in G.odd(z))
            bad.test(r >= 5 and (r == 5) == small, G.name)
            five += r == 5
    check("nonabelian groups: rank at least 5, and 5 (11 cases) exactly with an odd faithful self-conjugate "
          "2-dimensional irreducible",
          (bad, five), ([], 11))

    lps = fits = 0
    low, shape = Bad(), Bad()
    names = []
    for G in groups:
        orb = G.orbits(range(len(G.deg)))
        if not G.central_involutions or len(orb) > 12:
            continue
        re = G.real_parts()
        if re is None:
            continue
        names.append(G.name)
        for z in G.central_involutions:
            cz = G.cls[z]
            rest = [k for k, c in enumerate(G.classes) if k not in (0, cz) and k <= G.cls[G.inv[c[0]]]]
            cols = [0, cz] + rest
            r = G.least(z)
            odd = set(G.odd(z))
            for k in range(1, len(orb) + 1):
                for s in combinations(orb, k):
                    lam = [i for o in s for i in o]
                    if G.cost(s) > r or not G.faithful(lam):
                        continue
                    # f = sum over s of (t + s_o) psi_o; maximize t with f(1) = 1, f(z) = 0, f >= 0
                    psi = [[sum(re[i][c] for i in o) for c in cols] for o in s]
                    a = []
                    for j in range(len(cols)):
                        a.append([sum(q[j] for q in psi)] + [q[j] for q in psi]
                                 + [F(-1 if i + 2 == j else 0) for i in range(len(rest))])
                    v = simplex_max([1] + [0] * (len(s) + len(rest)), a, [1, 0] + [0] * len(rest))
                    good = v is not None and v > 0
                    if G.cost(s) < r:
                        lps += 1
                        low.test(not good, (G.name, s))
                    else:
                        fits += good
                        shape.test(good == (G.triv in lam and all(i == G.triv or i in odd for i in lam)), (G.name, s))
    check("21 groups are treated by linear programs", len(names), 21)
    check("no reading that vanishes at z has rank below 1+m(G,z): %d linear programs over all smaller supports" % lps,
          (low, lps), ([], 930))
    check("at rank 1+m(G,z) exactly %d supports occur: the trivial character with a minimal odd set" % fits,
          (shape, fits), ([], 76))

    # the pair (p, q): f = ((1+q)/2)^2 = (p+q)/2 with p = (1+q^2)/2
    bad = Bad()
    pairs = 0
    for G in groups:
        if G.n > 24 or not G.central_involutions:
            continue
        re = G.real_parts()
        if re is None:
            continue
        for z in G.central_involutions:
            lam = G.odd(z)
            q = [sum(re[i][G.cls[g]] * G.deg[i] for i in lam) / F(sum(G.deg[i] ** 2 for i in lam)) for g in range(G.n)]
            f = [((1 + x) / 2) ** 2 for x in q]
            ok, rf = G.is_kernel(f)
            rp = psd_rank(G.gram([(1 + x * x) / 2 for x in q]))[1]
            rq_ = psd_rank(G.gram(q))[1]
            bad.test(ok and rf == rp + rq_ and [g for g in range(G.n) if f[g] == 0] == [z], (G.name, z))
            pairs += 1
    check("rank f = rank p + rank q for f = ((1+q)/2)^2, p = (1+q^2)/2, on %d pairs (G, z)" % pairs, (bad, pairs), ([], 50))


# --------------------------------------------------------------------------
# Theorem 3: tables for Lie groups
# --------------------------------------------------------------------------

def cartan(t, n):
    """a[i][j] = <alpha_i, alpha_j^vee>, Bourbaki numbering."""
    a = [[2 if i == j else 0 for j in range(n)] for i in range(n)]
    if t == "E":
        edges = [(0, 2), (2, 3), (1, 3)] + [(i, i + 1) for i in range(3, n - 1)]
    elif t == "D":
        edges = [(i, i + 1) for i in range(n - 2)] + [(n - 3, n - 1)]
    else:
        edges = [(i, i + 1) for i in range(n - 1)]
    for i, j in edges:
        a[i][j] = a[j][i] = -1
    if t == "B":
        a[n - 2][n - 1] = -2
    if t == "C":
        a[n - 1][n - 2] = -2
    if t == "G":
        a[1][0] = -3
    if t == "F":
        a[1][2] = -2
    return a


def inverse(a):
    n = len(a)
    m = [[F(x) for x in row] + [F(int(i == j)) for j in range(n)] for i, row in enumerate(a)]
    for c in range(n):
        p = next(i for i in range(c, n) if m[i][c])
        m[c], m[p] = m[p], m[c]
        m[c] = [x / m[c][c] for x in m[c]]
        for i in range(n):
            if i != c and m[i][c]:
                m[i] = [x - m[i][c] * y for x, y in zip(m[i], m[c])]
    return [row[n:] for row in m]


class Lie:
    """Simply connected group of a sum of simple types; weights in fundamental coordinates."""

    def __init__(self, comps):
        n = self.n = sum(r for _, r in comps)
        a = self.a = [[0] * n for _ in range(n)]
        self.blocks, off = [], 0
        for t, r in comps:
            for i, row in enumerate(cartan(t, r)):
                a[off + i][off:off + r] = row
            self.blocks.append(range(off, off + r))
            off += r
        inv = inverse(a)
        # a central element is the tuple of its values (mod 1) on the fundamental weights
        gens = [tuple(inv[i][j] % 1 for i in range(n)) for j in range(n)]
        self.zero = tuple([F(0)] * n)
        self.centre = self.span(gens)
        # positive coroots in simple coroots: roots of the transposed matrix
        cr = {tuple(int(i == j) for j in range(n)) for i in range(n)}
        todo = list(cr)
        while todo:
            v = todo.pop()
            for i in range(n):
                c = sum(v[j] * a[i][j] for j in range(n))
                w = tuple(v[j] - (c if j == i else 0) for j in range(n))
                if min(w) >= 0 and w not in cr:
                    cr.add(w)
                    todo.append(w)
        self.coroots = sorted(cr)

    def span(self, gens):
        s, todo = {self.zero}, [self.zero]
        while todo:
            x = todo.pop()
            for g in gens:
                y = tuple((u + v) % 1 for u, v in zip(x, g))
                if y not in s:
                    s.add(y)
                    todo.append(y)
        return sorted(s)

    def dim(self, lam):
        num = den = 1
        for c in self.coroots:
            num *= sum(x * (y + 1) for x, y in zip(c, lam))
            den *= sum(c)
        if num % den:
            raise ArithmeticError("dimension is not an integer")
        return num // den

    def small(self, bound):
        """All irreducibles of dimension <= bound; the dimension grows in every coordinate."""
        out, todo, seen = {}, [tuple([0] * self.n)], set()
        while todo:
            lam = todo.pop()
            if lam in seen:
                continue
            seen.add(lam)
            d = self.dim(lam)
            if d <= bound:
                out[lam] = d
                todo += [lam[:i] + (lam[i] + 1,) + lam[i + 1:] for i in range(self.n)]
        return out

    def dual(self, lam):
        v = list(lam)
        while True:
            j = next((j for j in range(self.n) if v[j] > 0), None)
            if j is None:
                return tuple(-x for x in v)
            c = v[j]
            v = [v[i] - c * self.a[j][i] for i in range(self.n)]

    def orbit(self, lam):
        s, todo = {tuple(lam)}, [tuple(lam)]
        while todo:
            v = todo.pop()
            for j in range(self.n):
                w = tuple(v[i] - v[j] * self.a[j][i] for i in range(self.n))
                if w not in s:
                    s.add(w)
                    todo.append(w)
        return s


def value(z, lam):
    return sum(x * y for x, y in zip(z, lam)) % 1


def least_ranks(L, bound, kernel=()):
    """{order-two central element z of L/K: least rank}, complete if every rank <= 1 + bound^2."""
    K = set(L.span(kernel))
    cosets = {}
    for z in L.centre:
        cosets.setdefault(min(tuple((x + y) % 1 for x, y in zip(z, k)) for k in K), z)
    centre = [z for z in cosets if z not in K]
    irr = {lam: d for lam, d in L.small(bound).items() if all(value(k, lam) == 0 for k in K)}
    out = []
    for z in centre:
        if tuple(2 * x % 1 for x in z) not in K:
            continue
        items = {}
        for lam, d in irr.items():
            if value(z, lam) == HALF:
                key = (tuple(value(y, lam) != 0 for y in centre), tuple(any(lam[i] for i in b) for b in L.blocks))
                cost = d * d * (1 if L.dual(lam) == lam else 2)
                items[key] = min(items.get(key, cost), cost)
        keys = sorted(items, key=lambda k: (items[k], k))
        best = [bound ** 2 + 1]

        def search(i, flags, cost):
            if cost >= best[0]:
                return
            if flags is not None and all(flags):
                best[0] = cost
                return
            for j in range(i, len(keys)):
                if cost + items[keys[j]] >= best[0]:
                    break
                f = keys[j][0] + keys[j][1]
                search(j + 1, f if flags is None else tuple(x or y for x, y in zip(flags, f)), cost + items[keys[j]])
        search(0, None, 0)
        out.append(1 + best[0] if best[0] <= bound ** 2 else None)
    return sorted(out)


def check_theorem_3():
    # SU(2)^k by parity vectors: a spanning set of vectors v with cost 4^|v|
    bad = Bad()
    total = 0
    for k in range(1, 6):
        for A in range(1, 2 ** k):
            a = bin(A).count("1")
            odd = [v for v in range(1, 2 ** k) if bin(v & A).count("1") % 2]
            best = None
            for s in combinations(odd, k):
                basis = []
                for v in s:
                    for b in basis:
                        v = min(v, v ^ b)
                    if not v:
                        break
                    basis.append(v)
                if len(basis) == k:
                    c = sum(4 ** bin(v).count("1") for v in s)
                    best = c if best is None else min(best, c)
            bad.test(best == 4 * a + 16 * (k - a), (k, A))
            total += 1
    check("SU(2)^k, k <= 5, all 57 involutions: least cost of a basis of odd parity vectors is 4a+16(k-a)",
          (bad, total), ([], 57))

    def one(name, comps, bound, want, kernel=()):
        check("complete enumeration of small irreducibles: %s, %s" % (name, "least ranks %s" % want if want
                                                                      else "no central involution"),
              least_ranks(Lie(comps), bound, kernel), want)
    for n in (3, 5, 7):
        one("SU(%d)" % n, [("A", n - 1)], n, [])
    one("SU(2)", [("A", 1)], 4, [5])
    for n in (2, 3, 4):
        one("SU(%d)" % (2 * n), [("A", 2 * n - 1)], 3 * n, [1 + 8 * n * n])
        one("Spin(%d)" % (2 * n + 1), [("B", n)], 2 ** n, [1 + 4 ** n])
        one("Sp(%d)" % n, [("C", n)], 2 * n, [1 + 4 * n * n])
    one("Spin(4)", [("A", 1)] * 2, 5, [9, 21, 21])
    one("Spin(8), three involutions", [("D", 4)], 12, [129] * 3)
    one("Spin(10)", [("D", 5)], 23, [513])
    one("Spin(12), two involutions and the kernel of the covering", [("D", 6)], 46, [1169, 1169, 2049])
    for n, bound in ((4, 9), (5, 11), (6, 13)):
        L = Lie([("D", n)])
        ker = [z for z in L.centre if z != L.zero and z[0] == 0]
        one("SO(%d)" % (2 * n), [("D", n)], bound, [1 + 4 * n * n], ker)
    half = (HALF, HALF)
    one("SO(4)", [("A", 1)] * 2, 5, [17], [half])
    one("SO(6)", [("A", 3)], 7, [37], [(HALF, F(0), HALF)])
    one("SU(2)^3", [("A", 1)] * 3, 7, [13, 25, 25, 25, 37, 37, 37])
    one("SU(2)^3 modulo even sign changes", [("A", 1)] * 3, 9, [65], [half + (F(0),), (F(0),) + half])
    one("E7", [("E", 7)], 56, [3137])
    check("the centres of G2, F4, E6, E8 have orders 1, 1, 3, 1",
          [len(Lie([c]).centre) for c in (("G", 2), ("F", 4), ("E", 6), ("E", 8))], [1, 1, 3, 1])

    # Lemma 2: least dimension in a class of weights modulo roots
    bad = Bad()
    classes = 0
    for t, n in [("A", m) for m in range(1, 8)] + [("B", 2), ("B", 3), ("B", 4), ("C", 3), ("C", 4), ("D", 4),
                                                  ("D", 5), ("D", 6), ("E", 6), ("E", 7)]:
        L = Lie([(t, n)])
        top = max(L.coroots, key=sum)
        mins = {}
        for i in range(n):
            if top[i] == 1:
                w = tuple(int(j == i) for j in range(n))
                mins[tuple(value(z, w) for z in L.centre)] = len(L.orbit(w))
        bad.test(len(mins) == len(L.centre) - 1, (t, n, "one minuscule weight per class"))
        found = {}
        for lam, d in L.small(max(mins.values())).items():
            key = tuple(value(z, lam) for z in L.centre)
            if any(key):
                found[key] = min(found.get(key, d), d)
        bad.test(found == mins, (t, n))
        classes += len(mins)
    check("45 nontrivial classes of weights modulo roots: least dimension = size of the minuscule orbit",
          (bad, classes), ([], 45))
    L = Lie([("E", 7)])
    top = max(L.coroots, key=sum)
    orb = L.orbit((0, 0, 0, 0, 0, 0, 1))
    check("E7: 63 positive coroots, the highest is (2,2,3,4,3,2,1), the orbit of omega_7 has 56 elements "
          "and equals its negative",
          (len(L.coroots), top, len(orb), all(tuple(-x for x in v) in orb for v in orb)),
          (63, (2, 2, 3, 4, 3, 2, 1), 56, True))

    # U(n): highest weight a_1 >= ... >= a_n; the weights of a set generate Z^n iff one of
    # the highest weights is not constant (n >= 2) and the coordinate sums have gcd 1
    bad = Bad()
    for n in range(1, 6):
        items = {}
        for a in product(range(3, -4, -1), repeat=n):
            if any(x < y for x, y in zip(a, a[1:])) or sum(a) % 2 == 0:
                continue
            d = F(1)
            for i in range(n):
                for j in range(i + 1, n):
                    d *= F(a[i] - a[j] + j - i, j - i)
            key = (abs(sum(a)), a[0] != a[-1])
            items[key] = min(items.get(key, 2 * d * d), 2 * d * d)
        best = None
        for k in (1, 2, 3):
            for s in combinations(items, k):
                if math.gcd(*[x[0] for x in s]) == 1 and (n == 1 or any(x[1] for x in s)):
                    c = sum(items[x] for x in s)
                    best = c if best is None else min(best, c)
        bad.test(best == 2 * n * n, (n, best))
    check("U(n), n <= 5, highest weights with entries from -3 to 3: least cost 2n^2", bad, [])


# --------------------------------------------------------------------------
# Theorem 4: zero sets
# --------------------------------------------------------------------------

def cheb(first, deg, x):
    out = [F(1), first * x]
    while len(out) <= deg:
        out.append(2 * x * out[-1] - out[-2])
    return out


def padd(a, b, s=1):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + s * (b[i] if i < len(b) else 0) for i in range(n)]


def pmul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def cheb_poly(deg, line):
    """U_0, ..., U_deg evaluated at the polynomial `line`."""
    out = [[F(1)], [2 * c for c in line]]
    while len(out) <= deg:
        out.append(padd(pmul([2 * c for c in line], out[-1]), out[-2], -1))
    return out


def combination_vanishes(deg, line):
    """Is there a nonzero sum a_ij U_i(x) U_j(line(x)), a_ij >= 0, i + j <= deg, equal to 0?"""
    ux, uy = cheb_poly(deg, [F(0), F(1)]), cheb_poly(deg, line)
    cols = [pmul(ux[i], uy[j]) for i in range(deg + 1) for j in range(deg + 1 - i)]
    a = [[c[k] if k < len(c) else F(0) for c in cols] for k in range(deg + 1)] + [[F(1)] * len(cols)]
    return simplex_max([0] * len(cols), a, [0] * (deg + 1) + [1]) is not None


def check_theorem_4(groups):
    bad = Bad()
    for G in groups:
        cosv = [math.cos(2 * math.pi * j / G.e) for j in range(G.e)]
        for k in range(1, len(G.classes)):
            low = min(sum(m * c for m, c in zip(row[k], cosv)) for row in G.chi)
            bad.test(low < -1e-6, (G.name, k))
    check("every element other than 1 of the %d groups has an irreducible character with negative real part" % len(groups),
          bad, [])
    bad = Bad()
    count = 0
    for G in groups:
        if G.n > 24:
            continue
        dc = sorted({tuple(sorted({k, G.cls[G.inv[G.classes[k][0]]]})) for k in range(1, len(G.classes))})
        if len(dc) > 7:
            continue
        for k in range(len(dc) + 1):
            for s in combinations(dc, k):
                Z = {c for o in s for c in o}
                f = [F(1) if g == 0 else F(0) if G.cls[g] in Z else F(1, G.n) for g in range(G.n)]
                bad.test(G.is_kernel(f)[0] and G.is_class(f), (G.name, s))
                count += 1
    check("order at most 24, at most 7 sets D(g) with g != 1: each of the %d unions of such sets is a zero set" % count,
          (bad, count), ([], 932))

    # products of Re chi - Re chi(g): nonnegative character coefficients and zero on the set
    bad = Bad()
    for G in groups:
        re = G.real_parts()
        if re is None:
            continue
        for k in range(1, len(G.classes)):
            i = min(range(len(G.deg)), key=lambda t: re[t][k])
            h = [x - re[i][k] for x in re[i]]
            bad.test(re[i][k] < 0 and h[k] == 0 and h[0] > 0 and h[G.cls[G.inv[G.classes[k][0]]]] == 0, (G.name, k))
    check("Re chi - Re chi(g) with Re chi(g) < 0 vanishes at g and 1/g, is positive at 1, has coefficients >= 0", bad, [])

    # SU(3)
    def lau(*terms):
        out = {}
        for c, e in terms:
            out[e] = out.get(e, 0) + c
        return out
    u = lau((1, (0, 0)), (1, (1, 0)), (1, (0, -1)))
    ubar = {(-e[0], -e[1]): c for e, c in u.items()}
    prod_ = lau(*[(c * d, (e[0] + f[0], e[1] + f[1])) for e, c in u.items() for f, d in ubar.items()])
    trace = lau((3, (0, 0)), *[(1, e) for e in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1))])
    check("SU(3): 3+2 Re tr = |1+e^(ia)+e^(-ib)|^2 as Laurent polynomials", prod_, trace)
    N = 60
    phi = cyclotomic(N)
    red, cur = [], [1] + [0] * (len(phi) - 2)
    for _ in range(N):
        red.append(cur)
        top = cur[-1]
        cur = [x - top * y for x, y in zip([0] + cur[:-1], phi)]
    zeros = [(i, j) for i in range(N) for j in range(N)
             if not any(x + y + w for x, y, w in zip(red[0], red[i], red[-j % N]))]
    check("SU(3): on the grid of 60th roots of unity it vanishes only at the two central elements of order 3",
          zeros, [(20, 20), (40, 40)])

    # number of zero partners for a connected group with centre of order c and i involutions
    def numbers(c, i):
        return sorted({2 * a + b for a in range((c - 1 - i) // 2 + 1) for b in range(i + 1)} - {0})
    check("possible numbers of zero partners: SU(2) 1; SU(3) 2; SU(4) 1, 2, 3; SU(5) 2, 4; Spin(8) 1, 2, 3",
          [numbers(2, 1), numbers(3, 0), numbers(4, 1), numbers(5, 0), numbers(4, 3)],
          [[1], [2], [1, 2, 3], [2, 4], [1, 2, 3]])

    # {Re q2 = Re q1 + 1/2} in SU(2)^2
    for first, name in ((1, "torus, T_j"), (2, "SU(2), U_j")):
        xs, ys = cheb(first, 40, F(1)), cheb(first, 40, F(3, 2))
        check("%s: all values at 1 and at 3/2 are positive up to degree 40" % name, all(t > 0 for t in xs + ys), True)
    check("Re q2 = Re q1 + 1/2: no nonzero combination with coefficients >= 0 and degree <= 6 vanishes there",
          combination_vanishes(6, [HALF, F(1)]), False)
    check("Re q2 = -Re q1: such a combination exists in degree 1", combination_vanishes(1, [F(0), F(-1)]), True)


def main():
    groups = finite_groups()
    check_theorem_1(groups)
    check_lie_examples()
    check_theorem_2(groups)
    check_theorem_3()
    check_theorem_4(groups)
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
