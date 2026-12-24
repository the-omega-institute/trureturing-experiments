#!/usr/bin/env python3
"""Finite checks for the note self-applied-fixed-points-in-scott-d-infinity.md.

The note studies the solutions of x(x) = x in Scott's inverse-limit model D_infinity.
Its theorems are proved in the note.  This program replays, with exact integer and
rational arithmetic, finite statements on which the proofs rest:

  A. Finite towers D_0, D_1 = [D_0 -> D_0], D_2, ... for finite lattices D_0.
     A finite lattice is continuous, and a map between finite lattices is
     Scott-continuous exactly when it is monotone.  For D_0 = 2 (two elements) the
     levels D_0..D_3 are enumerated (|D_3| = 120549) and the maps D_3 -> D_3 that are
     needed are built as rows.  For the three-element chain the levels D_0..D_2 are
     enumerated.  For B2 (the product of two two-element chains), N5 (the pentagon) and
     M3 (the diamond with three atoms) these are D_0 and D_1.  Checked: the
     embedding-projection identities of Lemma C, that j_n preserves binary meets and
     joins, the inequality that makes the terms of Scott's application increase
     (Lemma E), the points of D_0 as constant maps (Lemma F(4)), the level maps and
     transport identities of Lemma G, and the chains b_n of Lemma H with their
     endpoints, middle point, strict increase, compatibility and level median law.
  B. The dyadic median magma k.l = med(2k - N, l, 2k) on {0, ..., N}, N = 2^n, which is
     the structure A_n of Theorem 3(6) with x_(k/N) written as k, and the copy
     r -> (1+r)/4 of Theorem 2 inside it.
  C. The floor identity that is the level form of the median law in Theorem 3(5).
  D. Binary-expansion and lexicographic steps in the proof of Theorem 4.
  E. Magma facts behind Theorem 5: no magma with 2 or 3 elements has an element that
     acts as K, and the table of the two-element structure {I, u}.
  F. The two examples of Theorem 7: the median model on [0, 1] satisfies the
     conditions (R1)-(R4) with every element a solution, and in the graph model P-omega
     the pointwise criterion of Theorem 1(3) fails.

Nothing about D_infinity itself is computed.  The program uses only the Python standard
library, reads no files, and is deterministic (random samples use fixed seeds).
It prints one line per check and exits with status 1 if a check fails.
"""

import random
import sys
from fractions import Fraction

N_CHECKS = 0
N_FAILS = 0


def check(claim, got, expected):
    global N_CHECKS, N_FAILS
    N_CHECKS += 1
    if got == expected:
        print(f"ok   {claim}")
    else:
        N_FAILS += 1
        print(f"FAIL {claim}: got {got!r}, expected {expected!r}")


# --------------------------------------------------------------------- finite lattices
class Lat:
    """A finite poset on 0..n-1 given by its order relation, with meet and join tables.

    down[a] and up[a] are bitmasks of the elements below and above a.  The common lower
    bounds of a and b form the bitmask down[a] & down[b]; the meet exists exactly when this
    set is down[g] for some g, and then g is the meet.  Joins are dual."""

    def __init__(self, n, le, name):
        self.n, self.name = n, name
        self.le_table = le
        self.down = [sum(1 << b for b in range(n) if le[b][a]) for a in range(n)]
        self.up = [sum(1 << b for b in range(n) if le[a][b]) for a in range(n)]
        dd = {m: a for a, m in enumerate(self.down)}
        du = {m: a for a, m in enumerate(self.up)}
        self.M = [[dd.get(self.down[a] & self.down[b], -1) for b in range(n)] for a in range(n)]
        self.J = [[du.get(self.up[a] & self.up[b], -1) for b in range(n)] for a in range(n)]
        self.is_lattice = len(dd) == n and all(v >= 0 for row in self.M + self.J for v in row)
        full = (1 << n) - 1
        self.bot = [a for a in range(n) if self.up[a] == full][0]
        self.top = [a for a in range(n) if self.down[a] == full][0]
        self.size = n

    def meet(self, a, b):
        return self.M[a][b]

    def join(self, a, b):
        return self.J[a][b]

    def le(self, a, b):
        return self.le_table[a][b]


def chain_lattice(m):
    return Lat(m, [[i <= j for j in range(m)] for i in range(m)], f"{m}-chain")


def lattice_from_covers(n, covers, name):
    le = [[i == j for j in range(n)] for i in range(n)]
    for a, b in covers:
        le[a][b] = True
    for k in range(n):
        for a in range(n):
            for b in range(n):
                le[a][b] = le[a][b] or (le[a][k] and le[k][b])
    return Lat(n, le, name)


def monotone_maps(lat):
    """All monotone maps lat -> lat, as tuples (value at 0, value at 1, ...)."""
    n = lat.n
    order = sorted(range(n), key=lambda a: bin(lat.down[a]).count("1"))
    below = {a: [b for b in range(n) if b != a and lat.le(b, a)] for a in range(n)}
    full = (1 << n) - 1
    f = [0] * n
    out = []

    def rec(t):
        if t == n:
            out.append(tuple(f))
            return
        a = order[t]
        allowed = full
        for b in below[a]:
            allowed &= lat.up[f[b]]
        while allowed:
            low = allowed & -allowed
            f[a] = low.bit_length() - 1
            rec(t + 1)
            allowed ^= low

    rec(0)
    return out


class FunLevel:
    """D_{n+1}: the monotone self-maps of the finite lattice `base`, ordered pointwise.

    A map f is packed into the integer encD(f) whose x-th block of base.n bits is
    down[f(x)].  Since down[a & b] = down[a] & down[b] in a lattice, encD turns the
    pointwise order into inclusion of bit sets and pointwise meets into bitwise AND.
    encU does the same with up-sets for joins."""

    def __init__(self, base):
        self.base = base
        self.elems = monotone_maps(base)
        self.size = len(self.elems)
        self.index = {f: i for i, f in enumerate(self.elems)}
        w = base.n
        dn, up = base.down, base.up
        self.encD = [sum(dn[v] << (w * x) for x, v in enumerate(f)) for f in self.elems]
        self.encU = [sum(up[v] << (w * x) for x, v in enumerate(f)) for f in self.elems]
        self.decD = {e: i for i, e in enumerate(self.encD)}
        self.decU = {e: i for i, e in enumerate(self.encU)}
        self.bot = self.index[(base.bot,) * w]
        self.top = self.index[(base.top,) * w]
        self.lat = None

    def meet(self, a, b):
        return self.decD[self.encD[a] & self.encD[b]]

    def join(self, a, b):
        return self.decU[self.encU[a] & self.encU[b]]

    def le(self, a, b):
        return self.encD[a] & ~self.encD[b] == 0

    def make_lattice(self):
        """Full tables, for small levels; returns the meet/join agreement with pointwise."""
        m = self.size
        le = [[self.le(a, b) for b in range(m)] for a in range(m)]
        self.lat = Lat(m, le, "")
        same = all(self.lat.M[a][b] == self.meet(a, b) and self.lat.J[a][b] == self.join(a, b)
                   for a in range(m) for b in range(m))
        return self.lat.is_lattice and same


def run_tower(D0, depth, label, expected_sizes):
    """Enumerate D_0..D_depth and build the chain b_n up to b_{depth+1} (rows over D_depth)."""
    L = [D0]
    for n in range(depth):
        base = L[-1] if n == 0 else L[-1].lat
        lv = FunLevel(base)
        L.append(lv)
        if n + 1 < depth:
            check(f"{label}: D_{n + 1} is a lattice whose meets and joins are pointwise",
                  lv.make_lattice(), True)
    sizes = [lv.size for lv in L]
    check(f"{label}: sizes of D_0..D_{depth}", sizes, expected_sizes)

    def ops(n):
        return L[n] if n == 0 else (L[n].lat or L[n])

    # embeddings i_n : D_n -> D_{n+1} and projections j_n : D_{n+1} -> D_n
    i_map, j_map = [], []
    b0 = D0.bot
    i_map.append([L[1].index[(d,) * D0.n] for d in range(D0.n)])
    j_map.append([f[b0] for f in L[1].elems])
    for n in range(1, depth):
        ip, jp = i_map[n - 1], j_map[n - 1]
        size_n = L[n].size
        i_map.append([L[n + 1].index[tuple(ip[fe[jp[x]]] for x in range(size_n))]
                      for fe in L[n].elems])
        size_m = L[n - 1].size
        j_map.append([L[n].index[tuple(jp[ge[ip[y]]] for y in range(size_m))]
                      for ge in L[n + 1].elems])

    for n in range(depth):
        lo, hi = ops(n), ops(n + 1)
        check(f"{label}: j_{n} i_{n} = id on D_{n}",
              all(j_map[n][i_map[n][d]] == d for d in range(lo.size)), True)
        check(f"{label}: i_{n} j_{n} <= id on D_{n + 1}",
              all(hi.le(i_map[n][j_map[n][g]], g) for g in range(hi.size)), True)
        m = hi.size
        if m * m <= 2_000_000:
            pairs = [(a, b) for a in range(m) for b in range(m)]
            how = f"all {m * m} pairs"
        else:
            rng = random.Random(20261224 + n)
            pairs = [(rng.randrange(m), rng.randrange(m)) for _ in range(20000)]
            how = "20000 seeded random pairs"
        jn = j_map[n]
        check(f"{label}: j_{n} preserves binary meets ({how})",
              all(jn[hi.meet(a, b)] == lo.meet(jn[a], jn[b]) for a, b in pairs), True)
        check(f"{label}: j_{n} preserves binary joins ({how})",
              all(jn[hi.join(a, b)] == lo.join(jn[a], jn[b]) for a, b in pairs), True)

    # Lemma G(3): j_{n+1}(u -> u ^ c) = (v -> v ^ j_n c) and the join dual, all c in D_{n+1}
    check(f"{label}: j_0(u -> u ^ c) = bot_0 and j_0(u -> u v c) = c for all c in D_0",
          all(D0.meet(D0.bot, c) == D0.bot and D0.join(D0.bot, c) == c for c in range(D0.n)), True)
    for n in range(depth):
        lo, hi = ops(n), ops(n + 1)
        im, jn = i_map[n], j_map[n]
        bad_m = bad_j = 0
        for c in range(hi.size):
            jc = jn[c]
            for v in range(lo.size):
                if jn[hi.meet(im[v], c)] != lo.meet(v, jc):
                    bad_m += 1
                if jn[hi.join(im[v], c)] != lo.join(v, jc):
                    bad_j += 1
        check(f"{label}: j_{n + 1}(u -> u ^ c) = (v -> v ^ j_{n} c) for all {hi.size} c in D_{n + 1}",
              bad_m, 0)
        check(f"{label}: j_{n + 1}(u -> u v c) = (v -> v v j_{n} c) for all {hi.size} c in D_{n + 1}",
              bad_j, 0)

    # Lemma G(1): c -> (u -> u ^ c) and c -> (u -> u v c) are order embeddings D_n -> D_{n+1}
    for n in range(depth):
        lo, hi = ops(n), ops(n + 1)
        if lo.size > 200:
            continue
        mrow = [L[n + 1].index[tuple(lo.meet(u, c) for u in range(lo.size))] for c in range(lo.size)]
        jrow = [L[n + 1].index[tuple(lo.join(u, c) for u in range(lo.size))] for c in range(lo.size)]
        check(f"{label}: c -> (u -> u ^ c) and c -> (u -> u v c) are order embeddings D_{n} -> D_{n + 1}",
              all(lo.le(c, d) == hi.le(mrow[c], mrow[d]) == hi.le(jrow[c], jrow[d])
                  for c in range(lo.size) for d in range(lo.size)), True)

    # Lemma E: i_n(x_{n+1}(y_n)) <= x_{n+2}(y_{n+1}), where x_{n+1} = j_{n+1}(x_{n+2}), y_n = j_n(y_{n+1})
    for n in range(depth - 1):
        im, jn, jx = i_map[n], j_map[n], j_map[n + 1]
        le_table = L[n + 1].lat.le_table
        lower, upper = L[n + 1].elems, L[n + 2].elems
        size_y = L[n + 1].size
        bad = sum(1 for x in range(L[n + 2].size) for y in range(size_y)
                  if not le_table[im[lower[jx[x]][jn[y]]]][upper[x][y]])
        check(f"{label}: i_{n}(j_{n + 1}(x)(j_{n}(y))) <= x(y) for all x in D_{n + 2}, y in D_{n + 1} "
              f"({L[n + 2].size * size_y} pairs)", bad, 0)

    # points of D_0: i_{0,n+1}(d) is the constant map with value i_{0,n}(d)
    ok = True
    for d in range(D0.n):
        e = d
        for n in range(depth):
            e_next = i_map[n][e]
            ok &= L[n + 1].elems[e_next] == (e,) * L[n].size
            e = e_next
    check(f"{label}: i_(0,n+1)(d) = const(i_(0,n)(d)) for n < {depth}, all d in D_0", ok, True)

    # the chain b_n
    b = [[D0.bot, D0.top]]
    top_rows = None
    for n in range(depth + 1):
        lo = ops(n)
        half = 2 ** n
        rows = []
        mid_ok = True
        for k in range(2 * half + 1):
            if k <= half:
                c = b[n][k]
                rows.append(tuple(lo.meet(u, c) for u in range(lo.size)))
            if k >= half:
                c = b[n][k - half]
                rj = tuple(lo.join(u, c) for u in range(lo.size))
                if k == half:
                    mid_ok &= rows[-1] == rj == tuple(range(lo.size))
                else:
                    rows.append(rj)
        check(f"{label}: (u -> u ^ top) = (u -> u v bot) = id on D_{n}, so b_{n + 1}(2^{n}) = id",
              mid_ok, True)
        if n + 1 <= depth:
            idx = [L[n + 1].index.get(r) for r in rows]
            check(f"{label}: the {2 * half + 1} maps b_{n + 1}(k) are monotone, i.e. lie in D_{n + 1}",
                  None in idx, False)
            b.append(idx)
        else:
            top_rows = rows

    for n in range(depth + 1):
        lv = ops(n)
        ch = b[n]
        check(f"{label}: b_{n}(0) = bot and b_{n}(2^{n}) = top in D_{n}",
              (ch[0], ch[-1]), (lv.bot, lv.top))
        check(f"{label}: b_{n}(k) is strictly increasing in k = 0..{2 ** n} in D_{n}",
              all(lv.le(ch[k], ch[k + 1]) and ch[k] != ch[k + 1] for k in range(2 ** n)), True)
    for n in range(depth):
        check(f"{label}: j_{n}(b_{n + 1}(k)) = b_{n}(floor(k/2)) for k = 0..{2 ** (n + 1)}",
              [j_map[n][x] for x in b[n + 1]], [b[n][k // 2] for k in range(2 ** (n + 1) + 1)])
    wrong_j0 = [L[1].elems[x][D0.top] for x in b[1]]
    check(f"{label}: negative control, with f(top) in place of j_0(f) = f(bot) the compatibility "
          f"j_0(b_1(k)) = b_0(floor(k/2)) fails", wrong_j0 != [b[0][k // 2] for k in range(3)], True)

    # level depth+1, built as rows over D_depth
    n = depth
    lv = ops(n)
    R = top_rows
    check(f"{label}: b_{n + 1}(0) and b_{n + 1}(2^{n + 1}) are the constant maps bot and top on D_{n}",
          (R[0] == (lv.bot,) * lv.size, R[-1] == (lv.top,) * lv.size), (True, True))
    strict = all(all(lv.le(x, y) for x, y in zip(R[k], R[k + 1])) and R[k] != R[k + 1]
                 for k in range(2 ** (n + 1)))
    check(f"{label}: b_{n + 1}(0) < ... < b_{n + 1}({2 ** (n + 1)}) pointwise on D_{n}", strict, True)
    ip, jp = i_map[n - 1], j_map[n - 1]
    size_m = L[n - 1].size
    proj = [L[n].index[tuple(jp[r[ip[y]]] for y in range(size_m))] for r in R]
    check(f"{label}: j_{n}(b_{n + 1}(k)) = b_{n}(floor(k/2)) for k = 0..{2 ** (n + 1)}",
          proj, [b[n][k // 2] for k in range(2 ** (n + 1) + 1)])

    # Lemma H(4): the level median law b_{n+1}(k)(b_n(l))
    total_cases = 0
    for n in range(depth + 1):
        half = 2 ** n
        bad = 0
        wrong_branch = 0
        for k in range(2 * half + 1):
            row = R[k] if n == depth else L[n + 1].elems[b[n + 1][k]]
            for l in range(half + 1):
                want = min(l, k) if k <= half else max(l, k - half)
                bad += row[b[n][l]] != b[n][want]
                total_cases += 1
                if k > half:
                    wrong_branch += row[b[n][l]] != b[n][min(l, k - half)]
        check(f"{label}: b_{n + 1}(k)(b_{n}(l)) = b_{n}(min(l,k)) for k <= {half}, "
              f"b_{n}(max(l,k-{half})) for k >= {half}; {(2 * half + 1) * (half + 1)} cases", bad, 0)
        if n >= 1:
            check(f"{label}: negative control, the meet formula b_{n}(min(l,k-{half})) fails on the "
                  f"join branch at level {n}", wrong_branch > 0, True)
    return total_cases


def tower_checks():
    total = run_tower(chain_lattice(2), 3, "D_0 = 2", [2, 3, 10, 120549])
    check("D_0 = 2: number of level median-law cases at levels 0..3", total, 219)
    run_tower(chain_lattice(3), 2, "D_0 = 3-chain", [3, 10, 120549])
    b2 = lattice_from_covers(4, [(0, 1), (0, 2), (1, 3), (2, 3)], "B2")
    n5 = lattice_from_covers(5, [(0, 1), (1, 2), (2, 4), (0, 3), (3, 4)], "N5")
    m3 = lattice_from_covers(5, [(0, 1), (0, 2), (0, 3), (1, 4), (2, 4), (3, 4)], "M3")
    for lat, size in [(b2, 36), (n5, 136), (m3, 178)]:
        check(f"D_0 = {lat.name} is a lattice", lat.is_lattice, True)
        run_tower(lat, 1, f"D_0 = {lat.name}", [lat.n, size])
    check("N5 is not distributive (so the towers include non-distributive D_0)",
          n5.meet(3, n5.join(1, 2)) == n5.join(n5.meet(3, 1), n5.meet(3, 2)) and
          n5.join(1, n5.meet(3, 2)) == n5.meet(n5.join(1, 3), n5.join(1, 2)), False)


# ------------------------------------------------------------- B. dyadic median magma
def med(a, b, c):
    return max(min(a, b), min(max(a, b), c))


def dyadic_checks():
    for n in range(13):
        N = 2 ** n

        def op(k, l):
            return med(2 * k - N, l, 2 * k)

        check(f"dyadic n={n}: k.k = k for all k in 0..{N}", all(op(k, k) == k for k in range(N + 1)), True)
        sig = {(op(k, 0), op(k, N)): k for k in range(N + 1)}
        check(f"dyadic n={n}: k is determined by (k.0, k.{N})", len(sig), N + 1)
        rec = all(((b // 2) if b < N else (a + N) // 2) == k for (a, b), k in sig.items())
        check(f"dyadic n={n}: k = b/2 if b < {N}, else (a+{N})/2, where (a, b) = (k.0, k.{N})", rec, True)
        if n >= 1:
            check(f"dyadic n={n}: neither the action on 0 nor the action on {N} alone separates "
                  f"(negative control)",
                  (len({op(k, 0) for k in range(N + 1)}) < N + 1, len({op(k, N) for k in range(N + 1)}) < N + 1),
                  (True, True))
        if n <= 10:
            clamp = all(op(k, l) == (min(l, 2 * k) if 2 * k <= N else max(l, 2 * k - N))
                        for k in range(N + 1) for l in range(N + 1))
            check(f"dyadic n={n}: k.l = min(l,2k) if 2k <= {N}, else max(l,2k-{N}), in 0..{N} "
                  f"(all {(N + 1) ** 2} pairs)", clamp and all(0 <= op(k, l) <= N for k in range(N + 1)
                                                               for l in range(N + 1)), True)
        if 2 <= n <= 8:
            # psi_(x_r) = x_((1+r)/4): the point r = 4k/N corresponds to N/4 + k
            q = N // 4
            check(f"dyadic n={n}: with p(r) = (1+r)/4: p(r).p(s) = p(s) and (p(r).1).0 = r "
                  f"for r, s in multiples of 4/{N}",
                  all(op(q + k, q + l) == q + l for k in range(q + 1) for l in range(q + 1))
                  and all(op(op(q + k, N), 0) == 4 * k for k in range(q + 1)), True)
        if n <= 8:
            rows = {tuple(op(k, l) for l in range(N + 1)) for k in range(N + 1)}
            check(f"dyadic n={n}: distinct k act differently (all rows distinct)", len(rows), N + 1)
    # the two examples at the end of Section 4 (n = 3, N = 8): not commutative, not associative
    N = 8

    def op8(k, l):
        return med(2 * k - N, l, 2 * k)

    check("dyadic n=3: 0.8 = 0 and 8.0 = 8, so the magma is not commutative", (op8(0, 8), op8(8, 0)), (0, 8))
    check("dyadic n=3: (2.8).0 = 0 and 2.(8.0) = 4, so the magma is not associative",
          (op8(op8(2, 8), 0), op8(2, op8(8, 0))), (0, 4))


# ------------------------------------------------------------- C. floor identity
def floor_checks():
    pts = sorted({Fraction(p, q) for q in range(1, 41) for p in range(q + 1)}
                 | {Fraction(k, 2 ** 7) for k in range(2 ** 7 + 1)})
    half = Fraction(1, 2)
    cnt = bad = bad_fix = 0
    for r in pts[::3]:
        for s in pts[::5]:
            m = med(2 * r - 1, s, 2 * r)
            bad_fix += med(2 * m - 1, m, 2 * m) != m
            mn, md = m.numerator, m.denominator
            sn, sd = s.numerator, s.denominator
            rn, rd = r.numerator, r.denominator
            for n in range(9):
                fm = (mn << n) // md
                fs = (sn << n) // sd
                k = (rn << (n + 1)) // rd
                want = min(fs, k) if r <= half else max(fs, k - 2 ** n)
                bad += fm != want
                cnt += 1
    check("med(2m-1, m, 2m) = m for every median value m on the rational grid", bad_fix, 0)
    check(f"floor(2^n med(2r-1,s,2r)) = min(floor(2^n s), floor(2^(n+1) r)) for r <= 1/2 and "
          f"max(floor(2^n s), floor(2^(n+1) r) - 2^n) for r >= 1/2; {cnt} cases", bad, 0)
    check("number of floor-identity cases", cnt, 208152)


# ------------------------------------------------------------- D. Cantor completion steps
def N_of(digits, n):
    v = 0
    for i in range(n):
        v = 2 * v + digits[i]
    return v


def cantor_checks():
    # omega^-(r) for dyadic r = k/2^m, k odd: digits of (k-1)/2^m, then 1 forever
    bad = cases = 0
    for m in range(0, 9):
        for k in range(1, 2 ** m + 1, 2):
            L = 16
            head = [((k - 1) >> (m - 1 - i)) & 1 for i in range(m)]
            digits = head + [1] * (L - m)
            for n in range(L + 1):
                ceil = -((-(k << n)) >> m) if n < m else (k << n) >> m
                cases += 1
                bad += N_of(digits, n) != ceil - 1
                if n < m:
                    bad += N_of(digits, n) != (k << n) >> m
    check(f"N_n(omega^-(r)) = ceil(2^n r) - 1, and = floor(2^n r) for n below the level of r, "
          f"for dyadic r in (0,1] of level <= 8, n <= 16 ({cases} cases)", bad, 0)
    # 0w <= w <= 1w lexicographically (finite words of length 12, compared on 12 digits)
    ok = True
    for w in range(2 ** 12):
        d = [(w >> (11 - i)) & 1 for i in range(12)]
        ok &= [0] + d[:11] <= d <= [1] + d[:11]
    check("0w <=lex w <=lex 1w for all 4096 binary words of length 12 (compared on 12 digits)", ok, True)
    # levelwise maxima (minima) of N_n are the prefixes of the lexicographic maximum (minimum)
    rng = random.Random(38)
    ok = True
    for _ in range(2000):
        size = rng.randrange(1, 9)
        A = [[rng.randrange(2) for _ in range(12)] for _ in range(size)]
        hi, lo = max(A), min(A)
        for n in range(13):
            ok &= max(N_of(a, n) for a in A) == N_of(hi, n)
            ok &= min(N_of(a, n) for a in A) == N_of(lo, n)
            if n < 12:
                ok &= max(N_of(a, n + 1) for a in A) // 2 == max(N_of(a, n) for a in A)
    check("for 2000 seeded random finite sets of 12-digit words, max_A N_n and min_A N_n are N_n "
          "of the lexicographic max and min, and floor(max N_(n+1) / 2) = max N_n", ok, True)


# ------------------------------------------------------------- E. magma facts
def magma_checks():
    for s in (1, 2, 3):
        count_k = 0
        tables = 0
        for code in range(s ** (s * s)):
            t = [[0] * s for _ in range(s)]
            c = code
            for a in range(s):
                for b in range(s):
                    t[a][b] = c % s
                    c //= s
            tables += 1
            for k in range(s):
                if all(t[t[k][a]][b] == a for a in range(s) for b in range(s)):
                    count_k += 1
        want = 1 if s == 1 else 0
        check(f"magmas on {s} element{'s' if s > 1 else ''} ({tables} tables): number of pairs "
              f"(table, k) with k.a.b = a for all a, b",
              count_k, want)
    # the structure {I, u} with I.y = y and u.y = I (Theorem 5(4)); I = 0, u = 1
    t = [[0, 1], [0, 0]]
    acts_as_k = [k for k in range(2) if all(t[t[k][a]][b] == a for a in range(2) for b in range(2))]
    check("{I, u} with I.y = y, u.y = I: table II=I, Iu=u, uI=I, uu=I is closed, u.u != u, "
          "and no element acts as K", (t[1][1] != 1, acts_as_k), (True, []))


# ------------------------------------------------------------- F. counterexamples
def median_model_checks():
    def app(x, y):
        return med(2 * x - 1, y, 2 * x)

    grid = sorted({Fraction(k, 64) for k in range(65)} | {Fraction(k, 7) for k in range(8)}
                  | {Fraction(k, 10) for k in range(11)})
    M = lambda c: c / 2
    J = lambda c: (1 + c) / 2
    I = Fraction(1, 2)
    bot, top = Fraction(0), Fraction(1)
    mono = all(app(x, y) <= app(x2, y) and app(y, x) <= app(y, x2)
               for x in grid for x2 in grid if x <= x2 for y in grid)
    check(f"[0,1] median model (R2): x.y monotone in x and in y on a grid of {len(grid)} rationals", mono, True)
    check("[0,1] median model (R2): 0.y = 0 and 1.y = 1 on the grid",
          all(app(bot, y) == bot and app(top, y) == top for y in grid), True)
    check("[0,1] median model (R3): (c/2).y = min(y,c), ((1+c)/2).y = max(y,c), (1/2).y = y, "
          "c/2 <= 1/2 <= (1+c)/2",
          all(app(M(c), y) == min(y, c) and app(J(c), y) == max(y, c) and app(I, y) == y
              and M(c) <= I <= J(c) for c in grid for y in grid), True)
    check("[0,1] median model (R4): M(0) = 0, J(1) = 1, M(1) = 1/2 = J(0)",
          (M(bot), J(top), M(top), J(bot)), (bot, top, I, I))
    check("[0,1] median model: x.x = x for every grid point, so S is the whole lattice",
          all(app(x, x) == x for x in grid), True)
    check("[0,1] median model: S is closed under max, min and application on the grid",
          all(app(max(x, y), max(x, y)) == max(x, y) and app(min(x, y), min(x, y)) == min(x, y)
              and app(app(x, y), app(x, y)) == app(x, y) for x in grid for y in grid), True)


def pomega_checks():
    def e(n):
        return {i for i in range(n.bit_length()) if n >> i & 1}

    def pair(n, m):
        return (n + m) * (n + m + 1) // 2 + m

    def unpair(z):
        w = 0
        while (w + 1) * (w + 2) // 2 <= z:
            w += 1
        m = z - w * (w + 1) // 2
        return w - m, m

    check("Cantor pairing: <n,m> = (n+m)(n+m+1)/2 + m inverts unpair on 0..5049, and the pairs "
          "with n+m < 100 fill 0..5049",
          (all(pair(*unpair(z)) == z for z in range(5050)),
           sorted(pair(n, t - n) for t in range(100) for n in range(t + 1)) == list(range(5050))),
          (True, True))

    def in_c(z):  # c = { <n,m> : e_n = {m} }
        n, m = unpair(z)
        return e(n) == {m}

    B = 6
    ok = True
    for mask in range(2 ** B):
        y = e(mask)
        cy = {m for m in range(B) if any(in_c(pair(n, m)) and e(n) <= y for n in range(2 ** B))}
        ok &= cy == y
    check("P-omega: c.y = y for every subset y of {0,...,5}, where c = {<n,m> : e_n = {m}}", ok, True)
    w = pair(3, 1)
    in_Mc = (1 in e(3)) and in_c(1)  # <n,m> in M(c) iff m in e_n and m in c
    check("P-omega: <3,1> = 11 lies in M(c) = graph(y -> y cap c) and not in c, so M(c) is not <= c",
          (w, in_c(1), e(3), in_Mc, in_c(w)), (11, True, {0, 1}, True, False))
    check("P-omega: 11 is not in M(c).M(c), since <n,11> in M(c) would need 11 in c",
          in_c(11), False)


def main():
    tower_checks()
    dyadic_checks()
    floor_checks()
    cantor_checks()
    magma_checks()
    median_model_checks()
    pomega_checks()
    print(f"{N_CHECKS} checks, {N_FAILS} failures")
    sys.exit(1 if N_FAILS else 0)


if __name__ == "__main__":
    main()
