#!/usr/bin/env python3
"""Exact finite checks for the note ladders-of-idempotent-channels.md.

A ladder is a chain of unital trace-preserving idempotent channels on the d x d
matrices from the identity to the totally depolarising channel, each step losing
some of the range.  Ladders are the chains of unital *-subalgebras from M_d to the
scalars.  Each line names the statement of the note it tests:

  Lemma 1    the channel E_A of every algebra type for d <= 4, in random position
  Thm 1      longest chain between two algebras, chains through a third one, parity
  Thm 2      the potential p and the steps that lower it by 1
  Thm 3      the frame of a longest ladder
  Thm 4      words, complete pinchings, commutants
  Thm 5      lengths of unrefinable ladders and addition chains
  Prop 6     numbers of longest ladders and of their unitary classes
  Section 1  the chain of the book for d = 8 and the example for d = 4

A type is a sorted tuple of blocks (a, b), standing for the direct sum of the
algebras M_a (x) I_b.  Matrices have entries in Q(i) and are exact.  Random samples
use a fixed seed.

Standard library only, no input files.  Exit status 1 if any check fails.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial, gcd, lcm
import random
import sys

CHECKS = FAILS = 0


def check(claim, got, expected=True):
    global CHECKS, FAILS
    CHECKS += 1
    if got == expected:
        print(f"ok   {claim}")
    else:
        FAILS += 1
        print(f"FAIL {claim}: got {got}, expected {expected}")
    sys.stdout.flush()


# ------------------------------------------------------------- types and inclusions

@lru_cache(None)
def types(d):
    """All multisets of blocks (a, b) with sum a*b = d."""
    pairs = [(a, b) for a in range(1, d + 1) for b in range(1, d // a + 1)]
    out = []

    def rec(rem, start, cur):
        if rem == 0:
            out.append(tuple(cur))
        for k in range(start, len(pairs)):
            a, b = pairs[k]
            if a * b <= rem:
                rec(rem - a * b, k, cur + [(a, b)])

    rec(d, 0, [])
    return out


def potential(T):
    return sum(a - b for a, b in T)


def liouville(T):
    return sum(a * a for a, b in T)


def choi_rank(T):
    return sum(b * b for a, b in T)


def solutions(target, coeffs):
    """All tuples x >= 0 with sum x_j coeffs_j = target."""
    if not coeffs:
        return [()] if target == 0 else []
    return [(x,) + rest for x in range(target // coeffs[0] + 1)
            for rest in solutions(target - x * coeffs[0], coeffs[1:])]


def inclusions(A, B):
    """All inclusion matrices L with a_i = sum_j L_ij c_j and n_j = sum_i L_ij b_i for A = (a_i, b_i), B = (c_j, n_j)."""
    c, m = [x[0] for x in B], [x[1] for x in B]
    rows = [solutions(a, c) for a, _ in A]
    found = []

    def rec(i, acc, cur):
        if i == len(A):
            if acc == m:
                found.append(tuple(cur))
            return
        for r in rows[i]:
            new = [x + y * A[i][1] for x, y in zip(acc, r)]
            if all(x <= y for x, y in zip(new, m)):
                rec(i + 1, new, cur + [r])

    rec(0, [0] * len(B), [])
    return found


def row_sums(L):
    return list(map(sum, L))


def col_sums(L):
    return list(map(sum, zip(*L)))


def e_of(L):
    """The length e = 2|L| - (number of rows) - (number of columns) of Theorem 1."""
    return 2 * sum(map(sum, L)) - len(L) - len(L[0])


def matmul(X, Y):
    cols = list(zip(*Y))
    return tuple(tuple(sum(a * b for a, b in zip(r, c)) for c in cols) for r in X)


def replace(T, old, new):
    L = list(T)
    for x in old:
        L.remove(x)
    return tuple(sorted(L + new))


@lru_cache(None)
def splits(T, simple=False):
    return frozenset(replace(T, [(a, b)], [(x, b), (a - x, b)]) for a, b in set(T)
                     if b == 1 or not simple for x in range(1, a // 2 + 1))


@lru_cache(None)
def merges(T, simple=False):
    return frozenset(replace(T, [X, Y], [(X[0], X[1] + Y[1])]) for X, Y in combinations(T, 2)
                     if X[0] == Y[0] and (X[0] == 1 or not simple))


def top(d):
    return ((d, 1),)


def bottom(d):
    return ((1, d),)


# ------------------------------------------------- exact matrices over Q(i), Lemma 1

class Mat:
    """Matrix (re + i im)/den with integer lists re, im; den > 0 and lowest terms."""

    def __init__(self, re, im, den=1):
        g = den
        for M in (re, im):
            for r in M:
                g = gcd(g, *r)
        if g > 1:
            re, im, den = [[x // g for x in r] for r in re], [[x // g for x in r] for r in im], den // g
        self.re, self.im, self.den = re, im, den

    def __eq__(self, o):
        return self.den == o.den and self.re == o.re and self.im == o.im

    def __mul__(self, o):
        cr, ci = list(zip(*o.re)), list(zip(*o.im))
        re, im = [], []
        for r, i in zip(self.re, self.im):
            re.append([sum(map(int.__mul__, r, x)) - sum(map(int.__mul__, i, y)) for x, y in zip(cr, ci)])
            im.append([sum(map(int.__mul__, r, y)) + sum(map(int.__mul__, i, x)) for x, y in zip(cr, ci)])
        return Mat(re, im, self.den * o.den)

    def lin(self, x, o, y):
        """x*self + y*o for rational numbers x, y."""
        x, y = Fraction(x) / self.den, Fraction(y) / o.den
        n = x.denominator * y.denominator
        p, q = int(x * n), int(y * n)
        return Mat(*[[[p * u + q * v for u, v in zip(r, s)] for r, s in zip(X, Y)]
                     for X, Y in ((self.re, o.re), (self.im, o.im))], n)

    def __sub__(self, o):
        return self.lin(1, o, -1)

    def star(self):
        return Mat([list(c) for c in zip(*self.re)], [[-x for x in c] for c in zip(*self.im)], self.den)

    def trace(self):
        return (Fraction(sum(r[k] for k, r in enumerate(self.re)), self.den),
                Fraction(sum(r[k] for k, r in enumerate(self.im)), self.den))

    def zero(self):
        return not any(map(any, self.re + self.im))

    def cols(self, js):
        return Mat([[r[j] for j in js] for r in self.re], [[r[j] for j in js] for r in self.im], self.den)

    def beside(self, o):
        """The matrix (self | o)."""
        return Mat(*[[[x * o.den for x in r] + [x * self.den for x in s] for r, s in zip(X, Y)]
                     for X, Y in ((self.re, o.re), (self.im, o.im))], self.den * o.den)


def unit(d, positions):
    """The 0-1 matrix with ones at the given positions."""
    return Mat([[int((i, j) in positions) for j in range(d)] for i in range(d)], [[0] * d for _ in range(d)])


@lru_cache(None)
def ident(n):
    return unit(n, {(i, i) for i in range(n)})


RNG = random.Random(38362)


def random_unitary(n):
    """Product of two reflections I - 2vv*/(v*v) with Gaussian integer v and a diagonal of powers of i."""
    U = ident(n)
    for _ in range(2):
        while True:
            x, y = ([RNG.randint(-2, 2) for _ in range(n)] for _ in range(2))
            norm = sum(t * t for t in x + y)
            if norm:
                break
        v = Mat([[t] for t in x], [[t] for t in y])
        U = U * ident(n).lin(1, v * v.star(), Fraction(-2, norm))
    ph = [RNG.choice([(1, 0), (0, 1), (-1, 0), (0, -1)]) for _ in range(n)]
    return U * Mat(*[[[ph[i][c] * (i == j) for j in range(n)] for i in range(n)] for c in (0, 1)])


def vec_columns(Fs):
    """The matrix whose columns are the row-major vectors of the matrices Fs."""
    den = lcm(*(F.den for F in Fs))
    parts = [[[x * (den // F.den) for r in M for x in r] for F, M in zip(Fs, Ms)]
             for Ms in ([F.re for F in Fs], [F.im for F in Fs])]
    return Mat(*[[list(r) for r in zip(*c)] for c in parts], den)


def projection_onto(Fs):
    """Orthogonal projection onto the span of pairwise orthogonal matrices, as a d^2 x d^2 matrix."""
    V = vec_columns(Fs)
    norms = [(F.star() * F).trace()[0] for F in Fs]
    n = lcm(*(x.numerator for x in norms))
    w = [int(n / x) for x in norms]
    return Mat(*[[[x * y for x, y in zip(r, w)] for r in M] for M in (V.re, V.im)], V.den * n) * V.star()


def kraus_map(Ks, weights):
    """Matrix of X -> sum_k w_k K X K* in row-major vectors."""
    total = None
    for K, w in zip(Ks, weights):
        re = [[x * y + u * v for x, u in zip(r, i) for y, v in zip(s, j)]
              for r, i in zip(K.re, K.im) for s, j in zip(K.re, K.im)]
        im = [[u * y - x * v for x, u in zip(r, i) for y, v in zip(s, j)]
              for r, i in zip(K.re, K.im) for s, j in zip(K.re, K.im)]
        M = Mat(re, im, K.den ** 2)
        total = M.lin(w, M, 0) if total is None else total.lin(1, M, w)
    return total


def choi(E, d):
    """sum_ij e_ij (x) E(e_ij) from the matrix of E."""
    def move(M):
        return [[M[k * d + l][i * d + j] for j in range(d) for l in range(d)] for i in range(d) for k in range(d)]
    return Mat(move(E.re), move(E.im), E.den)


def lemma1():
    bad, bad_choi, count = [], [], 0
    for d in range(1, 5):
        for T in types(d):
            count += 1
            u = random_unitary(d)
            alg, com, weights, off = [], [], [], 0
            for a, b in T:
                pos = [[off + i * b + s for s in range(b)] for i in range(a)]
                alg += [unit(d, [(pos[i][s], pos[j][s]) for s in range(b)]) for i in range(a) for j in range(a)]
                com += [unit(d, [(pos[i][s], pos[i][t]) for i in range(a)]) for s in range(b) for t in range(b)]
                weights += [Fraction(1, b)] * (b * b)
                off += a * b
            alg, com = [u * F * u.star() for F in alg], [u * F * u.star() for F in com]
            E = projection_onto(alg)
            one = vec_columns([ident(d)])
            J = choi(E, d)
            ratios = sorted({Fraction(a, b) for a, b in T})
            poly, power, moments = J, ident(d * d), True
            for r in ratios:
                poly = poly * J.lin(1, ident(d * d), -r)
            for k in range(1, len(ratios) + 1):
                power = power * J
                moments &= power.trace() == (sum(b * b * Fraction(a, b) ** k for a, b in T), 0)
            good = (kraus_map(com, weights) == E      # completely positive, formula (1)
                    and E * E == E and E.star() == E
                    and E * one == one and one.star() * E == one.star()     # unital, trace preserving
                    and E.trace() == (liouville(T), 0)
                    and all((X * Y - Y * X).zero() for X in alg for Y in com))
            if not good:
                bad.append(T)
            if not (J.star() == J and poly.zero() and moments):
                bad_choi.append(T)
    check("Lemma 1: for all 20 types with d <= 4, in random position, the projection onto A equals the Kraus form (1), "
          "is unital, trace preserving and idempotent, and has rank sum a_i^2", (count, bad), (20, []))
    check("Lemma 1(c): in the same 20 cases the Choi matrix has the eigenvalues a_i/b_i with multiplicity b_i^2 "
          "and otherwise 0, so its rank is sum b_i^2", bad_choi, [])


lemma1()


# ------------------------------------------------- Theorem 1 on all coordinate algebras

def canonical(cols):
    """The table of a block up to permutations of its rows and of its columns."""
    x = min(min(c) for c in cols)
    lead = next(c for c in cols if x in c)
    order = sorted(range(len(lead)), key=lambda i: lead[i])
    return tuple(sorted(tuple(c[i] for i in order) for c in cols))


def coordinate_algebras(d):
    """All algebras given by a partition of 0..d-1 and a table for each part.  The block of a
    table with a rows and b columns is spanned by F_ij = sum_s e_(is),(js), where (is) is the
    entry in row i and column s.  The value is the type."""
    out = {}

    def rec(rem, cur):
        if not rem:
            out[tuple(sorted(cur))] = tuple(sorted((len(c[0]), len(c)) for c in cur))
            return
        for r in range(len(rem)):
            for sub in combinations(rem[1:], r):
                S = (rem[0],) + sub
                rest = [x for x in rem if x not in S]
                for a in range(1, len(S) + 1):
                    if len(S) % a == 0:
                        for t in {canonical([w[k:k + a] for k in range(0, len(S), a)]) for w in permutations(S)}:
                            rec(rest, cur + [t])

    rec(list(range(d)), [])
    return out


def superoperator(A, scale):
    """scale * E_A as {matrix unit: {matrix unit: coefficient}}."""
    out = {}
    for block in A:
        for i, j in product(range(len(block[0])), repeat=2):
            F = [(col[i], col[j]) for col in block]
            for xy in F:
                out[xy] = {uv: scale // len(block) for uv in F}
    return out


def compose(P, Q):
    """P after Q."""
    out = {}
    for x, image in Q.items():
        acc = {}
        for y, v in image.items():
            for z, w in P.get(y, {}).items():
                acc[z] = acc.get(z, 0) + v * w
        if acc:
            out[x] = acc
    return out


def scaled(P, c):
    return {x: {y: c * v for y, v in image.items()} for x, image in P.items()}


def inclusion_from_traces(A, B):
    """Lambda_ij = Tr(z_i f_j)/b_i, where z_i is the i-th central projection of A and f_j a
    minimal projection in block j of B (one row of its table)."""
    L = []
    for X in A:
        z = {x for col in X for x in col}
        row = []
        for Y in B:
            values = {Fraction(sum(col[i] in z for col in Y), len(X)) for i in range(len(Y[0]))}
            row.append(values.pop() if len(values) == 1 else None)
        L.append(tuple(row))
    return tuple(L)


def theorem1(d):
    algs = coordinate_algebras(d)
    scale = factorial(d)
    maps = {A: superoperator(A, scale) for A in algs}
    lam = {(A, B): inclusion_from_traces(A, B) for A in algs for B in algs
           if liouville(algs[A]) >= liouville(algs[B]) and compose(maps[B], maps[A]) == scaled(maps[B], scale)}
    below = {A: sorted((B for B in algs if B != A and (A, B) in lam), key=lambda B: -liouville(algs[B])) for A in algs}
    ok = dict.fromkeys(("dimensions", "longest", "cover", "defect", "parity", "potential", "commutant"), True)
    covers, triples = set(), 0
    for A in algs:
        ta = [(len(c[0]), len(c)) for c in A]
        longest, number = {A: 0}, {A: 1}
        for B in below[A]:
            L, tb = lam[A, B], [(len(c[0]), len(c)) for c in B]
            r, s = row_sums(L), col_sums(L)
            ok["dimensions"] &= all(x == int(x) >= 0 for row in L for x in row) and min(r + s) >= 1 and all(
                sum(x * c for x, (c, _) in zip(row, tb)) == a for row, (a, _) in zip(L, ta)) and all(
                sum(x * b for x, (_, b) in zip(col, ta)) == m for col, (_, m) in zip(zip(*L), tb))
            between = [C for C in below[A] if C != B and (C, B) in lam]
            longest[B] = 1 + max([longest[C] for C in between], default=0)
            number[B] = sum(number[C] for C in [A] + between if longest[C] == longest[B] - 1)
            if algs[A] == top(d) and algs[B] == bottom(d):
                total = longest[B], number[B]
            ok["longest"] &= longest[B] == e_of(L)
            if not between:
                covers.add((A, B))
            ok["cover"] &= (not between) == (e_of(L) == 1) and (
                bool(between) or algs[B] in splits(algs[A]) | merges(algs[A]))
            drop = potential(algs[A]) - potential(algs[B])
            ok["potential"] &= drop == sum(b * (x - 1) for x, (_, b) in zip(r, ta)) + sum(
                c * (x - 1) for x, (c, _) in zip(s, tb)) >= e_of(L)
            for C in between:
                triples += 1
                X, Y = lam[A, C], lam[C, B]
                loss = 2 * sum((x - 1) * (y - 1) for x, y in zip(col_sums(X), row_sums(Y)))
                ok["defect"] &= matmul(X, Y) == L and e_of(L) == e_of(X) + e_of(Y) + loss
    for A in algs:
        lengths = {A: {0}}
        for B in below[A]:
            lengths[B] = {x + 1 for C in lengths if (C, B) in covers for x in lengths[C]}
            ok["parity"] &= {x % 2 for x in lengths[B]} == {e_of(lam[A, B]) % 2}
    prime = {A: tuple(sorted(canonical(list(zip(*c))) for c in A)) for A in algs}
    for A, B in lam:
        order = [[prime[X].index(canonical(list(zip(*c)))) for c in X] for X in (A, B)]
        T = lam.get((prime[B], prime[A]))
        ok["commutant"] &= T is not None and all(
            T[order[1][j]][order[0][i]] == lam[A, B][i][j] for i in range(len(A)) for j in range(len(B)))
    return (len(algs), len(lam) - len(algs), triples), total, ok


T1 = {d: theorem1(d) for d in range(2, 6)}
check("Thm 1: numbers of coordinate algebras, of strict inclusions B < A found by E_B E_A = E_B, and of chains "
      "A > C > B, d = 2, ..., 5", {d: v[0] for d, v in T1.items()},
      {2: (3, 3, 1), 3: (9, 30, 46), 4: (41, 370, 1432), 5: (183, 4903, 44581)})


def every(key):
    return [d for d, v in T1.items() if not v[2][key]]


check("(2): the multiplicities Tr(z_i f_j)/b_i are integers and satisfy a = Lc and n = L^T b", every("dimensions"), [])
check("Thm 1(a): for every pair the longest chain found by search has 2|L| - k(A) - k(B) steps", every("longest"), [])
check("Lemma 3 and Thm 1(b): for every triple L(A:B) = L(A:C) L(C:B) and the defect identity holds", every("defect"), [])
check("Thm 1(c): nothing lies between A and B exactly when e(A:B) = 1, and then B is a split or a merge", every("cover"), [])
check("Thm 1(d): the unrefinable chains of every pair have lengths of the parity of e(A:B)", every("parity"), [])
check("Thm 2(a): p(A) - p(B) = sum b_i(r_i-1) + sum c_j(s_j-1) >= e(A:B) for every pair", every("potential"), [])
check("Lemma 6: taking commutants reverses every inclusion and transposes its matrix", every("commutant"), [])
check("Cor 1(a), Prop 6: length and number of the longest chains from M_d to the scalars among all these algebras",
      {d: v[1] for d, v in T1.items()}, {2: (2, 1), 3: (4, 9), 4: (6, 378), 5: (8, 45630)})

# --------------------------------------------------------- Corollary 1 and Theorem 2 on types


def theorem2_types(dmax):
    count, bad = 0, []
    for A in (T for d in range(1, dmax + 1) for T in types(d)):
        reached = set()
        for B in types(sum(a * b for a, b in A)):
            for L in inclusions(A, B):
                count += 1
                drop = potential(A) - potential(B)
                formula = sum(b * (r - 1) for r, (_, b) in zip(row_sums(L), A)) + sum(
                    c * (s - 1) for s, (c, _) in zip(col_sums(L), B))
                if drop != formula or drop < e_of(L) or (e_of(L) == 0) != (drop == 0):
                    bad.append((A, B, L))
                if drop == 1:
                    reached.add(B)
        if reached != splits(A, True) | merges(A, True):
            bad.append((A, reached))
    return count, bad


check("Thm 2(a), (b): 5997 triples (A, B, inclusion matrix) for d <= 6; the drop is at least e, and it is 1 "
      "exactly for the simple splits and simple merges", theorem2_types(6), (5997, []))


def moves(T, simple=False):
    return splits(T, simple) | merges(T, simple)


def length_sets(d):
    """Bit masks of the lengths of unrefinable chains M_d -> T and T -> scalars, over types."""
    order = sorted(types(d), key=potential, reverse=True)       # every move lowers the potential
    up, down = dict.fromkeys(order, 0), dict.fromkeys(order, 0)
    up[top(d)] = down[bottom(d)] = 1
    for T in order:
        for C in moves(T):
            up[C] |= up[T] << 1
    for T in reversed(order):
        for C in moves(T):
            down[T] |= down[C] << 1
    return up, down


def bits(mask):
    return {i for i in range(mask.bit_length()) if mask >> i & 1}


bad = []
for d in range(1, 9):
    up, down = ({T: max(bits(v)) for T, v in side.items()} for side in length_sets(d))
    bad += [T for T in types(d) if down[T] != 2 * sum(a for a, _ in T) - len(T) - 1
            or up[T] + down[T] != 2 * d - 2 - 2 * sum((a - 1) * (b - 1) for a, b in T)]
check("Cor 1(b), (c): for every type with d <= 8 the longest ladder through it has 2d-2-2 sum (a_i-1)(b_i-1) steps, "
      "and the longest chain from it to the scalars 2 sum a_i - k - 1", bad, [])
check("Cor 1(b): numbers of types and of types on a ladder of length 2d-2, for d = 1, ..., 7",
      [(len(types(d)), sum(all(1 in x for x in T) for T in types(d))) for d in range(1, 8)],
      [(1, 1), (3, 3), (5, 5), (11, 10), (17, 16), (34, 29), (52, 45)])

# ---------------------------------------------------------------- Theorem 4: words


def dyck_like(n):
    """Words with n letters S and n letters M whose proper nonempty prefixes have more S than M."""
    layer = [("", 0, 0)]
    for t in range(2 * n):
        layer = [(w + x, s + (x == "S"), m + (x == "M")) for w, s, m in layer for x in "SM"]
        layer = [(w, s, m) for w, s, m in layer if s <= n and (s > m or (t == 2 * n - 1 and s == m))]
    return {w for w, _, _ in layer}


def ladder_words(d):
    layer = {(top(d), "")}
    for _ in range(2 * d - 2):
        layer = {(C, w + "S") for T, w in layer for C in splits(T, True)} | {
            (C, w + "M") for T, w in layer for C in merges(T, True)}
    return {T for T, _ in layer}, {w for _, w in layer}


words = {d: ladder_words(d) for d in range(2, 10)}
check("Thm 2(c): 2d-2 simple moves from M_d always end at the scalars, d = 2, ..., 9",
      all(ends == {bottom(d)} for d, (ends, _) in words.items()))
check("Thm 4(a): the words of the ladders of length 2d-2 are the words with h_t >= 1, d = 2, ..., 9",
      all(w == dyck_like(d - 1) for d, (_, w) in words.items()))
check("Thm 4(a): their numbers are the Catalan numbers C_(d-2)", [len(w) for _, w in words.values()],
      [comb(2 * d - 4, d - 2) // (d - 1) for d in words])
sequences = [[top(4)]]
for _ in range(6):
    sequences = [s + [C] for s in sequences for C in moves(s[-1], True)]
flat, mixed = ((1, 1),) * 4, ((1, 2), (2, 1))
check("Example d = 4: there are 8 type sequences of length 6; the 4 without the type of a maximal abelian "
      "algebra all contain the type M_2 + C I_2",
      (len(sequences), sum(flat not in s for s in sequences), all((flat in s) != (mixed in s) for s in sequences)),
      (8, 4, True))
FIGURE = {top(4), ((1, 1), (3, 1)), ((2, 1), (2, 1)), ((1, 1), (1, 1), (2, 1)), flat, ((2, 2),),
          ((1, 1), (1, 1), (1, 2)), ((1, 1), (1, 3)), ((1, 2), (1, 2)), bottom(4)}
check("Section 10: there are 11 types for d = 4, and the ten types of the published figure miss exactly M_2 + C I_2",
      (len(types(4)), set(types(4)) - FIGURE, FIGURE <= set(types(4))), (11, {mixed}, True))

# --------------------------------------------- Theorem 3: ladders built from random subspaces


def random_ladder(d):
    """A longest ladder made of random splits of subspaces and random merges.  A rung is a pair
    (full subspaces, scalar subspaces), each subspace given by a matrix with orthonormal columns."""
    full, scalar, word = [ident(d)], [], ""
    rungs = [(tuple(full), tuple(scalar))]
    while full or len(scalar) > 1:
        letter = RNG.choice(["S"] * bool(full) + ["M"] * (len(scalar) > 1))
        if letter == "S":
            V = full.pop(RNG.randrange(len(full)))
            n = len(V.re[0])
            V, a = V * random_unitary(n), RNG.randint(1, n - 1)
            for W in (V.cols(range(a)), V.cols(range(a, n))):
                (full if len(W.re[0]) > 1 else scalar).append(W)
        else:
            X, Y = (scalar.pop(RNG.randrange(len(scalar))) for _ in range(2))
            scalar.append(X.beside(Y))
        word += letter
        rungs.append((tuple(full), tuple(scalar)))
    return word, rungs


def rung_channel(rung):
    basis = []
    for V in rung[0]:
        n = len(V.re[0])
        basis += [V.cols([i]) * V.cols([j]).star() for i in range(n) for j in range(n)]
    return projection_onto(basis + [V * V.star() for V in rung[1]])


def theorem3(d, samples):
    """The statements that fail for some random ladder, the words, and the number with P_F as a rung."""
    failed, seen, hits = set(), set(), 0
    for _ in range(samples):
        word, rungs = random_ladder(d)
        E = [rung_channel(r) for r in rungs]
        centres = [[V * V.star() for V in r[0] + r[1]] for r in rungs]
        atoms, commute = [ident(d)], True                 # joint refinement of all central projections
        for z in (z for c in centres for z in c):
            commute &= all((z * p - p * z).zero() for p in atoms)
            atoms = [q for p in atoms for q in (z * p, p - z * p) if not q.zero()]
        P = projection_onto(atoms)
        ranks = [X.trace()[0] for X in E]
        drops = [x - y for x, y in zip(ranks, ranks[1:])]
        at = [t for t, X in enumerate(E) if X == P]
        statements = {
            "ladder": E[0] == ident(d * d) and ranks[-1] == 1 and len(E) == 2 * d - 1
                      and all(Y * X == Y != X for X, Y in zip(E, E[1:])),
            "centres generate d lines": commute and [p.trace() for p in atoms] == [(1, 0)] * d,
            "coordinate subspaces": all((z * p).zero() or z * p == p for c in centres for z in c for p in atoms),
            "P_F commutes with the rungs": all(P * X == X * P for X in E),
            "position of P_F": at == ([d - 1] if word == "S" * (d - 1) + "M" * (d - 1) else []),
            "pinching iff no merge before": all((X == kraus_map(c, [1] * len(c))) == (t <= word.index("M"))
                                                for t, (X, c) in enumerate(zip(E, centres))),
            "rank drops": all(x == 1 if w == "M" else x >= 2 and x % 2 == 0 for x, w in zip(drops, word))}
        failed |= {name for name, good in statements.items() if not good}
        seen.add(word)
        hits += bool(at)
    return sorted(failed), len(seen), 0 < hits < samples


check("Thm 3, Thm 4(b), (c), Cor 2: 30 random ladders of length 6 on C^4: the centres generate one frame, all rungs are "
      "coordinate algebras on it, its pinching commutes with all rungs and is a rung exactly for the word SSSMMM; "
      "both words occur", theorem3(4, 30), ([], 2, True))
check("Thm 3, Thm 4(b), (c), Cor 2: the same for 24 random ladders of length 8 on C^5; all 5 words occur",
      theorem3(5, 24), ([], 5, True))

# ------------------------------------------- coordinate ladders: Theorem 4 and Proposition 6


def partition_moves(state):
    """Simple moves on a marked partition, a set of pairs (bit mask, is full)."""
    out = []
    scalars = [x for x, full in state if not full]
    for S, full in state:
        if full:
            low, rest = S & -S, S & (S - 1)
            sub = (rest - 1) & rest                       # proper subsets of rest, joined to the lowest point
            while True:
                X, Y = low | sub, rest ^ sub
                out.append((state - {(S, True)}) | {(X, X & (X - 1) != 0), (Y, Y & (Y - 1) != 0)})
                if sub == 0:
                    break
                sub = (sub - 1) & rest
    for X, Y in combinations(scalars, 2):
        out.append((state - {(X, False), (Y, False)}) | {(X | Y, False)})
    return out


def graph(d):
    start = frozenset({(2 ** d - 1, True)})
    layers, edges = [[start]], {}
    for _ in range(2 * d - 2):
        for s in layers[-1]:
            edges[s] = partition_moves(s)
        layers.append(list({t for s in layers[-1] for t in edges[s]}))
    return start, layers, edges


def walk(start, edges, steps, allowed=None):
    count = {start: 1}
    for _ in range(steps):
        new = {}
        for s, c in count.items():
            for t in edges[s]:
                if allowed is None or t in allowed:
                    new[t] = new.get(t, 0) + c
        count = new
    return count


@lru_cache(None)
def recursion(mu, c):
    """N(mu; c) of Proposition 6."""
    if not mu:
        return 1 if c == 1 else comb(c, 2) * recursion(mu, c - 1)
    total = comb(c, 2) * recursion(mu, c - 1) if c > 1 else 0
    for k, m in enumerate(mu):
        for x in range(1, m):
            parts = [y for y in (x, m - x) if y > 1]
            total += Fraction(comb(m, x), 2) * recursion(tuple(sorted(mu[:k] + mu[k + 1:] + tuple(parts))),
                                                         c + 2 - len(parts))
    return total


def cycle_types(n, largest=None):
    if n == 0:
        yield ()
    for k in range(min(n, largest or n), 0, -1):
        for rest in cycle_types(n - k, k):
            yield (k,) + rest


def count_classes(d, layers, edges, start, frame):
    """Orbits of S_d on coordinate ladders by the Burnside lemma: all, those through the frame
    algebra, and whether only involutions fix a ladder."""
    total, through, only_involutions = 0, 0, True
    states = [s for layer in layers for s in layer]
    for lam in cycle_types(d):
        image = []
        for k in lam:
            image += [len(image) + (t + 1) % k for t in range(k)]
        moved = [sum(1 << image[i] for i in range(d) if S >> i & 1) for S in range(2 ** d)]
        fixed = {s for s in states if all((moved[S], full) in s for S, full in s)}
        size = factorial(d)
        for k in set(lam):
            size //= k ** lam.count(k) * factorial(lam.count(k))
        n = sum(walk(start, edges, 2 * d - 2, fixed).values())
        half = walk(start, edges, d - 1, fixed).get(frame, 0)
        total += size * n
        through += size * half * sum(walk(frame, edges, d - 1, fixed).values()) if half else 0
        only_involutions &= n == 0 or lam[0] <= 2
    return total // factorial(d), through // factorial(d), only_involutions


def ladder_by_ladder(d, start, edges):
    """Theorem 4 and Corollary 2 for every coordinate ladder; returns the number of ladders by word."""
    found, good = {}, True

    def visit(seq, word):
        nonlocal good
        s = seq[-1]
        if len(seq) == 2 * d - 1:
            first, last = word.index("M"), word.rindex("S")
            points, ranks = 0, []
            for t, st in enumerate(seq):
                points |= sum(S for S, _ in st if S & (S - 1) == 0)
                good &= all(full or S & (S - 1) == 0 for S, full in st) == (t <= first)       # contains a MASA
                good &= all(not full for _, full in st) == (t > last)                         # abelian
                good &= len(st) == 1 + word[:t].count("S") - word[:t].count("M")
                ranks.append(sum(bin(S).count("1") ** 2 if full else 1 for S, full in st))
            drops = [x - y for x, y in zip(ranks, ranks[1:])]
            good &= all(x == 1 if w == "M" else x >= 2 for x, w in zip(drops, word))
            good &= sum(x for x, w in zip(drops, word) if w == "S") == d * (d - 1)
            good &= points == 2 ** d - 1                                       # the centres generate D_F
            found[word] = found.get(word, 0) + 1
            return
        for t in edges[s]:
            visit(seq + [t], word + ("S" if len(t) > len(s) else "M"))

    visit([start], "")
    return found, good


N_VALUES, CLASSES = {}, {}
for d in range(2, 9):
    start, layers, edges = graph(d)
    frame = frozenset((1 << i, False) for i in range(d))
    n = sum(walk(start, edges, 2 * d - 2).values())
    to_frame = walk(start, edges, d - 1)[frame]
    from_frame = sum(walk(frame, edges, d - 1).values())
    N_VALUES[d] = (n, to_frame * from_frame)
    CLASSES[d] = count_classes(d, layers, edges, start, frame)
    if d <= 5:
        found, good = ladder_by_ladder(d, start, edges)
        flip = str.maketrans("SM", "MS")
        check(f"Thm 4 for each of the {n} coordinate ladders with d = {d}: words, maximal abelian rungs, abelian rungs, "
              "ranks, and the counts agree under reversing the word and exchanging S and M",
              (good, sum(found.values()), set(found) == dyck_like(d - 1),
               all(found[w[::-1].translate(flip)] == c for w, c in found.items())), (True, n, True, True))
check("Prop 6: N(d) for d = 2, ..., 8, by walking through all marked partitions", [v[0] for v in N_VALUES.values()],
      [1, 9, 378, 45630, 12683790, 7014220920, 6970628553840])
check("Prop 6(a): the recursion gives the same numbers", [recursion((d,), 0) for d in N_VALUES],
      [v[0] for v in N_VALUES.values()])
check("Prop 6(b): (d!(d-1)!/2^(d-1))^2 of them pass through the frame algebra", [v[1] for v in N_VALUES.values()],
      [(factorial(d) * factorial(d - 1) // 2 ** (d - 1)) ** 2 for d in N_VALUES])
check("Prop 6(c): numbers of unitary classes for d = 2, ..., 8", [v[0] for v in CLASSES.values()],
      [1, 2, 22, 522, 24175, 1905441, 236346826])
check("Prop 6(c): numbers of unitary classes with a maximal abelian rung", [v[1] for v in CLASSES.values()],
      [1, 2, 18, 353, 13126, 821904, 80196348])
check("Prop 6(c): a permutation of the frame that fixes a coordinate ladder is an involution, d <= 8",
      all(v[2] for v in CLASSES.values()))

# ------------------------------------------- Theorem 5: unrefinable ladders and addition chains


def addition_chain(n):
    """A shortest addition chain for n, increasing, by iterative deepening."""
    def search(chain, left):
        if chain[-1] == n:
            return chain
        if left == 0 or chain[-1] << left < n:
            return None
        for s in sorted({x + y for x in chain for y in chain if chain[-1] < x + y <= n}, reverse=True):
            found = search(chain + [s], left - 1)
            if found:
                return found
        return None

    return next(found for found in (search([1], k) for k in range(n)) if found)


ADD = {n: addition_chain(n) for n in range(1, 41)}
check("Thm 5: shortest addition chain lengths l(1), ..., l(40)", [len(c) - 1 for c in ADD.values()],
      [0, 1, 2, 2, 3, 3, 4, 3, 4, 4, 5, 4, 5, 5, 5, 4, 5, 5, 6, 5, 6, 6, 6, 5, 6, 6, 6, 6, 7, 6, 7, 5, 6, 6, 7, 6, 7, 7, 7, 6])
LENGTHS = {d: bits(length_sets(d)[0][bottom(d)]) for d in range(2, 17)}
check("Thm 5(a): the lengths of the unrefinable ladders are exactly 2m with l(d) <= m <= d-1, d = 2, ..., 16",
      [d for d, v in LENGTHS.items() if v != set(range(2 * len(ADD[d]) - 2, 2 * d - 1, 2))], [])


def constructed(d, m):
    """Runs the construction of a ladder with m splits from the proof of Theorem 5(a) on types."""
    summand = {x: next(y for y in ADD[d] if x - y in ADD[d]) for x in ADD[d][1:]}
    seq = [top(d)]

    def split(a, b, x):
        assert 1 <= x < a
        seq.append(replace(seq[-1], [(a, b)], [(x, b), (a - x, b)]))

    def merge(X, Y):
        assert X[0] == Y[0]
        seq.append(replace(seq[-1], [X, Y], [(X[0], X[1] + Y[1])]))

    g = d - 1                                       # splits so far + sum (a_i - 1)
    while g > m:
        T = seq[-1]
        pair = next(((X, Y) for X, Y in combinations(T, 2) if X[0] == Y[0]), None)
        if pair is None:
            split(*T[-1], summand[T[-1][0]])
        elif g - (pair[0][0] - 1) >= m:
            merge(*pair)
            g -= pair[0][0] - 1
        else:
            r = 1 + g - m
            for a, b in pair:
                for size in range(a, r, -1):
                    split(size, b, 1)
            merge(*((r, b) for _, b in pair))
            g = m
    while seq[-1][-1][0] > 1:
        split(*seq[-1][-1], 1)
    while len(seq[-1]) > 1:
        merge(*seq[-1][:2])
    return seq[-1] == bottom(d) and len(seq) - 1 == 2 * m and all(Q in moves(P) for P, Q in zip(seq, seq[1:]))


check("Thm 5(a): the construction of the proof gives an unrefinable ladder of length 2m for all 2 <= d <= 40 and "
      "l(d) <= m <= d-1", [(d, m) for d in range(2, 41) for m in range(len(ADD[d]) - 1, d) if not constructed(d, m)], [])
check("Thm 5(b): no split or merge lowers the Liouville rank by more than a factor 2, d <= 16",
      all(2 * liouville(C) >= liouville(T) for d in range(1, 17) for T in types(d) for C in moves(T)))


def shortest_sequences(d):
    count = {top(d): 1}
    for _ in range(min(LENGTHS[d])):
        new = {}
        for T, c in count.items():
            for C in moves(T):
                new[C] = new.get(C, 0) + c
        count = new
    return count[bottom(d)]


check("Thm 5(b): the shortest length is 2 log_2 d only for d = 2, 4, 8, 16 among d <= 16, each with one type sequence",
      [(d, min(LENGTHS[d]), shortest_sequences(d)) for d in LENGTHS if 2 ** min(LENGTHS[d]) == d * d],
      [(2, 2, 1), (4, 4, 1), (8, 6, 1), (16, 8, 1)])

# -------------------------------------------------------------- the ladders named in the text


def explicit(d, chain):
    """Checks a chain of coordinate algebras as channels; returns types, Liouville ranks and channels."""
    scale = lcm(*range(1, d + 1))
    E = [superoperator(A, scale) for A in chain]
    legal = all(compose(Y, X) == scaled(Y, scale) and X != Y for X, Y in zip(E, E[1:]))
    ranks = [Fraction(sum(im.get(x, 0) for x, im in X.items()), scale) for X in E]
    return legal, ranks, [tuple(sorted((len(c[0]), len(c)) for c in A)) for A in chain], E, scale


def scalar_block(S):
    return tuple((x,) for x in S)


four = [[((0, 1, 2, 3),)], [((0, 1, 2),), ((3,),)], [((0, 1),), ((2,),), ((3,),)], [((0, 1),), scalar_block((2, 3))],
        [((0,),), ((1,),), scalar_block((2, 3))], [scalar_block((0, 1)), scalar_block((2, 3))], [scalar_block(range(4))]]
legal, ranks, ts, _, _ = explicit(4, four)
check("Section 1: the example for d = 4 is a ladder of 6 steps with ranks 16, 10, 6, 5, 3, 2, 1, potentials 3, ..., -3 "
      "and no maximal abelian rung; its rungs 0, 1, 2 and no others have all multiplicities 1",
      (legal, ranks, [potential(T) for T in ts], flat in ts, [t for t in range(7) if all(b == 1 for _, b in ts[t])]),
      (True, [16, 10, 6, 5, 3, 2, 1], [3, 2, 1, 0, -1, -2, -3], False, [0, 1, 2]))
book = [[scalar_block((i,)) for i in range(k)] + [(tuple(range(k, 8)),)] for k in range(8)]
book += [[scalar_block(range(m + 1))] + [scalar_block((i,)) for i in range(m + 1, 8)] for m in range(1, 8)]
legal, ranks, ts, E, scale = explicit(8, book)
diagonal = {(x, x): {(x, x): scale} for x in range(8)}
walsh = {(x, x): {(y, y): scale // 8 for y in range(8)} for x in range(8)}
check("Section 1: the chain of the book for d = 8 has 14 steps and ranks 64, 50, 38, 28, 20, 14, 10, 8, 7, ..., 1; "
      "step 7 is the complete pinching and step 14 is W_8", (legal, ranks, E[7] == diagonal, E[14] == walsh),
      (True, [64, 50, 38, 28, 20, 14, 10, 8, 7, 6, 5, 4, 3, 2, 1], True, True))
check("Cor 2: for d = 8 the first step of a ladder of length 14 leads to rank 50, 40, 34 or 32, and each case extends",
      {liouville(C): max(bits(length_sets(8)[1][C])) for C in splits(top(8), True)}, {50: 13, 40: 13, 34: 13, 32: 13})
short = [[(tuple(range(8)),)], [((0, 1, 2, 3),), ((4, 5, 6, 7),)], [((0, 1, 2, 3), (4, 5, 6, 7))],
         [((0, 1), (4, 5)), ((2, 3), (6, 7))], [((0, 1), (2, 3), (4, 5), (6, 7))],
         [scalar_block((0, 2, 4, 6)), scalar_block((1, 3, 5, 7))], [scalar_block(range(8))]]
legal, ranks, ts, _, _ = explicit(8, short)
check("Thm 5(b): the ladder of length 6 for d = 8 has Liouville ranks 64, 32, ..., 1 and Choi ranks 1, 2, ..., 64, "
      "and its rung of rank 8 is (M_2 + M_2) (x) I_2",
      (legal, ranks, [choi_rank(T) for T in ts], ts[3]),
      (True, [64, 32, 16, 8, 4, 2, 1], [1, 2, 4, 8, 16, 32, 64], ((2, 2), (2, 2))))

print(f"{CHECKS} checks, {FAILS} failures")
sys.exit(1 if FAILS else 0)
