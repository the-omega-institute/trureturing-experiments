#!/usr/bin/env python3
"""Exact finite checks for the note intersections-by-composing-projections.md.

A family of flats (nonempty affine subspaces) of F_q^n is compatible if every member F
carries an idempotent affine map P_F with image F and im(P_F o P_G) = F cap G whenever
F and G meet.  The note proves that such a family has at most (q+1)^n members, that
equality holds only for the translates of the coordinate subspaces of one frame with
their coordinate projections, and it classifies the De Morgan negations of the subspace
lattice that extend the coordinate negation.  Each line names the statement it tests:

  Lemmas 1, 2        affine idempotents; the linear form of condition (2)
  Theorem 1          all maximal compatible linear systems in F_q^3; projections that
                     do not commute
  Theorem 2          all sets of proper subspaces of F_2^3; the largest families
  Theorem 3          the counts for F_4^3; the 125 idempotents of the axis-wise monoid,
                     all pairs and all words of length 3
  Theorem 4          frames, largest families, single dimensions; Example 1 (twisted
                     lines) and Example 2 (triangle)
  Theorem 5          flats that can be added to the coordinate subspaces
  Lemmas 4, 5        De Morgan maps on small lattices; negations from polarities
  Theorem 6, Prop 1  polarities extending the coordinate negation; absolute points; n = 2
  Theorem 7          restriction maps; the affine obstruction; the lattice of flats
  Proposition 2      longer words in two projections

Points of F_q^n are the integers x_0 + x_1 q + ... + x_{n-1} q^(n-1); subsets of points
are bit masks.  All arithmetic is exact and nothing is random.  Standard library only,
no input files.  Exit status 1 if any check fails.
"""
from itertools import combinations, product
from math import comb, factorial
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


def bits(m):
    out = []
    while m:
        low = m & -m
        out.append(low.bit_length() - 1)
        m ^= low
    return out


# ------------------------------------------------------------------ finite fields
# GF(p^k) as polynomials in x of degree < k, element sum c_i p^i, with
# x^2 = x + 1 (q = 4), x^3 = x + 1 (q = 8), x^2 = -1 (q = 9).

PRIME_POWER = {2: (2, 1), 3: (3, 1), 4: (2, 2), 5: (5, 1), 7: (7, 1), 8: (2, 3), 9: (3, 2)}
REDUCTION = {4: [1, 1], 8: [1, 1, 0], 9: [2, 0]}   # x^k = sum red[i] x^i


class Field:
    def __init__(self, q):
        p, k = PRIME_POWER[q]
        self.q, self.p, self.k = q, p, k
        dig = lambda a: [(a // p ** i) % p for i in range(k)]
        und = lambda d: sum(d[i] * p ** i for i in range(k))

        def pmul(a, b):
            A, B, C = dig(a), dig(b), [0] * (2 * k - 1)
            for i in range(k):
                for j in range(k):
                    C[i + j] = (C[i + j] + A[i] * B[j]) % p
            for d in range(2 * k - 2, k - 1, -1):
                c, C[d] = C[d], 0
                for i in range(k):
                    C[d - k + i] = (C[d - k + i] + c * REDUCTION[q][i]) % p
            return und(C[:k])

        R = range(q)
        self.add = [[und([(x + y) % p for x, y in zip(dig(a), dig(b))]) for b in R] for a in R]
        self.mul = [[pmul(a, b) for b in R] for a in R]
        self.neg = [self.add[a].index(0) for a in R]

    def power(self, a, e):
        r = 1
        for _ in range(e):
            r = self.mul[r][a]
        return r

    def automorphisms(self):
        """the Frobenius powers t -> t^(p^j), j = 0, ..., k-1"""
        return [tuple(self.power(t, self.p ** j) for t in range(self.q)) for j in range(self.k)]

    def axioms_hold(self):
        q, A, M = self.q, self.add, self.mul
        for a in range(q):
            for b in range(q):
                if A[a][b] != A[b][a] or M[a][b] != M[b][a]:
                    return False
                for c in range(q):
                    if A[A[a][b]][c] != A[a][A[b][c]] or M[M[a][b]][c] != M[a][M[b][c]]:
                        return False
                    if M[a][A[b][c]] != A[M[a][b]][M[a][c]]:
                        return False
        return all(A[0][a] == a and M[1][a] == a for a in range(q)) and \
            all(1 in M[a] for a in range(1, q))


FIELDS = {}


def field(q):
    if q not in FIELDS:
        FIELDS[q] = Field(q)
    return FIELDS[q]


# ------------------------------------------------------------------ affine spaces

class Space:
    """F_q^n; points are integers, subsets of points are bit masks."""

    def __init__(self, q, n):
        self.q, self.n = q, n
        self.F = field(q)
        A, M = self.F.add, self.F.mul
        self.N = q ** n
        self.full = (1 << self.N) - 1
        self.vecs = [tuple((v // q ** i) % q for i in range(n)) for v in range(self.N)]
        self.idx = {v: i for i, v in enumerate(self.vecs)}
        self.vadd = [[self.idx[tuple(A[a][b] for a, b in zip(self.vecs[x], self.vecs[y]))]
                      for y in range(self.N)] for x in range(self.N)]
        self.smul = [[self.idx[tuple(M[c][a] for a in self.vecs[x])] for x in range(self.N)]
                     for c in range(q)]
        self.vneg = [self.smul[self.F.neg[1]][x] for x in range(self.N)]
        self.e = [self.idx[tuple(int(i == j) for i in range(n))] for j in range(n)]
        self.subspaces = self._subspaces()
        self.dim = {}
        for U in self.subspaces:
            d, s = 0, U.bit_count()
            while s > 1:
                s //= q
                d += 1
            self.dim[U] = d
        self._flats = None

    def span(self, gens):
        S = {0}
        for g in gens:
            S = {self.vadd[s][self.smul[c][g]] for s in S for c in range(self.q)}
        m = 0
        for s in S:
            m |= 1 << s
        return m

    def _subspaces(self):
        seen, frontier = {1}, [1]
        while frontier:
            new = []
            for U in frontier:
                P = bits(U)
                for v in range(1, self.N):
                    if not (U >> v) & 1:
                        W = 0
                        for u in P:
                            for c in range(self.q):
                                W |= 1 << self.vadd[u][self.smul[c][v]]
                        if W not in seen:
                            seen.add(W)
                            new.append(W)
            frontier = new
        return sorted(seen, key=lambda m: (m.bit_count(), m))

    def translate(self, U, x):
        m = 0
        for u in bits(U):
            m |= 1 << self.vadd[x][u]
        return m

    def direction(self, F):
        return self.translate(F, self.vneg[bits(F)[0]])

    def flats(self):
        """all (flat, direction) pairs"""
        if self._flats is None:
            out = []
            for U in self.subspaces:
                seen = set()
                for x in range(self.N):
                    F = self.translate(U, x)
                    if F not in seen:
                        seen.add(F)
                        out.append((F, U))
            self._flats = out
        return self._flats

    def complements(self, U):
        d = self.dim[U]
        return [K for K in self.subspaces if self.dim[K] == self.n - d and K & U == 1]

    def proj(self, F, K):
        """the idempotent affine map onto F whose linear part has kernel K: y -> F cap (y + K)"""
        P = []
        for y in range(self.N):
            s = self.translate(K, y) & F
            P.append(s.bit_length() - 1)
        return tuple(P)

    def image(self, P, S):
        m = 0
        for s in bits(S):
            m |= 1 << P[s]
        return m

    def coord(self, basis, S):
        return self.span([basis[i] for i in S])

    def linear_part(self, P):
        z = P[0]
        return tuple(self.vadd[P[v]][self.vneg[z]] for v in range(self.N))


def compatible(sp, a, b):
    """condition (2) for a = (F, P_F), b = (G, P_G): both compositions have image F cap G if it is nonempty"""
    F, P = a
    G, Q = b
    meet = F & G
    return meet == 0 or (sp.image(P, G) == meet and sp.image(Q, F) == meet)


def is_affine(sp, f):
    for x in range(sp.N):
        d = sp.vadd[f[x]][sp.vneg[f[0]]]
        for y in range(sp.N):
            if sp.vadd[f[sp.vadd[x][y]]][sp.vneg[f[y]]] != d:
                return False
    return True


def frames(sp):
    """all frames: unordered sets of n independent lines; returns (basis, coordinate subspaces)"""
    lines = [U for U in sp.subspaces if sp.dim[U] == 1]
    out = []
    for T in combinations(lines, sp.n):
        gens = [bits(L)[1] for L in T]
        if sp.span(gens) == sp.full:
            coords = {}
            for k in range(sp.n + 1):
                for S in combinations(range(sp.n), k):
                    coords[sp.coord(gens, S)] = S
            out.append((gens, coords))
    return out


def frame_family(sp, gens):
    """E_Phi: every translate of every coordinate subspace, with its coordinate projection"""
    fam = {}
    n = sp.n
    for k in range(n + 1):
        for S in combinations(range(n), k):
            U = sp.coord(gens, S)
            K = sp.coord(gens, [i for i in range(n) if i not in S])
            for x in range(sp.N):
                F = sp.translate(U, x)
                if F not in fam:
                    fam[F] = (U, K)
    return fam


def gl_order(q, n):
    r = 1
    for i in range(n):
        r *= q ** n - q ** i
    return r


SPACES = {}


def space(q, n):
    if (q, n) not in SPACES:
        SPACES[(q, n)] = Space(q, n)
    return SPACES[(q, n)]


# ------------------------------------------------------------------ cliques

def cliques(adj, verts, all_maximal=False):
    """Bron-Kerbosch with pivoting on bit sets.  Returns (maximum size, maximum cliques,
    number of maximal cliques, maximal cliques if all_maximal)."""
    best = [0]
    maxi, allc, count = [], [], [0]

    def rec(R, P, X):
        if P == 0:
            if X == 0:
                count[0] += 1
                if all_maximal:
                    allc.append(list(R))
                if len(R) > best[0]:
                    best[0] = len(R)
                    maxi.clear()
                if len(R) == best[0]:
                    maxi.append(list(R))
            return
        if not all_maximal and len(R) + P.bit_count() < best[0]:
            return
        u = max(bits(P | X), key=lambda w: (P & adj[w]).bit_count())
        for v in bits(P & ~adj[u]):
            R.append(v)
            rec(R, P & adj[v], X & adj[v])
            R.pop()
            P &= ~(1 << v)
            X |= 1 << v

    rec([], sum(1 << v for v in verts), 0)
    return best[0], maxi, count[0], allc


def compat_graph(sp, items):
    """items: (flat, idempotent); edge iff different flats and compatible"""
    m = len(items)
    adj = [0] * m
    for i in range(m):
        for j in range(i + 1, m):
            if items[i][0] != items[j][0] and compatible(sp, items[i], items[j]):
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    return adj


# ================================================================== fields
for q in (2, 3, 4, 5, 7, 8, 9):
    check(f"the tables of GF({q}) satisfy the field axioms", field(q).axioms_hold())

# ================================================================== Lemmas 1 and 2
for q, n in ((2, 2), (3, 2), (4, 2), (2, 3)):
    sp = space(q, n)
    idem = set()
    for cols in product(range(sp.N), repeat=n):
        L = []
        for v in sp.vecs:
            acc = 0
            for i, c in enumerate(v):
                acc = sp.vadd[acc][sp.smul[c][cols[i]]]
            L.append(acc)
        for c in range(sp.N):
            f = tuple(sp.vadd[L[v]][c] for v in range(sp.N))
            if all(f[f[x]] == f[x] for x in range(sp.N)):
                idem.add(f)
    pairs = {sp.proj(F, K) for F, U in sp.flats() for K in sp.complements(U)}
    npairs = sum(len(sp.complements(U)) for F, U in sp.flats())
    check(f"Lemma 1, F_{q}^{n}: the affine idempotents are exactly the maps onto a flat along a "
          f"complement of its direction, {npairs} of them",
          (len(idem), idem == pairs, len(pairs)), (npairs, True, npairs))
    lin = all(f[sp.vadd[x][y]] == sp.vadd[f[x]][f[y]] for f in idem if sp.image(f, sp.full) & 1
              for x in range(sp.N) for y in range(sp.N))
    check(f"Lemma 1, F_{q}^{n}: an affine idempotent whose image is a linear subspace is linear", lin)

for q, n in ((4, 2), (2, 3), (3, 2)):
    sp = space(q, n)
    items = [(F, sp.proj(F, K), U) for F, U in sp.flats() for K in sp.complements(U)]
    lins = [sp.linear_part(P) for F, P, U in items]
    kers = [sum(1 << v for v in range(sp.N) if L[v] == 0) for L in lins]
    bad = met = holds = 0
    for i, (F, P, U) in enumerate(items):
        for G, Q, W in items:
            if F & G:
                met += 1
                a = sp.image(P, sp.image(Q, sp.full)) == F & G
                b = (sp.image(lins[i], W) | W) == W
                c = (W & U).bit_count() * (W & kers[i]).bit_count() == W.bit_count()
                holds += a
                bad += not a == b == c
    check(f"Lemma 2, F_{q}^{n}: on all {met} ordered pairs of (flat, idempotent) pairs that meet, im(P_F o P_G) = "
          f"F cap G iff L_F(U_G) <= U_G iff U_G is the sum of its parts in U_F and ker L_F; both cases occur",
          (bad, 0 < holds < met), (0, True))

# ================================================================== F_4^3
S43 = space(4, 3)
FL43 = S43.flats()
check("Theorem 3, F_4^3: there are 44 linear subspaces, by dimension [1, 21, 21, 1]",
      [sum(1 for U in S43.subspaces if S43.dim[U] == r) for r in range(4)], [1, 21, 21, 1])
check("Theorem 3, F_4^3: there are 485 flats, by dimension [64, 336, 84, 1]",
      [sum(1 for F, U in FL43 if S43.dim[U] == r) for r in range(4)], [64, 336, 84, 1])
check("Theorem 3, F_4^3: the bounds C(3,r) 4^(3-r) are [64, 48, 12, 1], with sum 125 = (4+1)^3",
      ([comb(3, r) * 4 ** (3 - r) for r in range(4)], sum(comb(3, r) * 4 ** (3 - r) for r in range(4))),
      ([64, 48, 12, 1], 125))
STD = {S43.coord(S43.e, S) for k in range(4) for S in combinations(range(3), k)}
check("Theorem 3, F_4^3: there are 288 oblique lines and 72 oblique planes (direction not a coordinate subspace)",
      [sum(1 for F, U in FL43 if S43.dim[U] == r and U not in STD) for r in (1, 2)], [288, 72])

# ================================================================== the axis-wise monoid
A4, M4 = S43.F.add, S43.F.mul


def axis_map(a, b):
    return tuple(S43.idx[tuple(A4[M4[a[i]][S43.vecs[x][i]]][b[i]] for i in range(3))] for x in range(64))


maps = {}
for a in product(range(4), repeat=3):
    for b in product(range(4), repeat=3):
        maps[(a, b)] = axis_map(a, b)
check("Theorem 3(d): the 4096 axis-wise maps x -> (a_i x_i + b_i) are distinct", len(set(maps.values())), 4096)
idem = [(a, b, f) for (a, b), f in maps.items() if all(f[f[x]] == f[x] for x in range(64))]
rank = [0] * 4
for a, b, f in idem:
    rank[sum(1 for t in a if t)] += 1
check("Theorem 3(d): 125 of them are idempotent, with ranks [64, 48, 12, 1]", (len(idem), rank), (125, [64, 48, 12, 1]))
E125 = frame_family(S43, S43.e)
IMG = {}
for a, b, f in idem:
    IMG[S43.image(f, S43.full)] = f
check("Theorem 3(d): their images are the 125 translates of coordinate subspaces of the standard frame, one each",
      (len(IMG), set(IMG) == set(E125)), (125, True))
check("Theorem 3(d): each of the 125 is the coordinate projection onto its image",
      all(IMG[F] == S43.proj(F, K) for F, (U, K) in E125.items()))
ITEMS = sorted(IMG.items())
check("Theorem 3(d): E_125 is compatible: condition (2) holds for all 125^2 ordered pairs",
      all(compatible(S43, x, y) for x in ITEMS for y in ITEMS))
cache = {}


def img(i, S):
    key = (i, S)
    if key not in cache:
        cache[key] = S43.image(ITEMS[i][1], S)
    return cache[key]


nonempty = wrong = emptyimg = 0
for j in range(125):
    for k in range(125):
        S1 = img(j, ITEMS[k][0])
        Fjk = ITEMS[j][0] & ITEMS[k][0]
        for i in range(125):
            S2 = img(i, S1)
            emptyimg += S2 == 0
            meet = ITEMS[i][0] & Fjk
            if meet:
                nonempty += 1
                wrong += S2 != meet
check("Theorem 3(b): all 125^3 words P_i o P_j o P_k on E_125: the 24389 = 29^3 with nonempty meet have image "
      "F_i cap F_j cap F_k, and no word has empty image", (nonempty, wrong, emptyimg), (24389, 0, 0))

# ================================================================== frames
FR43 = frames(S43)
check("Theorem 4, F_4^3: there are 1120 = |GL_3(4)|/(3^3 3!) = 181440/162 frames",
      (len(FR43), gl_order(4, 3), gl_order(4, 3) // (3 ** 3 * factorial(3))), (1120, 181440, 1120))
check("Theorem 4, F_4^3: different frames have different sets of coordinate hyperplanes",
      len({frozenset(U for U, S in c.items() if len(S) == 2) for g, c in FR43}), 1120)
for q, n in ((2, 2), (3, 2), (4, 2), (2, 3), (3, 3), (2, 4)):
    sp = space(q, n)
    check(f"Theorem 4, F_{q}^{n}: there are |GL_{n}({q})|/(({q}-1)^{n} {n}!) = {gl_order(q, n) // ((q - 1) ** n * factorial(n))} frames",
          len(frames(sp)), gl_order(q, n) // ((q - 1) ** n * factorial(n)))

# ================================================================== Theorem 1 through one point
for q in (2, 3, 4):
    sp = space(q, 3)
    e1, e2, e3 = sp.e
    X1, X2 = sp.span([e1]), sp.span([e1, e2])
    P1, P2 = sp.proj(X1, sp.span([e2, e3])), sp.proj(X2, sp.span([sp.vadd[e1][e3]]))
    P12 = [P1[P2[x]] for x in range(sp.N)]
    P21 = [P2[P1[x]] for x in range(sp.N)]
    check(f"Theorem 1, F_{q}^3: the projections onto Ke_1 along <e_2, e_3> and onto <e_1, e_2> along "
          f"K(e_1 + e_3) are compatible and do not commute", (compatible(sp, (X1, P1), (X2, P2)), P12 != P21), (True, True))
SYSTEMS_F23 = []
for q in (2, 3, 4):
    sp = space(q, 3)
    fr = frames(sp)
    member = {}
    for t, (g, c) in enumerate(fr):
        for U in c:
            member[U] = member.get(U, 0) | (1 << t)
    items = [(U, sp.proj(U, K)) for U in sp.subspaces if sp.dim[U] in (1, 2) for K in sp.complements(U)]
    adj = compat_graph(sp, items)
    best, maxi, cnt, allc = cliques(adj, range(len(items)), all_maximal=True)
    adapted = per1 = per2 = 0
    for c in allc:
        m = (1 << len(fr)) - 1
        for v in c:
            m &= member[items[v][0]]
        adapted += m != 0
        per1 = max(per1, sum(1 for v in c if sp.dim[items[v][0]] == 1))
        per2 = max(per2, sum(1 for v in c if sp.dim[items[v][0]] == 2))
    if q == 2:
        SYSTEMS_F23 = [{items[v][0] for v in c} for c in allc]
    expect = {2: 364, 3: 8658, 4: 81760}[q]
    check(f"Theorem 1, F_{q}^3: all {expect} maximal compatible linear systems of lines and planes are "
          f"adapted to a frame, with at most 3 lines and 3 planes", (cnt, adapted, per1, per2), (expect, expect, 3, 3))
    std = set()
    for g, c in fr:
        std.add(frozenset((U, sp.proj(U, sp.coord(g, [i for i in range(3) if i not in S])))
                          for U, S in c.items() if 0 < len(S) < 3))
    found = {frozenset(items[v] for v in c) for c in maxi}
    check(f"Theorems 1 and 2, F_{q}^3: the largest systems have 6 proper members, and they are exactly the "
          f"{len(fr)} frames with their coordinate projections", (best, found == std, len(found)), (6, True, len(fr)))
    planes = [v for v in range(len(items)) if sp.dim[items[v][0]] == 2]
    bestp, maxp, _, _ = cliques(adj, planes)
    basis = all(sp.span([next(x for x in range(1, sp.N) if items[v][1][x] == 0) for v in c]) == sp.full
                for c in maxp)
    check(f"Theorem 1, F_{q}^3: at most 3 planes are compatible, and the kernel lines of 3 compatible planes span F_{q}^3",
          (bestp, basis), (3, True))

# Theorem 2 for every set of proper nonzero subspaces of F_2^3
sp = space(2, 3)
prop_ = [U for U in sp.subspaces if sp.dim[U] in (1, 2)]
pos = {U: i for i, U in enumerate(prop_)}


def downset(sets):
    out = set()
    for A in sets:
        m = sum(1 << pos[U] for U in A)
        t = m
        while True:
            out.add(t)
            if t == 0:
                break
            t = (t - 1) & m
    return out


by_idempotents = downset(SYSTEMS_F23)
by_frames = downset([[U for U in c if U in pos] for g, c in frames(sp)])
ALLSUB = sp.subspaces
IX = {U: i for i, U in enumerate(ALLSUB)}
CAP = [[IX[U & W] for W in ALLSUB] for U in ALLSUB]
SUM = [[IX[next(Z for Z in ALLSUB if Z & (U | W) == U | W)] for W in ALLSUB] for U in ALLSUB]
closure_cache = {}


def generates_distributive(m):
    L = {IX[U] for i, U in enumerate(prop_) if (m >> i) & 1}
    while True:
        new = {t[a][b] for a in L for b in L for t in (CAP, SUM)} - L
        if not new:
            break
        L |= new
    key = frozenset(L)
    if key not in closure_cache:
        closure_cache[key] = all(CAP[x][SUM[y][z]] == SUM[CAP[x][y]][CAP[x][z]] for x in L for y in L for z in L)
    return closure_cache[key]


by_lattice = {m for m in range(1 << len(prop_)) if generates_distributive(m)}
check("Theorem 2, F_2^3: of the 2^14 sets of proper nonzero subspaces the same 904 admit compatible "
      "idempotents, lie in one frame, and generate a distributive lattice",
      (len(prop_), len(by_frames), by_idempotents == by_frames, by_lattice == by_frames), (14, 904, True, True))

# ================================================================== maximum families
for q, n in ((2, 2), (3, 2), (4, 2), (2, 3)):
    sp = space(q, n)
    every = [(F, sp.proj(F, K), U) for F, U in sp.flats() for K in sp.complements(U)]
    ends = [t for t in every if sp.dim[t[2]] in (0, n)]
    core = [t[:2] for t in every if sp.dim[t[2]] not in (0, n)]
    check(f"Theorem 4, F_{q}^{n}: the {q ** n} points and V have one idempotent each and are compatible with everything",
          (len(ends), all(compatible(sp, u[:2], v[:2]) for u in ends for v in every)), (q ** n + 1, True))
    best, maxi, _, _ = cliques(compat_graph(sp, core), range(len(core)))
    fams = set()
    for g, c in frames(sp):
        fams.add(frozenset((F, sp.proj(F, K)) for F, (U, K) in frame_family(sp, g).items()
                           if sp.dim[U] not in (0, n)))
    found = {frozenset(core[v] for v in c) for c in maxi}
    nfr = gl_order(q, n) // ((q - 1) ** n * factorial(n))
    check(f"Theorem 4, F_{q}^{n}: the largest compatible families have (q+1)^n = {(q + 1) ** n} members, and "
          f"the {nfr} of them are the frame families with coordinate projections",
          (best + q ** n + 1, found == fams, len(found)), ((q + 1) ** n, True, nfr))

# ================================================================== single dimensions


def single_dim(q, n, r):
    sp = space(q, n)
    its = [(F, sp.proj(F, K)) for F, U in sp.flats() if sp.dim[U] == r for K in sp.complements(U)]
    best, maxi, _, _ = cliques(compat_graph(sp, its), range(len(its)))
    frs = set()
    for g, c in frames(sp):
        frs.add(frozenset((F, sp.proj(F, K)) for F, (U, K) in frame_family(sp, g).items() if sp.dim[U] == r))
    found = [frozenset(its[v] for v in c) for c in maxi]
    return best, len(found), sum(1 for f in found if f in frs)


for q in (2, 3, 4):
    nfr = gl_order(q, 2) // ((q - 1) ** 2 * 2)
    check(f"Theorem 4, F_{q}^2, r = 1: at most {2 * q} lines; the {nfr} largest line families are the frame families",
          single_dim(q, 2, 1), (2 * q, nfr, nfr))
check("Theorem 4, F_2^3, r = 1: at most 12 lines; 280 largest line families, only 28 of them from frames",
      single_dim(2, 3, 1), (12, 280, 28))
check("Theorem 4, F_2^3, r = 2: at most 6 planes; the 28 largest plane families are the frame families",
      single_dim(2, 3, 2), (6, 28, 28))
check("Theorem 4, F_3^3, r = 2: at most 9 planes; the 234 largest plane families are the frame families",
      single_dim(3, 3, 2), (9, 234, 234))


def twisted(q, n):
    """Example 1: vertical lines over the layer x_n = 0, and in layer c the lines of the frame
    (e_1, ..., e_{n-1}) if c = 0 and (e_1, e_1 + e_2, e_3, ..., e_{n-1}) otherwise."""
    sp = space(q, n)
    e = sp.e
    H = sp.span(e[:n - 1])
    twist = [e[0], sp.vadd[e[0]][e[1]]] + e[2:n - 1]
    fam = {}

    def add(x, d, K):
        F = sp.translate(sp.span([d]), x)
        P = sp.proj(F, K)
        assert fam.get(F, P) == P
        fam[F] = P

    for x in range(sp.N):
        layer = sp.vecs[x][n - 1]
        if layer == 0:
            add(x, e[n - 1], H)
        f = e[:n - 1] if layer == 0 else twist
        for i in range(n - 1):
            add(x, f[i], sp.span([f[k] for k in range(n - 1) if k != i] + [e[n - 1]]))
    its = list(fam.items())
    ok = all(compatible(sp, a, b) for a in its for b in its)
    dirs = {sp.direction(F) for F, P in its}
    return ok, len(its), len(dirs)


for q, n in ((2, 3), (3, 3), (4, 3), (2, 4), (3, 4)):
    check(f"Example 1, F_{q}^{n}: n q^(n-1) = {n * q ** (n - 1)} pairwise compatible lines in {n + 1} directions, "
          f"so in no frame family", twisted(q, n), (True, n * q ** (n - 1), n + 1))

for q in (2, 3, 4):
    sp = space(q, 2)
    e1, e2 = sp.e
    tri = [sp.span([e1]), sp.span([e2]), sp.translate(sp.span([sp.vadd[e1][e2]]), e1)]
    pts = {(tri[i] & tri[j]) for i in range(3) for j in range(i + 1, 3)}
    local = all(sum(1 for F in tri if (F >> x) & 1) <= 2 for x in range(sp.N)) and \
        all(p.bit_count() == 1 for p in pts) and len(pts) == 3
    choices = [[(F, sp.proj(F, K)) for K in sp.complements(sp.direction(F))] for F in tri]
    some = any(all(compatible(sp, c[i], c[j]) for i in range(3) for j in range(3)) for c in product(*choices))
    check(f"Example 2, F_{q}^2: three lines meeting pairwise in 3 points are locally a frame but carry no "
          f"compatible idempotents", (local, some), (True, False))

# ================================================================== Theorem 5: rigidity around B


def adjoinable(sp):
    n = sp.n
    B = []
    for k in range(n + 1):
        for S in combinations(range(n), k):
            U = sp.coord(sp.e, S)
            B.append((U, sp.proj(U, sp.coord(sp.e, [i for i in range(n) if i not in S]))))
    out = {}
    for F, U in sp.flats():
        good = [K for K in sp.complements(U) if all(compatible(sp, (F, sp.proj(F, K)), b) for b in B)]
        if good:
            out[F] = good
    return B, out


for q, n in ((4, 3), (3, 3), (2, 4), (4, 2)):
    sp = space(q, n)
    B, adj_ = adjoinable(sp)
    E = frame_family(sp, sp.e)
    check(f"Theorem 5(b), F_{q}^{n}: the flats that can be added to B are exactly the {(q + 1) ** n} "
          f"translates of coordinate subspaces, each with exactly one idempotent, the coordinate projection",
          (set(adj_) == set(E), all(len(v) == 1 and v[0] == E[F][1] for F, v in adj_.items())), (True, True))
    hyps = [b for b in B if sp.dim[b[0]] == n - 1]
    obl = [F for F, U in sp.flats() if F not in E]
    excl = all(any(F & H and sp.image(PH, F) != F & H for H, PH in hyps) for F in obl)
    check(f"Theorem 5(c), F_{q}^{n}: each of the {len(obl)} oblique flats A has a coordinate hyperplane H with "
          f"pi_H(A) != A cap H, whatever its idempotent", excl)
    axes = [sp.span([sp.e[i]]) for i in range(n)]
    pis = [sp.proj(axes[i], sp.span([sp.e[j] for j in range(n) if j != i])) for i in range(n)]
    sat = {F for F, U in sp.flats() if all(sp.image(pis[i], F) == F & axes[i] for i in range(n))}
    check(f"Theorem 5(a), F_{q}^{n}: the flats A with pi_i(A) = A cap axis_i for all i are the {2 ** n} "
          f"members of B", sat == {b[0] for b in B})
    if (q, n) == (4, 3):
        A = S43.translate(S43.span([S43.e[0]]), S43.idx[(0, 1, 0)])
        check("Theorem 5(b), F_4^3: exactly 117 flats outside B_8 can be added, among them (0,1,0) + axis_1",
              (len(adj_) - 8, A in adj_), (117, True))
        strict = [F for F in adj_ if F not in {b[0] for b in B} and all(F & b[0] for b in B)]
        check("Theorem 5, F_4^3: if also empty intersections must be images, no flat outside B_8 can be added", strict, [])
sp = space(3, 1)
pi1 = sp.proj(sp.full, 1)
check("Theorem 5(a) needs n >= 2: in F_3^1 all 4 flats satisfy pi_1(A) = A cap axis_1, and B has 2 members",
      (sum(1 for F, U in sp.flats() if sp.image(pi1, F) == F & sp.full), len(adjoinable(sp)[0])), (4, 2))

# ================================================================== Lemma 4 on small lattices


def demorgan_vs_anti(elems, leq):
    k = len(elems)
    R = range(k)
    meet = [[max((z for z in R if leq[z][x] and leq[z][y]), key=lambda z: sum(leq[w][z] for w in R))
             for y in R] for x in R]
    join = [[min((z for z in R if leq[x][z] and leq[y][z]), key=lambda z: sum(leq[w][z] for w in R))
             for y in R] for x in R]
    dm, anti = set(), set()
    for f in product(R, repeat=k):
        if all(f[meet[f[x]][f[y]]] == join[x][y] for x in R for y in R):
            dm.add(f)
        if all(f[f[x]] == x for x in R) and all(leq[x][y] == leq[f[y]][f[x]] for x in R for y in R):
            anti.add(f)
    return dm == anti, len(anti)


def sub_lattice_order(q):
    sp = space(q, 2)
    S = sp.subspaces
    return S, [[(a & b) == a for b in S] for a in S]


for name, (elems, leq), expect in (
        ("Sub(F_2^2)", sub_lattice_order(2), 4),
        ("Sub(F_3^2)", sub_lattice_order(3), 10),
        ("the four-element Boolean lattice", (list(range(4)), [[(a & b) == a for b in range(4)] for a in range(4)]), 2),
        ("the pentagon N_5", (list(range(5)),
                              [[(a, b) in {(0, 0), (0, 1), (0, 2), (0, 3), (0, 4), (1, 1), (1, 2), (1, 4), (2, 2),
                                           (2, 4), (3, 3), (3, 4), (4, 4)} for b in range(5)] for a in range(5)]), 1)):
    check(f"Lemma 4, {name}: among all self-maps, those with not(not P and not Q) = P or Q are exactly the "
          f"{expect} involutive anti-automorphisms", demorgan_vs_anti(elems, leq), (True, expect))

# ================================================================== polarities


def proj_points(F, n):
    return [v for v in product(range(F.q), repeat=n) if [a for a in v if a][:1] == [1]]


def normalize(F, v):
    lead = next(a for a in v if a)
    inv = F.mul[lead].index(1)
    return tuple(F.mul[inv][a] for a in v)


def polarity_search(q, n, boundary):
    """all maps phi from points to hyperplanes (indexed by normal vectors) of PG(n-1, q) with
    p in phi(p') <=> p' in phi(p); with boundary, phi(e_i) = {x_i = 0}.  The last value returned
    says that every solution satisfies this condition on all pairs and is a bijection."""
    F = field(q)
    P = proj_points(F, n)
    N = len(P)
    idx = {p: i for i, p in enumerate(P)}
    inc = []
    for p in P:
        row = []
        for h in P:
            s = 0
            for a, b in zip(p, h):
                s = F.add[s][F.mul[a][b]]
            row.append(s == 0)
        inc.append(row)
    through = [sum(1 << h for h in range(N) if inc[m][h]) for m in range(N)]
    ALL = (1 << N) - 1
    dom = [ALL] * N
    if boundary:
        for i in range(n):
            e = idx[tuple(int(j == i) for j in range(n))]
            dom[e] = 1 << e
    phi = [None] * N
    sols = []

    def rec(dom):
        free = [p for p in range(N) if phi[p] is None]
        if not free:
            sols.append(tuple(phi))
            return
        p = min(free, key=lambda t: dom[t].bit_count())
        d = dom[p]
        while d:
            h = (d & -d).bit_length() - 1
            d &= d - 1
            nd = list(dom)
            nd[p] = 1 << h
            ok = True
            for t in free:
                if t != p:
                    nd[t] &= through[p] if inc[t][h] else ALL ^ through[p]
                    if nd[t] == 0:
                        ok = False
                        break
            if ok:
                phi[p] = h
                rec(nd)
                phi[p] = None

    rec(dom)
    valid = all(len(set(s)) == N and all(inc[a][s[b]] == inc[b][s[a]] for a in range(N) for b in range(N))
                for s in sols)
    return F, P, idx, inc, sols, valid


def form_maps(F, P, idx, n):
    """maps point x -> hyperplane {y : sum h_i sigma(x_i) y_i = 0}, h_1 = 1, sigma^2 = id,
    h_i in the fixed field of sigma; returns {map: parameters}"""
    q = F.q
    out = {}
    for sg in F.automorphisms():
        if any(sg[sg[t]] != t for t in range(q)):
            continue
        fixed = [t for t in range(1, q) if sg[t] == t]
        for hr in product(fixed, repeat=n - 1):
            h = (1,) + hr
            m = tuple(idx[normalize(F, tuple(F.mul[h[i]][sg[x[i]]] for i in range(n)))] for x in P)
            out.setdefault(m, []).append((sg, h))
    return out


for n, qs in ((3, (2, 3, 4, 5, 7, 8, 9)), (4, (2, 3, 4))):
    for q in qs:
        F, P, idx, inc, sols, valid = polarity_search(q, n, True)
        forms = form_maps(F, P, idx, n)
        q0 = {4: 2, 9: 3}.get(q)
        pred = (q - 1) ** (n - 1) + ((q0 - 1) ** (n - 1) if q0 else 0)
        distinct = all(len(v) == 1 for v in forms.values())
        absolute = min(sum(1 for p in range(len(P)) if inc[p][s[p]]) for s in sols)
        check(f"Theorem 6, n = {n}, q = {q}: the number of maps from points to hyperplanes with property (5) that extend "
              f"the coordinate negation is {pred}; they are given by the diagonal forms and have absolute points",
              (valid, len(sols), set(sols) == set(forms), distinct, absolute >= 1), (True, pred, True, True, True))

# F_4^3 in detail, inside the lattice of 44 subspaces
F, P, idx, inc, sols, valid = polarity_search(4, 3, True)
forms = form_maps(F, P, idx, 3)
sp = S43
pmask = [sp.span([sp.idx[p]]) for p in P]
hmask = []
for h in P:
    m = 0
    for y in range(sp.N):
        s = 0
        for a, b in zip(h, sp.vecs[y]):
            s = F.add[s][F.mul[a][b]]
        m |= (s == 0) << y
    hmask.append(m)
orth = herm = 0
for s in sols:
    (sg, h), = forms[s]
    ab = [p for p in range(len(P)) if inc[p][s[p]]]
    line = any(all(inc[p][L] for p in ab) for L in range(len(P)))
    if sg[2] == 2:
        orth += len(ab) == 5 and line
    else:
        herm += len(ab) == 9 and not line
check("Theorem 6, F_4^3: 9 of the 10 are orthogonal with 5 collinear absolute points, 1 is Hermitian with 9 "
      "absolute points not on a line", (orth, herm), (9, 1))
subs = sp.subspaces
JOIN = {}
for U in subs:
    for W in subs:
        JOIN[U, W] = next(Z for Z in subs if Z & (U | W) == U | W)
coord_neg = {sp.coord(sp.e, S): sp.coord(sp.e, [i for i in range(3) if i not in S])
             for k in range(4) for S in combinations(range(3), k)}
good = 0
NEG10 = []
for s in sols:
    neg = {1: sp.full, sp.full: 1}
    for p in range(len(P)):
        neg[pmask[p]] = hmask[s[p]]
        neg[hmask[s[p]]] = pmask[p]
    NEG10.append(neg)
    good += len(neg) == 44 and all(neg[neg[U] & neg[W]] == JOIN[U, W] for U in subs for W in subs) and \
        all(neg[U] == W for U, W in coord_neg.items())
check("Theorem 6, F_4^3: each of the 10 maps satisfies not(not U cap not W) = U + W for all 44^2 pairs and "
      "sends U_S to U_{S^c}", good, 10)

for q, expect in ((2, 28), (3, 234), (4, 1288)):
    F, P, idx, inc, sols, valid = polarity_search(q, 3, False)
    counts = {}
    for s in sols:
        a = sum(1 for p in range(len(P)) if inc[p][s[p]])
        counts[a] = counts.get(a, 0) + 1
    odd = all(a % 2 == 1 for a in counts)
    if q % 2 == 0:
        check(f"Proposition 1, PG(2,{q}): {expect} polarities in all, each with an odd number of absolute points",
              (valid, len(sols), odd), (True, expect, True))
    else:
        check(f"PG(2,{q}): {expect} polarities in all, each with absolute points",
              (valid, len(sols), min(counts) >= 1), (True, expect, True))
    if q == 4:
        check("PG(2,4): 1008 polarities have 5 absolute points and 280 have 9", sorted(counts.items()),
              [(5, 1008), (9, 280)])


# Lemma 5: a map phi from points to hyperplanes with property (5) gives the negation U -> intersection of phi(p), p in U
for q, n, boundary, expect in ((2, 3, False, 28), (3, 3, False, 234), (2, 4, True, 1), (3, 4, True, 8)):
    sp = space(q, n)
    F, P, idx, inc, sols, valid = polarity_search(q, n, boundary)
    pm = [sp.span([sp.idx[p]]) for p in P]
    hm = []
    for h in range(len(P)):
        m = 1
        for p in range(len(P)):
            if inc[p][h]:
                m |= pm[p]
        hm.append(m)
    S_ = sp.subspaces
    inside = [[p for p in range(len(P)) if pm[p] & U == pm[p]] for U in S_]
    good = 0
    for s in sols:
        neg = {}
        for U, pts in zip(S_, inside):
            m = sp.full
            for p in pts:
                m &= hm[s[p]]
            neg[U] = m
        good += all(neg[neg[U]] == U and sp.dim[neg[U]] == n - sp.dim[U] for U in S_) and \
            all(neg[neg[U] & neg[W]] & (U | W) == U | W and
                sp.dim[neg[neg[U] & neg[W]]] == sp.dim[U] + sp.dim[W] - sp.dim[U & W] for U in S_ for W in S_)
    kind = " that extends the coordinate negation" if boundary else ""
    check(f"Lemma 5, F_{q}^{n}: every map from points to hyperplanes with property (5){kind}, {expect} in number, gives a "
          f"De Morgan negation of the lattice of {len(S_)} subspaces", (valid, len(sols), good), (True, expect, expect))


def det3(F, m):
    A, M = F.add, F.mul
    t = lambda a, b, c: M[M[a][b]][c]
    (a, b, c), (d, e, f), (g, h, i) = m
    plus = minus = 0
    for term in (t(a, e, i), t(b, f, g), t(c, d, h)):
        plus = A[plus][term]
    for term in (t(c, e, g), t(b, d, i), t(a, f, h)):
        minus = A[minus][term]
    return A[plus][F.neg[minus]]


for q, expect in ((2, 28), (3, 468), (4, 3024)):
    F = field(q)
    nsym = sum(1 for a, b, c, d, e, f in product(range(q), repeat=6) if det3(F, [[a, b, c], [b, d, e], [c, e, f]]))
    check(f"GF({q}) has {expect} = q^2 (q-1) (q^3-1) nonsingular symmetric 3 x 3 matrices", (nsym, q * q * (q - 1) * (q ** 3 - 1)),
          (expect, expect))
F = field(4)
sq = lambda x: F.mul[x][x]
nher = sum(1 for a, d, f in product((0, 1), repeat=3) for b, c, e in product(range(4), repeat=3)
           if det3(F, [[a, b, c], [sq(b), d, e], [sq(c), sq(e), f]]))
check("GF(4) has 280 nonsingular Hermitian 3 x 3 matrices, and 3024/3 + 280 = 1288", (nher, 3024 // 3 + nher), (280, 1288))

# n = 2


def involutions(items):
    if not items:
        yield {}
        return
    a, rest = items[0], items[1:]
    for f in involutions(rest):
        g = dict(f)
        g[a] = a
        yield g
    for i, b in enumerate(rest):
        for f in involutions(rest[:i] + rest[i + 1:]):
            g = dict(f)
            g[a], g[b] = b, a
            yield g


for q in (2, 3, 4, 5, 7, 8, 9):
    F = field(q)
    P = proj_points(F, 2)
    idx = {p: i for i, p in enumerate(P)}
    e1, e2 = idx[(1, 0)], idx[(0, 1)]
    others = [i for i in range(len(P)) if i not in (e1, e2)]
    # lattice: 0 -> 'b', points 0..q, V -> 't'
    elems = ['b'] + list(range(len(P))) + ['t']
    def meet(x, y):
        if x == 't':
            return y
        if y == 't':
            return x
        if x == 'b' or y == 'b' or x != y:
            return 'b'
        return x
    def join(x, y):
        if x == 'b':
            return y
        if y == 'b':
            return x
        if x == 't' or y == 't' or x != y:
            return 't'
        return x
    count = ok = 0
    negs = set()
    for f in involutions(others):
        neg = dict(f)
        neg[e1], neg[e2], neg['b'], neg['t'] = e2, e1, 't', 'b'
        count += 1
        ok += all(neg[meet(neg[x], neg[y])] == join(x, y) for x in elems for y in elems)
        negs.add(tuple(neg[i] for i in range(len(P))))
    fm = form_maps(F, P, idx, 2)
    # for n = 2 the form sends a point to the hyperplane = point with that normal vector; as a
    # point map, normal (a, b) is the point (-b, a)
    as_points = set()
    for m in fm:
        as_points.add(tuple(idx[normalize(F, (F.neg[P[h][1]], P[h][0]))] for h in m))
    q0 = {4: 2, 9: 3}.get(q)
    formula = (q - 1) + ((q0 - 1) if q0 else 0)
    inv = [1, 1]
    for m in range(2, q):
        inv.append(inv[m - 1] + (m - 1) * inv[m - 2])
    check(f"Theorem 6(e), n = 2, q = {q}: I({q - 1}) = {inv[q - 1]} De Morgan negations of Sub(F_{q}^2) extend "
          f"the coordinate one, against {formula} from diagonal forms, all of them among the former",
          (count, ok, len(as_points), as_points <= negs, count == len(as_points)),
          (inv[q - 1], inv[q - 1], formula, True, q <= 4))

# ================================================================== Theorem 7
sp = S43
r = {U: tuple(x if (U >> x) & 1 else 0 for x in range(64)) for U in sp.subspaces}
check("Theorem 7(a): r_U o r_W = r_{U cap W} and im r_U = U for all 44^2 pairs of subspaces of F_4^3",
      all(tuple(r[U][r[W][x]] for x in range(64)) == r[U & W] for U in subs for W in subs) and
      all(sp.image(r[U], sp.full) == U for U in subs))
check("Theorem 7(a): r_U is affine only for U = 0 and U = V",
      [U for U in subs if is_affine(sp, r[U])], [1, sp.full])
check("Theorem 7(a): with each of the 10 negations, im(r_U o r_W) = U cap W and not(not U cap not W) = U + W "
      "on all 44^2 pairs", all(sp.image(r[U], sp.image(r[W], sp.full)) == U & W and neg[neg[U] & neg[W]] == JOIN[U, W]
                              for neg in NEG10 for U in subs for W in subs))
for q, n in ((4, 3), (3, 3), (2, 4)):
    sp = space(q, n)
    lines = [U for U in sp.subspaces if sp.dim[U] == 1]
    hyps = [U for U in sp.subspaces if sp.dim[U] == n - 1]
    res = set()
    for l in lines:
        away = [W for W in hyps if l & W != l]
        for K in sp.complements(l):
            Pl = sp.proj(l, K)
            res.add((len(away), tuple(W for W in away if sp.image(Pl, W) == 1) == (K,)))
    check(f"Theorem 7(b), F_{q}^{n}: for every line l and idempotent P_l, of the {q ** (n - 1)} hyperplanes W "
          f"not containing l only W = ker P_l has P_l(W) = l cap W", res, {(q ** (n - 1), True)})
sp = S43
check("Theorem 7(c), F_4^3: the lattice of flats with the empty set has 64 atoms and 84 coatoms",
      (sum(1 for F_, U in FL43 if sp.dim[U] == 0), sum(1 for F_, U in FL43 if sp.dim[U] == 2)), (64, 84))
for q, n in ((2, 2), (3, 2), (2, 3), (3, 3), (4, 3), (2, 4)):
    sp = space(q, n)
    atoms = q ** n
    coatoms = sum(1 for F_, U in sp.flats() if sp.dim[U] == n - 1)
    par = any(F_ != G and F_ & G == 0 for F_, U in sp.flats() for G, W in sp.flats() if U == W and sp.dim[U] == n - 1)
    check(f"Theorem 7(c), F_{q}^{n}: {atoms} atoms against {coatoms} = q (q^n - 1)/(q - 1) coatoms, and two "
          f"parallel hyperplanes have empty meet", (coatoms, par), (q * (q ** n - 1) // (q - 1), True))
for q, n in ((2, 2), (3, 2), (4, 2), (2, 3), (4, 3)):
    sp = space(q, n)
    through = [[F_ for F_, U in sp.flats() if (F_ >> x) & 1] for x in range(sp.N)]
    allowed_empty = True
    for L, U in sp.flats():
        if sp.dim[U] != 1:
            continue
        for x in range(sp.N):
            if (L >> x) & 1:
                continue
            allowed = L
            for G in through[x]:
                if G & L:
                    allowed &= G & L
            allowed_empty &= allowed == 0
    check(f"Theorem 7(d), F_{q}^{n}: for every line F and point x not on F no value of P_F(x) is compatible "
          f"with P_F(G) = F cap G for all flats G through x meeting F", allowed_empty)

# ================================================================== Proposition 2: longer words


def some_word_gives(sp, P, Q, meet):
    """is there a nonempty word in P and Q whose image is meet?  All products are generated."""
    seen, frontier = {P, Q}, [P, Q]
    while frontier:
        new = []
        for f in frontier:
            if sp.image(f, sp.full) == meet:
                return True
            for g in (P, Q):
                h = tuple(g[y] for y in f)
                if h not in seen:
                    seen.add(h)
                    new.append(h)
        frontier = new
    return False


def choices_with_words(sp, subs):
    """number of ways to choose idempotents onto the flats subs so that every two that meet have a
    word for their intersection"""
    ch = [[sp.proj(F, K) for K in sp.complements(sp.direction(F))] for F in subs]
    ok = {}
    for i in range(len(subs)):
        for j in range(i):
            meet = subs[i] & subs[j]
            for a, P in enumerate(ch[i]):
                for b, Q in enumerate(ch[j]):
                    ok[i, a, j, b] = meet == 0 or some_word_gives(sp, P, Q, meet)

    def rec(i, sel):
        if i == len(subs):
            return 1
        return sum(rec(i + 1, sel + [a]) for a in range(len(ch[i])) if all(ok[i, a, j, sel[j]] for j in range(i)))

    return rec(0, [])


for q, n in ((3, 2), (4, 2), (5, 2), (4, 3)):
    sp = space(q, n)
    T = sp.span(sp.e[:2])
    four = [U for U in sp.subspaces if sp.dim[U] == 1 and U & T == U][:4]
    check(f"Proposition 2(a), F_{q}^{n}: for four lines of a plane, none of the {q ** (n - 1)}^4 choices of "
          f"idempotents gives a word with image 0 for every two", choices_with_words(sp, four), 0)
for n, lines_count, all_count in ((2, 2, 2), (3, 8, 0), (4, 0, None)):
    sp = space(2, n)
    lines = [U for U in sp.subspaces if sp.dim[U] == 1]
    check(f"Proposition 2(b), F_2^{n}: {lines_count} choices of idempotents onto the {len(lines)} lines give a "
          f"word with image 0 for every two lines", choices_with_words(sp, lines), lines_count)
    if all_count is not None:
        proper = [U for U in sp.subspaces if 0 < sp.dim[U] < n]
        check(f"Proposition 2(c), F_2^{n}: {all_count} choices of idempotents onto the {len(proper)} proper nonzero "
              f"subspaces give a word for every intersection", choices_with_words(sp, proper), all_count)

sp = space(2, 2)
check("Proposition 2(c), F_2^2: 2 choices of idempotents onto the 6 flats of dimension 1 give a word for every "
      "nonempty intersection", choices_with_words(sp, [F for F, U in sp.flats() if sp.dim[U] == 1]), 2)

print(f"{CHECKS} checks, {FAILS} failures")
sys.exit(1 if FAILS else 0)
