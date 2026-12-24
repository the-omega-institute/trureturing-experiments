"""Finite replay for probes-forcing-the-f4-affine-monoid.md.

X = {0, 1, 2, 3} (or {0, ..., q-1}).  A map of one axis is a tuple f with f[z] the image of z.  An
axis-wise map of X^n is a tuple of n such maps.  A set M of axis-wise maps is closed if it contains
every composite of two of its elements.  A pair of cells (x, y) reads M if H -> (H(x), H(y)) is a
bijection from M onto X^n x X^n.  On three axes a cell is coded x1 + 4 x2 + 16 x3 in {0, ..., 63}.
C is the set of constant maps of one axis, A_4 + C the union of C with the alternating group.  M_4096 is
the set of maps x_i -> a_i x_i + b_i over the field with four elements, on three axes.

Words used in the output: a star pair is a pair (0, y) such that y differs from the cell 0 on every
axis.  An impostor is a closed set that is read by some of the pairs in question and is not (A_4 + C)^n.

  Part 1   one axis: all closed sets read by one pair, the forcing pair sets of Theorem 8
  Part 2   every pair on one axis: Theorem 2, sharply 2-transitive groups, near-fields, s(q) (Theorem 3)
  Part 3   the book's family M_4096 and Corollary 4
  Part 4   the Z/4 family (Proposition 9)
  Part 5   the equal-fibre maps and the sets M^(tau) (Theorem 11)
  Part 6   pairs through one cell, the 30 pairs, no four pairs suffice (Theorem 5, Corollaries 7 and 13)
  Part 7   exhaustive searches on two axes (Theorems 1 and 5 and Corollary 7 for small cases, Section 11)
  Part 8   the forcing criterion on two and three axes and the least numbers (Theorem 12, Corollary 13,
           Lemma 22)

The searches in Parts 7 and 8 and the one-axis searches of Parts 1 and 2 are exhaustive: they add every
composite of chosen elements, reject a choice as soon as two elements give the same values at a given
pair, and branch over every map that is still possible.  Standard library only, no input, nothing
random.

Run:
    python3 experiments/quantum-geometry/ch38-structure-theorems/probes-forcing-the-f4-affine-monoid.py
"""

import itertools
import math
import sys
from collections import Counter
from fractions import Fraction
from operator import add

FAILURES = 0
CHECKS = 0


def check(label, got, expected):
    global FAILURES, CHECKS
    CHECKS += 1
    if got == expected:
        print("ok   " + label, flush=True)
    else:
        FAILURES += 1
        g, e = repr(got), repr(expected)
        print("FAIL %s: got %s, expected %s" % (label, g[:300], e[:300]), flush=True)


# ---------------------------------------------------------------------------
# One-axis maps as integer codes, and the exhaustive search for closed sets
# ---------------------------------------------------------------------------

class Axis:
    """All self-maps of {0, ..., q-1}, coded by their position in itertools.product order."""

    def __init__(self, q):
        self.q = q
        self.maps = list(itertools.product(range(q), repeat=q))
        self.index = {f: i for i, f in enumerate(self.maps)}
        self.id = self.index[tuple(range(q))]
        self.const = [self.index[(c,) * q] for c in range(q)]
        m, ix = self.maps, self.index
        if q <= 4:
            table = [[ix[tuple(f[z] for z in g)] for g in m] for f in m]
            self.comp = lambda a, b: table[a][b]
        else:
            memo = {}

            def comp(a, b):
                r = memo.get((a, b))
                if r is None:
                    f, g = m[a], m[b]
                    r = ix[tuple(f[z] for z in g)]
                    memo[(a, b)] = r
                return r
            self.comp = comp


def enum_closed(ax, n, probes, need=()):
    """All closed sets of axis-wise maps of X^n (codes) read by every pair in probes.

    probes[0] must be all-different.  need lists elements imposed in advance."""
    q, maps, comp = ax.q, ax.maps, ax.comp
    x0, y0 = probes[0]
    assert all(a != b for a, b in zip(x0, y0))
    Q2 = q * q
    W = [Q2 ** i for i in range(n)]
    PV = [[[(maps[f][x[i]] * q + maps[f][y[i]]) * W[i] for f in range(len(maps))] for i in range(n)]
          for (x, y) in probes]
    CAND = [[[] for _ in range(Q2)] for _ in range(n)]
    for i in range(n):
        for f in range(len(maps)):
            CAND[i][maps[f][x0[i]] * q + maps[f][y0[i]]].append(f)
    nslots = Q2 ** n
    P = len(probes)
    rng = range(n)

    def key(p, H):
        pv = PV[p]
        return sum(pv[i][H[i]] for i in rng)

    def push(rd, new):
        work = list(new)
        sig = rd[0]
        while work:
            H = work.pop()
            k0 = key(0, H)
            o = sig.get(k0)
            if o is not None:
                if o != H:
                    return False
                continue
            for p in range(1, P):
                k = key(p, H)
                o = rd[p].get(k)
                if o is not None and o != H:
                    return False
                rd[p][k] = H
            sig[k0] = H
            for G in list(sig.values()):
                work.append(tuple(comp(a, b) for a, b in zip(H, G)))
                if G != H:
                    work.append(tuple(comp(b, a) for a, b in zip(H, G)))
        return True

    def options(rd, s):
        out = []
        for H in itertools.product(*[CAND[i][(s // W[i]) % Q2] for i in rng]):
            for p in range(1, P):
                o = rd[p].get(key(p, H))
                if o is not None and o != H:
                    break
            else:
                out.append(H)
        return out

    sols = []

    def dfs(rd):
        sig = rd[0]
        if len(sig) == nslots:
            sols.append(frozenset(sig.values()))
            return
        best = None
        for s in range(nslots):
            if s in sig:
                continue
            o = options(rd, s)
            if best is None or len(o) < len(best):
                best = o
                if len(o) <= 1:
                    break
        for H in best:
            rd2 = [dict(r) for r in rd]
            if push(rd2, [H]):
                dfs(rd2)

    rd = [dict() for _ in probes]
    if push(rd, list(need)):
        dfs(rd)
    return sols


# ---------------------------------------------------------------------------
# Helpers for one axis (maps as tuples)
# ---------------------------------------------------------------------------

def comp1(f, g):
    return tuple(f[z] for z in g)


def is_closed1(M):
    return all(comp1(f, g) in M for f in M for g in M)


def reading_pairs(M, q):
    return frozenset(pr for pr in itertools.combinations(range(q), 2)
                     if len(M) == q * q == len({(f[pr[0]], f[pr[1]]) for f in M}))


def conj1(M, p):
    inv = [0] * len(p)
    for i, j in enumerate(p):
        inv[j] = i
    return frozenset(tuple(p[f[inv[z]]] for z in range(len(p))) for f in M)


def sign(p):
    return sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j]) % 2


def degrees(P):
    return Counter(v for e in P for v in e)


def has_star(P):
    return 3 in degrees(P).values()


def is_four_cycle(P):
    d = degrees(P)
    return len(P) == 4 and len(d) == 4 and all(v == 2 for v in d.values())


def has_paw(P):
    for tri in itertools.combinations(range(4), 3):
        if set(itertools.combinations(tri, 2)) <= P:
            d = next(z for z in range(4) if z not in tri)
            if any(tuple(sorted((c, d))) in P for c in tri):
                return True
    return False


X4 = range(4)
ID4 = (0, 1, 2, 3)
A4 = frozenset(p for p in itertools.permutations(X4) if sign(p) == 0)
CON4 = frozenset((c,) * 4 for c in X4)
A4C = A4 | CON4
S3C = frozenset(itertools.permutations(range(3))) | frozenset((c,) * 3 for c in range(3))
PAIRS4 = list(itertools.combinations(X4, 2))

# ---------------------------------------------------------------------------
# Part 1. One axis: closed sets read by a single pair
# ---------------------------------------------------------------------------
print("Part 1. one axis, closed sets read by one pair")

FAM = {}
for q, exp in ((2, (1, 1)), (3, (5, 10)), (4, (58, 255))):
    ax = Axis(q)
    base = [frozenset(ax.maps[H[0]] for H in S) for S in enum_closed(ax, 1, [((0,), (1,))])]
    fam = set()
    for M in base:
        for p in itertools.permutations(range(q)):
            fam.add(conj1(M, p))
    FAM[q] = fam
    check("q=%d: closed sets read by (0,1), and closed sets read by some pair" % q,
          (len(base), len(fam)), exp)
    check("q=%d: every set found is closed, has q^2 elements and is read by (0,1)" % q,
          all(is_closed1(M) and len(M) == q * q and (0, 1) in reading_pairs(M, q) for M in base), True)

full4 = [M for M in FAM[4] if len(reading_pairs(M, 4)) == 6]
full3 = [M for M in FAM[3] if len(reading_pairs(M, 3)) == 3]
check("q=4: the only closed set read by all 6 pairs is A_4 with the 4 constants", full4, [A4C])
check("q=3: the only closed set read by all 3 pairs is S_3 with the 3 constants", full3, [S3C])
dist = Counter(len(reading_pairs(M, 4)) for M in FAM[4])
check("q=4: number of sets read by exactly k pairs, k = 1, 2, 3, 4, 6", sorted(dist.items()),
      [(1, 192), (2, 45), (3, 8), (4, 9), (6, 1)])
by_reading = Counter(reading_pairs(M, 4) for M in FAM[4])
STARS4 = {frozenset(tuple(sorted((v, d))) for v in X4 if v != d) for d in X4}
TRIS4 = {frozenset(itertools.combinations(t, 2)) for t in itertools.combinations(X4, 3)}
check("q=4: the reading sets of size 3 are the 4 stars and the 4 triangles, each of exactly one closed set",
      {R: c for R, c in by_reading.items() if len(R) == 3}, {R: 1 for R in STARS4 | TRIS4})


def forcing_sets(fam, q, need_id):
    pairs = list(itertools.combinations(range(q), 2))
    target = A4C if q == 4 else S3C
    bad = [reading_pairs(M, q) for M in fam if M != target and (not need_id or tuple(range(q)) in M)]
    out = []
    for k in range(1, len(pairs) + 1):
        for P in itertools.combinations(pairs, k):
            if not any(set(P) <= r for r in bad):
                out.append(frozenset(P))
    return out


ALLP4 = [frozenset(P) for k in range(1, 7) for P in itertools.combinations(PAIRS4, k)]
F4 = forcing_sets(FAM[4], 4, False)
check("Theorem 8(b): P forces A_4 + C iff P contains a paw",
      sorted(map(sorted, F4)), sorted(sorted(P) for P in ALLP4 if has_paw(set(P))))
check("Theorem 8(b): P contains a paw iff |P| >= 5, or |P| = 4 and P is not a 4-cycle",
      all(has_paw(set(P)) == (len(P) >= 5 or (len(P) == 4 and not is_four_cycle(P))) for P in ALLP4), True)
minimal = [P for P in F4 if not any(Q < P for Q in F4)]
check("Theorem 8(b): the minimal forcing sets are 12 sets of 4 pairs", (len(minimal), {len(P) for P in minimal}),
      (12, {4}))
Fid = forcing_sets(FAM[4], 4, True)
check("Theorem 8(a): with the identity in M, P forces A_4 + C iff P contains a star",
      sorted(map(sorted, Fid)), sorted(sorted(P) for P in ALLP4 if has_star(P)))
F3 = forcing_sets(FAM[3], 3, False)
F3id = forcing_sets(FAM[3], 3, True)
check("Theorem 8, q=3: only all three pairs force; with the identity every set of two pairs forces",
      (sorted(map(sorted, F3)), sorted(len(P) for P in F3id)),
      ([[(0, 1), (0, 2), (1, 2)]], [2, 2, 2, 3]))

# witnesses, labels a, b, c, d = 0, 1, 2, 3
W_star = frozenset(f for f in itertools.product(X4, repeat=4) if f[0] == f[1] == f[2])
tri = set()
for p in itertools.permutations((0, 1, 2)):
    tri.add(p + (3,))
for y0 in (0, 1, 2):
    for gam in (0, 1, 2):
        tri.add(tuple(3 if z == y0 else gam for z in (0, 1, 2)) + (3,))
tri.add((3, 3, 3, 3))
W_tri = frozenset(tri)
Z4 = frozenset(tuple((a * x + b) % 4 for x in X4) for a in X4 for b in X4)
for name, M, R, hasid in (("star at d", W_star, {(0, 3), (1, 3), (2, 3)}, False),
                          ("triangle abc", W_tri, {(0, 1), (0, 2), (1, 2)}, True),
                          ("4-cycle a-b-c-d (Z/4)", Z4, {(0, 1), (1, 2), (2, 3), (0, 3)}, True)):
    check("witness %s: 16 maps, closed, read by exactly its pairs, identity %s" % (name, "in" if hasid else "not in"),
          (len(M), is_closed1(M), reading_pairs(M, 4), ID4 in M), (16, True, frozenset(R), hasid))
check("the triangle witness contains the transposition (a b), which is odd", (1, 0, 2, 3) in W_tri, True)
CYC = frozenset([(0, 1), (1, 2), (2, 3), (0, 3)])
D4 = frozenset(p for p in itertools.permutations(X4)
               if all(tuple(sorted((p[a], p[b]))) in CYC for a, b in CYC))
W_d4 = D4 | {(0, 0, 2, 2), (0, 2, 2, 0), (1, 1, 3, 3), (1, 3, 3, 1), (2, 0, 0, 2), (2, 2, 0, 0),
             (3, 1, 1, 3), (3, 3, 1, 1)}
W_diag = frozenset(f for f in itertools.product(X4, repeat=4) if f[0] == f[2] and f[1] == f[3])
check("q=4: the closed sets read by the 4-cycle 0-1-2-3 are Z/4, D_4 with 8 maps, and the maps constant on both diagonals",
      (len(D4), {M for M in FAM[4] if reading_pairs(M, 4) == CYC} == {Z4, frozenset(W_d4), W_diag}), (8, True))
W3 = frozenset(f for f in itertools.product(range(3), repeat=3) if f[0] == f[1])
W3b = frozenset(f for f in itertools.product(range(3), repeat=3) if f[2] == 2 and f[0] != f[1]) | \
    frozenset((c,) * 3 for c in range(3))
check("q=3 witnesses: {f(a)=f(b)} is read by {a,c},{b,c}; {f(2)=2, f(0)!=f(1)} + C contains id, read by {0,1}",
      (is_closed1(W3), reading_pairs(W3, 3), is_closed1(W3b), (0, 1, 2) in W3b, (0, 1) in reading_pairs(W3b, 3)),
      (True, frozenset({(0, 2), (1, 2)}), True, True, True))

# ---------------------------------------------------------------------------
# Part 2. Every pair on one axis
# ---------------------------------------------------------------------------
print("Part 2. one axis, every pair")

ALLPAIR_SETS = {}
for q, exp in ((2, 1), (3, 1), (4, 1), (5, 6)):
    ax = Axis(q)
    pr = [((a,), (b,)) for a, b in itertools.combinations(range(q), 2)]
    sols = [frozenset(ax.maps[H[0]] for H in S) for S in enum_closed(ax, 1, pr)]
    ALLPAIR_SETS[q] = sols
    check("Theorem 2, q=%d: number of closed sets read by every pair, no element imposed" % q, len(sols), exp)
ax6 = Axis(6)
pr6 = [((a,), (b,)) for a, b in itertools.combinations(range(6), 2)]
check("Theorem 2, q=6: no closed set is read by every pair (search seeded with id and constants, Lemma 16)",
      len(enum_closed(ax6, 1, pr6, [(ax6.id,)] + [(c,) for c in ax6.const])), 0)
del ax6


def s2t_groups(q):
    """All subgroups G of Sym(q) with exactly one element for each ordered pair (g(0), g(1)), u != v."""
    X = range(q)
    ident = tuple(X)
    byslot = {}
    for p in itertools.permutations(X):
        byslot.setdefault((p[0], p[1]), []).append(p)
    slots = [(u, v) for u in X for v in X if u != v]
    order = q * (q - 1)
    found = []

    def close(G, gens):
        G = dict(G)
        work = list(G.values())
        while work:
            e = work.pop()
            for g in gens:
                h = tuple(e[g[z]] for z in X)
                k = (h[0], h[1])
                o = G.get(k)
                if o is None:
                    if len(G) == order:
                        return None
                    G[k] = h
                    work.append(h)
                elif o != h:
                    return None
        return G

    def dfs(G, gens):
        s = next((s for s in slots if s not in G), None)
        if s is None:
            found.append(frozenset(G.values()))
            return
        for p in byslot[s]:
            G2 = close(G, gens + [p])
            if G2 is not None:
                dfs(G2, gens + [p])

    dfs({(0, 1): ident}, [])
    return found


GROUPS = {q: s2t_groups(q) for q in range(2, 8)}
check("Theorem 3: s(q) for q = 2, 3, 4, 5, 6, 7 by a search over subgroups of Sym(q)",
      [len(GROUPS[q]) for q in range(2, 8)], [1, 1, 1, 6, 0, 120])
check("Theorem 3(c): the sharply 2-transitive groups for q = 2, 3, 4 are S_2, S_3, A_4",
      (GROUPS[2] == [frozenset(itertools.permutations(range(2)))],
       GROUPS[3] == [frozenset(itertools.permutations(range(3)))], GROUPS[4] == [A4]), (True, True, True))
check("Theorem 2 for q = 2, 3, 4, 5: the closed sets read by every pair are the constants plus a sharply 2-transitive group",
      all(sorted(ALLPAIR_SETS[q], key=sorted) == sorted((G | frozenset((c,) * q for c in range(q)) for G in GROUPS[q]),
                                                        key=sorted) for q in (2, 3, 4, 5)), True)


def sylow_normalisers(p):
    """For each subgroup of order p of Sym(p): the maps c^k(0) -> c^(a k + b)(0) in its own coordinates."""
    subgroups = set()
    for perm in itertools.permutations(range(p)):
        x, L = perm[0], 1
        while x != 0:
            x, L = perm[x], L + 1
        if L == p:
            pw, P = tuple(range(p)), set()
            for _ in range(p):
                P.add(pw)
                pw = comp1(perm, pw)
            subgroups.add(frozenset(P))
    out = []
    for P in subgroups:
        c = min(h for h in P if h != tuple(range(p)))
        pt = [0] * p
        for k in range(1, p):
            pt[k] = c[pt[k - 1]]
        pos = {pt[k]: k for k in range(p)}
        N = frozenset(tuple(pt[(a * pos[z] + b) % p] for z in range(p)) for a in range(1, p) for b in range(p))
        normal = all(comp1(comp1(g, h), tuple(sorted(range(p), key=lambda i: g[i]))) in P for g in N for h in P)
        out.append((P, N, normal))
    return out


for p in (5, 7):
    sy = sylow_normalisers(p)
    check("Theorem 3(e), p=%d: (p-2)! subgroups of order p, each normalised by its affine group of order p(p-1)" % p,
          (len(sy), all(nm and len(N) == p * (p - 1) for _, N, nm in sy)), (math.factorial(p - 2), True))
    check("Theorem 3(e), p=%d: the sharply 2-transitive groups are exactly these normalisers" % p,
          set(GROUPS[p]) == {N for _, N, _ in sy}, True)


def near_field_check(G, q):
    """Theorem 3(a): build N, +, . from G and test the near-field laws and G = {x -> b + a x}."""
    X = range(q)
    ident = tuple(X)
    Nn = [g for g in G if g == ident or all(g[z] != z for z in X)]
    if len(Nn) != q:
        return False
    Ns = set(Nn)
    if not all(comp1(a, b) in Ns for a in Nn for b in Nn):
        return False
    if not all(comp1(a, b) == comp1(b, a) for a in Nn for b in Nn):
        return False
    inv = lambda g: tuple(sorted(X, key=lambda i: g[i]))
    if not all(comp1(comp1(g, n), inv(g)) in Ns for g in G for n in Nn):
        return False
    orders = set()
    for n in Nn:
        if n != ident:
            k, h = 1, n
            while h != ident:
                h, k = comp1(n, h), k + 1
            orders.add(k)
    if len(orders) != 1:
        return False
    p = orders.pop()
    if p ** round(math.log(q, p)) != q:
        return False
    n_of = {n[0]: n for n in Nn}
    G0 = [g for g in G if g[0] == 0]
    g_of = {g[1]: g for g in G0}
    plus = lambda x, y: n_of[x][y]
    times = lambda a, x: 0 if a == 0 else g_of[a][x]
    laws = all(plus(plus(x, y), z) == plus(x, plus(y, z)) and plus(x, y) == plus(y, x) for x in X for y in X for z in X)
    laws &= all(plus(0, x) == x for x in X)
    laws &= all(times(times(a, b), x) == times(a, times(b, x)) for a in X for b in X for x in X)
    laws &= all(times(a, plus(x, y)) == plus(times(a, x), times(a, y)) for a in X for x in X for y in X)
    laws &= all(times(0, x) == 0 == times(x, 0) and times(1, x) == x == times(x, 1) for x in X)
    laws &= all(any(times(a, b) == 1 for b in X) for a in X if a != 0)
    affine = {tuple(plus(b, times(a, x)) for x in X) for a in X if a != 0 for b in X}
    return laws and affine == set(G)


check("Theorem 3(a): for every group found with q <= 7 the fixed-point-free elements give a near-field, and G is its affine group",
      all(near_field_check(G, q) for q in range(2, 8) for G in GROUPS[q]), True)

# ---------------------------------------------------------------------------
# Part 3. The book's family M_4096
# ---------------------------------------------------------------------------
print("Part 3. M_4096")

MUL = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]       # 0, 1, 2, 3 = 0, 1, w, w^2


def dig(x, i):
    return (x >> (2 * i)) & 3


def T_book(H):
    a, b = H >> 6, H & 63
    return tuple(sum(4 ** i * (MUL[dig(a, i)][dig(x, i)] ^ dig(b, i)) for i in range(3)) for x in range(64))


def table3(f, g, h):
    return tuple(f[x & 3] + 4 * g[(x >> 2) & 3] + 16 * h[x >> 4] for x in range(64))


def columns(family):
    cols = [[t[x] for t in family] for x in range(64)]
    return cols, [[64 * v for v in c] for c in cols]


def reads64(cc, x, y):
    cols, cols64 = cc
    return len(cols[x]) == 4096 == len(set(map(add, cols64[x], cols[y])))


ALLDIFF3 = [(x, y) for x in range(64) for y in range(64) if all(dig(x, i) != dig(y, i) for i in range(3))]
check("F_4 tables: XOR is addition, the multiplication table is associative, commutative and distributive",
      (all(MUL[a][MUL[b][c]] == MUL[MUL[a][b]][c] and MUL[a][b] == MUL[b][a]
           and MUL[a][b ^ c] == MUL[a][b] ^ MUL[a][c] for a in X4 for b in X4 for c in X4),
       all(any(MUL[a][b] == 1 for b in X4) for a in (1, 2, 3))), (True, True))
MBOOK = [T_book(H) for H in range(4096)]
MBOOK_SET = set(MBOOK)
PROD3 = {table3(f, g, h) for f in A4C for g in A4C for h in A4C}
check("the 4096 codes give 4096 distinct maps of {0..63}", len(MBOOK_SET), 4096)
check("Corollary 4: M_4096 = (A_4 + C)^3 as sets of maps of {0..63}", MBOOK_SET == PROD3, True)
check("one axis: the F_4-affine maps under the book's labelling are A_4 + C",
      frozenset(tuple(MUL[a][x] ^ b for x in X4) for a in X4 for b in X4), A4C)
lab_ok = True
for lam in itertools.permutations(X4):
    inv = [lam.index(t) for t in X4]
    S = frozenset(tuple(inv[MUL[a][lam[x]] ^ b] for x in X4) for a in X4 for b in X4)
    lab_ok &= S == A4C
check("Corollary 4: for all 24 labellings of X by F_4 the affine maps are A_4 + C", lab_ok, True)
check("code 1344 is the identity map", MBOOK[1344], tuple(range(64)))
check("the probes 0 and 21 give back every code: 64 (T(21) xor T(0)) + T(0) = H",
      all(64 * (MBOOK[H][21] ^ MBOOK[H][0]) + MBOOK[H][0] == H for H in range(4096)), True)
CC_BOOK = columns(MBOOK)
read_book = [(x, y) for x in range(64) for y in range(64) if reads64(CC_BOOK, x, y)]
check("Theorem 1: among all 4096 ordered pairs of cells exactly the 1728 all-different pairs read M_4096",
      (len(read_book), read_book == ALLDIFF3), (1728, True))

# ---------------------------------------------------------------------------
# Part 4. The Z/4 family
# ---------------------------------------------------------------------------
print("Part 4. the Z/4 family")

Z4L = sorted(Z4)
MZ = [table3(f, g, h) for f in Z4L for g in Z4L for h in Z4L]
CC_Z = columns(MZ)
check("Proposition 9: x -> a x + b mod 4 on each axis gives 4096 distinct maps, the one-axis set is closed",
      (len(set(MZ)), is_closed1(Z4)), (4096, True))
check("Proposition 9: the Z/4 family is read by (0,21) and differs from M_4096",
      (reads64(CC_Z, 0, 21), set(MZ) == MBOOK_SET), (True, False))
check("Proposition 9: x -> x+1 mod 4 is a 4-cycle, an odd permutation", sign((1, 2, 3, 0)), 1)
read_z = [(x, y) for x in range(64) for y in range(64) if reads64(CC_Z, x, y)]
check("Proposition 9: the pairs reading it are exactly the 512 pairs with x_i - y_i odd on every axis",
      (len(read_z), read_z == [(x, y) for x in range(64) for y in range(64)
                               if all((dig(x, i) - dig(y, i)) % 2 for i in range(3))]), (512, True))
DIAG3 = [0, 21, 42, 63]
check("Proposition 9: among the diagonal pairs it is read by (0,21), (0,63), (21,42), (42,63) only",
      [pr for pr in itertools.combinations(DIAG3, 2) if reads64(CC_Z, *pr)], [(0, 21), (0, 63), (21, 42), (42, 63)])

# ---------------------------------------------------------------------------
# Part 5. Equal-fibre maps and the sets M^(tau)
# ---------------------------------------------------------------------------
print("Part 5. equal-fibre maps and M^(tau)")

AX4 = Axis(4)
C4 = AX4.comp
QP = [frozenset([frozenset({0, 1}), frozenset({2, 3})]), frozenset([frozenset({0, 2}), frozenset({1, 3})]),
      frozenset([frozenset({0, 3}), frozenset({1, 2})])]
STAR = 3


def cls(e):
    return next(i for i, pt in enumerate(QP) if frozenset(e) in pt)


def theta_both(f):
    """theta(f) computed from each block of each partition; returns the pair of results."""
    out = ([], [])
    for pt in QP:
        for side, e in enumerate(sorted(pt, key=sorted)):
            img = frozenset(f[x] for x in e)
            out[side].append(cls(img) if len(img) == 2 else STAR)
    return tuple(out[0]) + (STAR,), tuple(out[1]) + (STAR,)


NMAPS = [f for f in itertools.product(X4, repeat=4) if len(set(Counter(f).values())) == 1]
TH = {}
well = True
for f in NMAPS:
    t1, t2 = theta_both(f)
    well &= t1 == t2
    TH[f] = t1
check("the set of maps with fibres of equal size has 24 + 36 + 4 = 64 elements and is closed",
      (len(NMAPS), Counter(len(set(f)) for f in NMAPS)[2], is_closed1(set(NMAPS))), (64, 36, True))
check("theta(f) does not depend on the block chosen", well, True)
check("theta is a homomorphism on all 64^2 composites",
      all(TH[comp1(f, g)] == tuple(TH[f][t] for t in TH[g]) for f in NMAPS for g in NMAPS), True)
PERMS4 = list(itertools.permutations(X4))
pi_img = Counter(TH[p] for p in PERMS4)
check("on permutations theta is onto Sym(Q), each fibre of size 4, kernel the Klein group",
      (len(pi_img), set(pi_img.values()), sorted(p for p in PERMS4 if TH[p] == (0, 1, 2, 3))),
      (6, {4}, [(0, 1, 2, 3), (1, 0, 3, 2), (2, 3, 0, 1), (3, 2, 1, 0)]))

TAUS = [t + (STAR,) for t in itertools.permutations(range(3))]


def tconj(tau, t):
    inv = [tau.index(k) for k in range(4)]
    return tuple(tau[t[inv[k]]] for k in range(4))


def M_tau(tau):
    return frozenset((AX4.index[f], AX4.index[g]) for f in NMAPS for g in NMAPS if TH[g] == tconj(tau, TH[f]))


MT = {tau: M_tau(tau) for tau in TAUS}
IDC = (AX4.id, AX4.id)
A4C_CODES = frozenset(AX4.index[f] for f in A4C)
PROD2 = frozenset((a, b) for a in A4C_CODES for b in A4C_CODES)
CELLS2 = list(itertools.product(X4, repeat=2))
AD2 = [(x, y) for x in CELLS2 for y in CELLS2 if x[0] != y[0] and x[1] != y[1]]
PV4 = [[AX4.maps[f][a] * 4 + AX4.maps[f][b] for a in X4 for b in X4] for f in range(256)]


def reads2(M, x, y):
    i1, i2 = x[0] * 4 + y[0], x[1] * 4 + y[1]
    return len(M) == 256 == len({PV4[f][i1] * 16 + PV4[g][i2] for f, g in M})


def closed2(M):
    return all((C4(a, c), C4(b, d)) in M for a, b in M for c, d in M)


ok_struct = ok_read = True
for tau in TAUS:
    M = MT[tau]
    kinds = Counter(len(set(AX4.maps[f])) for f, g in M)
    ok_struct &= (len(M) == 256 and IDC in M and closed2(M) and (kinds[4], kinds[2], kinds[1]) == (96, 144, 16)
                  and M != frozenset(itertools.product({f for f, g in M}, {g for f, g in M}))
                  and len({f for f, g in M}) == 64 == len({g for f, g in M}))
    pred = [(x, y) for x, y in AD2 if cls((x[1], y[1])) != tau[cls((x[0], y[0]))]]
    ok_read &= [(x, y) for x, y in AD2 if reads2(M, x, y)] == pred
check("Theorem 11(1), all 6 tau: M^(tau) is closed (256^2 composites), contains id, has 96 + 144 + 16 elements, "
      "projections of 64 maps, not a product", ok_struct, True)
check("Theorem 11(2), all 6 tau: an all-different pair reads M^(tau) iff cls{x2,y2} != tau(cls{x1,y1})", ok_read, True)
DIAG2 = [(k, k) for k in X4]
check("Theorem 11(3): M^(tau) is read by all 6 diagonal pairs exactly when tau is a 3-cycle",
      sorted(tau for tau in TAUS if all(reads2(MT[tau], x, y) for x, y in itertools.combinations(DIAG2, 2))),
      [(1, 2, 0, 3), (2, 0, 1, 3)])
SIG, SIGI = (1, 2, 0, 3), (2, 0, 1, 3)
check("M_sigma is read by only 96 of the 144 ordered all-different pairs",
      sum(reads2(MT[SIG], x, y) for x, y in AD2), 96)
PINV = {p: tuple(sorted(X4, key=lambda i: p[i])) for p in PERMS4}
conj_ok, hit = True, set()
for p1 in PERMS4:
    c1, c1i = AX4.index[p1], AX4.index[PINV[p1]]
    for p2 in PERMS4:
        c2, c2i = AX4.index[p2], AX4.index[PINV[p2]]
        Mc = frozenset((C4(C4(c1, f), c1i), C4(C4(c2, g), c2i)) for f, g in MT[SIG])
        tau = tuple(TH[p2][SIG[TH[PINV[p1]][k]]] for k in range(4))
        conj_ok &= Mc == MT[tau]
        hit.add(tau)
check("Theorem 11(4): conjugating M_sigma by (p1,p2) gives M^(tau) with tau = pi(p2) sigma pi(p1)^-1, every tau occurs",
      (conj_ok, len(hit)), (True, 6))

M3_SIG = [table3(AX4.maps[f], AX4.maps[g], h) for f, g in MT[SIG] for h in A4C]
CC_S = columns(M3_SIG)
check("Theorem 11: M_sigma x (A_4 + C) has 4096 maps, contains id, is read by all six pairs among 0, 21, 42, 63",
      (len(set(M3_SIG)), tuple(range(64)) in set(M3_SIG),
       all(reads64(CC_S, x, y) for x, y in itertools.combinations(DIAG3, 2))), (4096, True, True))
check("Theorem 11: M_sigma x (A_4 + C) is not M_4096", set(M3_SIG) == MBOOK_SET, False)
M3_SIGI = [table3(AX4.maps[f], AX4.maps[g], h) for f, g in MT[SIGI] for h in A4C]
CC_SI = columns(M3_SIGI)
check("the same for M_sigma^-1 x (A_4 + C)",
      (len(set(M3_SIGI)), tuple(range(64)) in set(M3_SIGI),
       all(reads64(CC_SI, x, y) for x, y in itertools.combinations(DIAG3, 2)), set(M3_SIGI) == MBOOK_SET),
      (4096, True, True, False))

# ---------------------------------------------------------------------------
# Part 6. Pairs through one cell, 30 pairs, the lower bound 5
# ---------------------------------------------------------------------------
print("Part 6. pairs through one cell and the bounds")

STAR27 = [(0, y) for y in range(64) if all(dig(y, i) != 0 for i in range(3))]
check("Theorem 5: M_4096 is read by the 27 star pairs (0, y), y in {1,2,3}^3",
      (len(STAR27), all(reads64(CC_BOOK, x, y) for x, y in STAR27)), (27, True))
check("Theorem 5: the identity-containing impostors fail star pairs: Z/4 reads 8 of 27, M_sigma x A and M_sigma^-1 x A 18",
      (sum(reads64(CC_Z, x, y) for x, y in STAR27), sum(reads64(CC_S, x, y) for x, y in STAR27),
       sum(reads64(CC_SI, x, y) for x, y in STAR27)), (8, 18, 18))
W0 = frozenset(f for f in itertools.product(X4, repeat=4) if f[1] == f[2] == f[3])
M3_W0 = [table3(f, g, h) for f in W0 for g in A4C for h in A4C]
CC_W0 = columns(M3_W0)
check("Theorem 5 needs the identity: {f(1)=f(2)=f(3)} x (A_4 + C)^2 is closed, has 4096 maps, no identity, "
      "and is read by all 27 star pairs",
      (is_closed1(W0), len(set(M3_W0)), tuple(range(64)) in set(M3_W0),
       all(reads64(CC_W0, x, y) for x, y in STAR27)), (True, 4096, False, True))
EXTRA3 = [(21, 42), (42, 63), (21, 63)]
proj = [{tuple(sorted((dig(x, i), dig(y, i)))) for x, y in STAR27 + EXTRA3} for i in range(3)]
check("Corollary 7: the 27 star pairs and the pairs among 21, 42, 63 project onto all six 2-sets on each axis",
      all(p == set(PAIRS4) for p in proj), True)
check("Corollary 7: M_4096 is read by these 30 pairs, the impostor without identity fails all three extra pairs",
      (all(reads64(CC_BOOK, x, y) for x, y in STAR27 + EXTRA3), [reads64(CC_W0, x, y) for x, y in EXTRA3]),
      (True, [False, False, False]))

# Corollary 13(b): four pairs never suffice, cross-check on two axes
W_ID = [W for W in FAM[4] if ID4 in W and W != A4C]
check("one axis: 139 closed 16-sets contain the identity and differ from A_4 + C", len(W_ID), 139)
IMPOSTORS = []
for W in W_ID:
    Wc = [AX4.index[f] for f in W]
    IMPOSTORS.append(frozenset((f, g) for f in Wc for g in A4C_CODES))
    IMPOSTORS.append(frozenset((f, g) for f in A4C_CODES for g in Wc))
IMPOSTORS += [MT[tau] for tau in TAUS]
UP2 = sorted({tuple(sorted(p)) for p in AD2})
masks = []
for x, y in UP2:
    m = 0
    for j, M in enumerate(IMPOSTORS):
        if reads2(M, x, y):
            m |= 1 << j
    masks.append(m)
uncovered, total = 0, 0
for k in (1, 2, 3, 4):
    for c in itertools.combinations(masks, k):
        m = -1
        for v in c:
            m &= v
        total += 1
        if not m:
            uncovered += 1
check("Corollary 13 on two axes: each of the 1091058 sets of at most 4 unordered all-different pairs is read by "
      "one of 284 impostors that contain the identity", (len(UP2), len(IMPOSTORS), total, uncovered),
      (72, 284, 1091058, 0))

# ---------------------------------------------------------------------------
# Part 7. Exhaustive searches on two axes
# ---------------------------------------------------------------------------
print("Part 7. exhaustive searches on two axes")

AX3 = Axis(3)
S3C_CODES = [AX3.index[f] for f in S3C]
PROD2_Q3 = frozenset((a, b) for a in S3C_CODES for b in S3C_CODES)
CELLS2_3 = list(itertools.product(range(3), repeat=2))
AD2_3 = [(x, y) for x, y in itertools.combinations(CELLS2_3, 2) if x[0] != y[0] and x[1] != y[1]]
AD2_3.sort(key=lambda p: p != ((0, 0), (1, 1)))
check("Theorem 1, q=3, two axes: the closed sets read by every all-different pair are (S_3 + C)^2 only",
      enum_closed(AX3, 2, AD2_3), [PROD2_Q3])
check("q=3, two axes: the 3 diagonal pairs force (S_3 + C)^2",
      enum_closed(AX3, 2, [((k, k), (l, l)) for k, l in itertools.combinations(range(3), 2)]), [PROD2_Q3])
STAR_Q3 = [((0, 0), y) for y in itertools.product((1, 2), repeat=2)]
check("Theorem 5, q=3, two axes: with the identity the 4 star pairs force (S_3 + C)^2",
      enum_closed(AX3, 2, STAR_Q3, [(AX3.id, AX3.id)]), [PROD2_Q3])
check("q=3, two axes: without the identity the 4 star pairs are read by 4 closed sets",
      len(enum_closed(AX3, 2, STAR_Q3)), 4)
check("Corollary 7, q=3, two axes: without the identity the 4 star pairs and the pair (1,1),(2,2) force (S_3 + C)^2",
      enum_closed(AX3, 2, STAR_Q3 + [((1, 1), (2, 2))]), [PROD2_Q3])
STAR_Q4 = [((0, 0), y) for y in itertools.product((1, 2, 3), repeat=2)]
check("Theorem 5, q=4, two axes: with the identity the 9 star pairs force (A_4 + C)^2",
      enum_closed(AX4, 2, STAR_Q4, [IDC]), [PROD2])
TWO_Q3, ok2 = [p for p in AD2_3 if p != ((0, 0), (1, 1))], True
for p in TWO_Q3:
    prs = [((0, 0), (1, 1)), p]
    two_each = all(len({frozenset((x[i], y[i])) for x, y in prs}) == 2 for i in (0, 1))
    ok2 &= two_each == (enum_closed(AX3, 2, prs, [(AX3.id, AX3.id)]) == [PROD2_Q3])
check("Theorem 12(c), q=3, two axes: with the identity ((0,0),(1,1)) and one more pair force iff they give two 2-sets on "
      "each axis (17 cases)", (len(TWO_Q3), ok2), (17, True))
ok3 = [enum_closed(AX3, 2, [((0, 0), (1, 1)), ((0, a), (2, b)), ((1, c), (2, d))]) == [PROD2_Q3]
       for e, f in (((0, 2), (1, 2)), ((1, 2), (0, 2))) for a, b in (e, e[::-1]) for c, d in (f, f[::-1])]
check("Theorem 12(c), q=3, two axes: ((0,0),(1,1)) and two more pairs that give all three 2-sets on each axis force "
      "(8 cases)", ok3, [True] * 8)
DIAGP = [((k, k), (l, l)) for k, l in itertools.combinations(X4, 2)]
sol = enum_closed(AX4, 2, DIAGP, [IDC] + [(a, b) for a in AX4.const for b in AX4.const])
check("Section 11: the closed sets on two axes read by the 6 diagonal pairs are (A_4 + C)^2, M_sigma, M_sigma^-1 "
      "(search seeded with id and constants, Lemma 23)", (len(sol), set(sol) == {PROD2, MT[SIG], MT[SIGI]}), (3, True))
# ---------------------------------------------------------------------------
# Part 8. The forcing criterion for four letters and the least numbers
# ---------------------------------------------------------------------------
print("Part 8. the forcing criterion")

COMP4 = [[C4(f, g) for g in range(256)] for f in range(256)]
BIJ4 = [len(set(f)) == 4 for f in AX4.maps]


def closed_with(n, pairs, E, limit=2):
    """Closed sets M of axis-wise maps of {0,1,2,3}^n that are read by all pairs and whose element fixing both
    cells of pairs[0] is E.  Every H in M has H E = H (Lemma 14).  The search stops after limit sets."""
    rng = range(n)
    W = [16 ** i for i in rng]
    val = [[[PV4[f][x[i] * 4 + y[i]] * W[i] for f in range(256)] for i in rng] for x, y in pairs]
    cand = [[[f for f in range(256) if val[0][i][f] == s * W[i] and COMP4[f][E[i]] == f] for s in range(16)]
            for i in rng]
    images = [sum((x[i] * 4 + y[i]) * W[i] for i in rng) for p in pairs for x, y in (p, p[::-1])]
    has_id = all(e == AX4.id for e in E)
    known = [dict() for _ in pairs]                       # for each pair: pair of images -> element

    def keys(H):
        return [sum(v[i][H[i]] for i in rng) for v in val]

    def enlarge(gens, new):
        """The elements added by closing up with new, or None if two elements agree at a pair."""
        fresh, work = [dict() for _ in pairs], []

        def put(H):
            ks = keys(H)
            old = known[0].get(ks[0]) or fresh[0].get(ks[0])
            if old is not None:
                return old == H
            if any(k in d or k in e for d, e, k in zip(known, fresh, ks)):
                return False
            for e, k in zip(fresh, ks):
                e[k] = H
            work.append(H)
            return True

        def multiply(i):
            while i < len(work):
                rows = [COMP4[a] for a in work[i]]
                i += 1
                for g in gens + [new]:
                    if not put(tuple([r[b] for r, b in zip(rows, g)])):
                        return -1
            return i

        i = multiply(0) if put(new) else -1
        if i < 0:
            return None
        for H in list(known[0].values()):
            if not put(tuple([COMP4[a][b] for a, b in zip(H, new)])):
                return None
        return None if multiply(i) < 0 else fresh

    def options(s):
        unit = has_id and s in images                     # Lemma 18: these elements are bijections
        lists = [[f for f in cand[i][(s // W[i]) % 16] if BIJ4[f] or not unit] for i in rng]
        return [H for H in itertools.product(*lists) if all(k not in d for d, k in zip(known, keys(H)))]

    found = []

    def dfs(gens, choices):
        for H in choices:
            fresh = enlarge(gens, H)
            if fresh is None:
                continue
            for d, e in zip(known, fresh):
                d.update(e)
            if len(known[0]) == 16 ** n:
                found.append(frozenset(known[0].values()))
            else:
                free = [s for s in images if s not in known[0]]
                if not free:
                    free = [s for s in range(16 ** n) if s not in known[0]]
                    free = free[::1 + len(free) // 24]
                best = None
                for s in free:
                    o = options(s)
                    if best is None or len(o) < len(best):
                        best = o
                    if len(o) <= 1:
                        break
                dfs(gens + [H], best)
            for d, e in zip(known, fresh):
                for k in e:
                    del d[k]
            if len(found) >= limit:
                return

    dfs([], [E])
    return found


def without_id(n, pairs, limit=1):
    """The same for all E different from the identity.  E is idempotent, fixes the first pair and separates all pairs."""
    x0, y0 = pairs[0]
    ax = [[f for f in range(256) if COMP4[f][f] == f and PV4[f][x0[i] * 4 + y0[i]] == x0[i] * 4 + y0[i]
           and all(AX4.maps[f][x[i]] != AX4.maps[f][y[i]] for x, y in pairs)] for i in range(n)]
    return [M for E in itertools.product(*ax) if any(e != AX4.id for e in E) for M in closed_with(n, pairs, E, limit)]


SYM3 = list(itertools.permutations(range(3)))


def compatible(r, s):
    """Condition (T) for two axes: for every permutation t some position k has s[k] = t(r[k])."""
    B = set(zip(r, s))
    return all(any((a, t[a]) in B for a in range(3)) for t in SYM3)


def criterion(n, pairs, graph):
    r = [[cls((x[i], y[i])) for x, y in pairs] for i in range(n)]
    return (all(graph({tuple(sorted((x[i], y[i]))) for x, y in pairs}) for i in range(n))
            and all(compatible(r[i], r[j]) for i, j in itertools.combinations(range(n), 2)))


GRID = list(itertools.product((1, 2, 3), repeat=2))
RELAB = [(p, q, sw) for p in SYM3 for q in SYM3 for sw in (False, True)]
reps = {}
for k in range(1, 10):
    for S in itertools.combinations(GRID, k):
        reps.setdefault(min(tuple(sorted((q[b - 1], p[a - 1]) if sw else (p[a - 1], q[b - 1]) for a, b in S))
                            for p, q, sw in RELAB), []).append(S)
agree, forcing = True, Counter()
for S in reps.values():
    prs = [((0, 0), y) for y in S[0]]
    crit = criterion(2, prs, has_star)
    sols = closed_with(2, prs, IDC)
    agree &= crit == (sols == [PROD2]) and PROD2 in sols + [PROD2] * (len(sols) == 2)
    forcing[crit] += len(S)
check("Theorem 12(a) on two axes: for the 511 nonempty sets of pairs ((0,0), y), one search for each of the %d classes "
      "under relabelling: forcing with the identity is equivalent to the criterion" % len(reps),
      (agree, sum(forcing.values())), (True, 511))
PAW = [(0, 1), (0, 2), (1, 2), (2, 3)]
count = 0
for e in itertools.permutations(PAW):
    for flip in itertools.product((0, 1), repeat=3):
        prs = [((a[0], b[s]), (a[1], b[1 - s])) for a, b, s in zip(PAW, e, (0,) + flip)]
        count += len(without_id(2, prs))
check("Lemma 21 on two axes: no closed set without the identity is read by any of the 192 sets of 4 pairs that give the "
      "paw 01, 02, 12, 23 on both axes", count, 0)


def cell(c):
    return tuple(dig(c, i) for i in range(3))


SIX = [(cell(a), cell(b)) for a, b in ((13, 42), (7, 42), (20, 33), (49, 38), (26, 4), (32, 26))]
check("Lemma 21 on three axes: the pairs (13,42), (7,42), (20,33), (49,38), (26,4), (32,26) give a paw on every axis, and "
      "no closed set without the identity is read by them",
      ([has_paw({tuple(sorted((x[i], y[i]))) for x, y in SIX}) for i in range(3)], len(without_id(3, SIX))),
      ([True] * 3, 0))
FIVE = [(0, 21), (0, 63), (22, 63), (25, 63), (37, 63)]
FIVE_C = [(cell(a), cell(b)) for a, b in FIVE]
PROD3_C = frozenset(itertools.product(A4C_CODES, repeat=3))
check("Corollary 13(d): the five pairs (0,21), (0,63), (22,63), (25,63), (37,63) satisfy the criterion and read M_4096",
      (criterion(3, FIVE_C, has_paw), all(reads64(CC_BOOK, a, b) for a, b in FIVE)), (True, True))
check("Corollary 13(d): exhaustive search on three axes, nothing assumed: these five pairs leave only (A_4 + C)^3",
      closed_with(3, FIVE_C, (AX4.id,) * 3) + without_id(3, FIVE_C), [PROD3_C])
FIVE0 = [((0, 0, 0), cell(b)) for b in (21, 42, 63, 57, 54)]
check("Corollary 13(d): with the identity (0,21), (0,42), (0,63), (0,54), (0,57) satisfy the criterion and leave only "
      "(A_4 + C)^3", (criterion(3, FIVE0, has_star), closed_with(3, FIVE0, (AX4.id,) * 3)), (True, [PROD3_C]))


def largest_family(K):
    """A largest set of maps {1..K} -> Q, all onto and pairwise compatible (as partitions into three blocks)."""
    V = [v for v in itertools.product(range(3), repeat=K) if set(v) == {0, 1, 2}
         and v.index(0) < v.index(1) < v.index(2)]
    adj = [0] * len(V)
    for i, j in itertools.combinations(range(len(V)), 2):
        if compatible(V[i], V[j]):
            adj[i] |= 1 << j
            adj[j] |= 1 << i
    best = []

    def extend(chosen, P):
        nonlocal best
        if len(chosen) > len(best):
            best = chosen
        order, U, colour = [], P, 0
        while U:                                          # greedy colouring gives an upper bound
            colour += 1
            C = U
            while C:
                v = (C & -C).bit_length() - 1
                U &= ~(1 << v)
                C &= ~(1 << v) & ~adj[v]
                order.append((v, colour))
        for v, c in reversed(order):
            if len(chosen) + c <= len(best):
                return
            extend(chosen + [v], P & adj[v])
            P &= ~(1 << v)

    types = {}                                            # permuting the K positions preserves compatibility,
    for i, v in enumerate(V):                             # so one partition of each type can be put into the family
        types.setdefault(tuple(sorted(Counter(v).values())), []).append(i)
    left = (1 << len(V)) - 1
    for members in types.values():
        extend([members[0]], adj[members[0]] & left)
        for i in members:
            left &= ~(1 << i)
    return [V[i] for i in best]


LARGEST = {K: largest_family(K) for K in range(3, 8)}
check("Corollary 13: largest number of axes for K = 3, 4, 5, 6, 7 pairs", [len(LARGEST[K]) for K in range(3, 8)],
      [1, 1, 4, 6, 15])
FOUR = ["11123", "12312", "12321", "12333"]
check("Corollary 13(b): the words 11123, 12312, 12321, 12333 are onto and pairwise compatible",
      all(set(w) == set("123") for w in FOUR)
      and all(compatible(*[["123".index(c) for c in w] for w in p]) for p in itertools.combinations(FOUR, 2)), True)
sizes, fam_ok, WORDS = [], True, {}
for K in range(5, 11):
    m = K - 1
    fam = [[2, 0] + [0 if k in S else 1 for k in range(m - 1)] for S in itertools.combinations(range(m - 1), m // 2 - 1)]
    sizes.append(len(fam))
    WORDS[K] = fam
    fam_ok &= all(set(w) == {0, 1, 2} for w in fam) and all(compatible(u, v) for u, v in itertools.combinations(fam, 2))
check("Corollary 13(c): the words 3 w of length K in the proof are pairwise compatible, K = 5, ..., 10",
      (sizes, fam_ok), ([3, 4, 10, 15, 35, 56], True))


# Lemma 22: Q = F_3 = {0, 1, 2}, b(x, x) = 1, b(x, x + 1) = 0, b(x, x - 1) = -1, d(f, g) = product of b(f(k), g(k))
B3 = [[1, 0, -1], [-1, 1, 0], [0, -1, 1]]


def d_value(f, g):
    r = 1
    for x, y in zip(f, g):
        r *= B3[x][y]
    return r


def orbit_list(fam, K):
    """The 6 n maps rho o r_i and the 3 constant maps, in groups f, f + 1, f + 2."""
    starts = [f for r in fam for f in (tuple(r), tuple(-x % 3 for x in r))] + [(0,) * K]
    return [tuple((x + t) % 3 for x in f) for f in starts for t in range(3)]


def rank_mod3(rows):
    rows, rank = [[x % 3 for x in r] for r in rows], 0
    for c in range(len(rows[0])):
        p = next((i for i in range(rank, len(rows)) if rows[i][c]), None)
        if p is None:
            continue
        rows[rank], rows[p] = rows[p], rows[rank]
        top = rows[rank]
        for i in range(rank + 1, len(rows)):
            if rows[i][c]:
                m = rows[i][c] * top[c]                   # top[c] is its own inverse
                rows[i] = [(a - m * b) % 3 for a, b in zip(rows[i], top)]
        rank += 1
    return rank


def lemma22(fam, K):
    """(matrix is the block matrix of the proof, its rank over F_3, number of maps r_i)."""
    L = orbit_list(fam, K)
    D = [[d_value(f, g) for g in L] for f in L]
    block = [[1, 0, (-1) ** K], [(-1) ** K, 1, 0], [0, (-1) ** K, 1]]
    shape = all(D[i][j] == (block[i % 3][j % 3] if i // 3 == j // 3 else 0) for i in range(len(L)) for j in range(len(L)))
    return shape and len(set(L)) == 6 * len(fam) + 3, rank_mod3(D), len(fam)


def positive_count(K):
    """The number of positive eigenvalues of the matrix d(f, g) + d(g, f) of size 3^K, as in the proof."""
    return sum(math.comb(K, j) for j in range(K + 1) if (K - 2 * j + 2) % 12 <= 4)


def bounds22(K):
    """The largest n allowed by Lemma 22(a) and by Lemma 22(b)."""
    c = 3 if K % 2 == 0 else 2
    return (2 ** K // c - 1) // 2, (positive_count(K) // c - 1) // 2


def positive_pivots(S):
    """Number of positive squares in a diagonal form of the symmetric rational matrix S (Sylvester)."""
    S, count = [[Fraction(x) for x in r] for r in S], 0
    while S:
        n = len(S)
        p = next((i for i in range(n) if S[i][i]), None)
        if p is None:
            p, q = next(((i, j) for i in range(n) for j in range(n) if S[i][j]), (None, None))
            if p is None:
                return count
            S[p] = [a + b for a, b in zip(S[p], S[q])]
            for r in S:
                r[p] += r[q]
        top = S.pop(p)
        piv = top.pop(p)
        count += piv > 0
        for r in S:
            m = r.pop(p) / piv
            if m:
                r[:] = [a - m * b for a, b in zip(r, top)]
    return count


same = True
for K in (3, 4, 5):
    onto = [v for v in itertools.product(range(3), repeat=K) if set(v) == {0, 1, 2} and v.index(0) < v.index(1) < v.index(2)]
    for r in onto:
        for s in onto:
            zero = all(d_value([p[x] for x in r], [q[x] for x in s]) == 0 for p in SYM3 for q in SYM3)
            same &= zero == compatible(r, s)
check("Lemma 22: for K = 3, 4, 5 two surjective maps r, s are compatible iff all 36 numbers d(p r, q s) are 0", same, True)
check("Lemma 22: for the largest families, K = 3, ..., 7, the numbers d(f, g) form the block matrix of the proof, and its "
      "rank over F_3 is 3(2n+1) for even K and 2(2n+1) for odd K",
      [lemma22(LARGEST[K], K) for K in range(3, 8)],
      [(True, (3 - K % 2) * (2 * n + 1), n) for K, n in zip(range(3, 8), (1, 1, 4, 6, 15))])
check("Lemma 22: the same for the families of words 3 w, K = 5, ..., 10",
      [lemma22(WORDS[K], K) for K in range(5, 11)],
      [(True, (3 - K % 2) * (2 * n + 1), n) for K, n in zip(range(5, 11), (3, 4, 10, 15, 35, 56))])
CUBES = {K: list(itertools.product(range(3), repeat=K)) for K in range(1, 5)}
check("Lemma 22(b): number of positive eigenvalues of the matrix d(f, g) + d(g, f) of size 3^K, K = 1, 2, 3, 4, by "
      "symmetric elimination over the rational numbers",
      [positive_pivots([[d_value(f, g) + d_value(g, f) for g in CUBES[K]] for f in CUBES[K]]) for K in range(1, 5)],
      [positive_count(K) for K in range(1, 5)])
check("Lemma 22(b): this number is 2^(K-1) + 2*3^(K/2-1) for even K and (2^K + 3^((K+1)/2) + 1)/3 for odd K, K <= 300",
      all((6 * positive_count(K) == 3 * 2 ** K + 4 * 3 ** (K // 2)) if K % 2 == 0 else
          (3 * positive_count(K) == 2 ** K + 3 ** ((K + 1) // 2) + 1) for K in range(1, 301)), True)
check("Lemma 22: largest n allowed by (a) and by (b) for K = 3, ..., 10",
      [bounds22(K) for K in range(3, 11)],
      [(1, 1), (2, 1), (7, 4), (10, 7), (31, 17), (42, 29), (127, 62), (170, 111)])
check("Corollary 13(c): for 3 <= K <= 300 Lemma 22(a) gives n + 1 <= 2^(K-2), and Lemma 22(b) gives n <= 2^(K-3) except "
      "for K = 7",
      (all(bounds22(K)[0] + 1 <= 2 ** (K - 2) for K in range(3, 301)),
       [K for K in range(3, 301) if bounds22(K)[1] > 2 ** (K - 3)]), (True, [7]))
check("Section 13: in the largest families the 2n maps p o r_i with value 0 at the first place form a code for the cyclic "
      "triangle",
      all(any(y == (x + 1) % 3 for x, y in zip(f, g)) for K in LARGEST
          for f, g in itertools.permutations([f for f in orbit_list(LARGEST[K], K)[:-3] if f[0] == 0], 2)), True)


def words_count(K):
    return math.comb(K - 2, (K - 1) // 2 - 1)


check("Corollary 13(c): binom(2l, l) >= 4^l/(2 sqrt(l)) for 1 <= l <= 500, and the number of words is at least "
      "2^K/(9 sqrt(K)) for 5 <= K <= 1000 (squared, in integers)",
      (all(4 * l * math.comb(2 * l, l) ** 2 >= 16 ** l for l in range(1, 501)),
       all(81 * K * words_count(K) ** 2 >= 4 ** K for K in range(5, 1001))), (True, True))
K, upper_ok = 5, True
for n in itertools.chain(range(3, 20001), (2 ** e for e in range(15, 400))):
    while words_count(K) < n:
        K += 1
    upper_ok &= bounds22(K)[1] >= n and K < math.log2(n) + math.log2(math.log2(n)) / 2 + 6
check("Corollary 13(c): the least K >= 5 with at least n words is below log2(n) + log2(log2(n))/2 + 6, for 3 <= n <= 20000 "
      "and for the powers of 2 up to 2^399", upper_ok, True)

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
