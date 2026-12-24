#!/usr/bin/env python3
"""Replay certificate for f4-four-axis-compatible-complements.md (standard library only).

Default run: every check except those marked FULL.  With --full the longer exhaustive searches are
added.  Each check prints a line starting with [ok]; the last line is "RESULT: as stated".  Any failed
check prints [FAIL] and exits with status 1."""
import itertools
import random
import sys
import time
from fractions import Fraction

FULLRUN = "--full" in sys.argv
T0 = time.time()


def ok(cond, msg):
    if not cond:
        print("[FAIL] " + msg, flush=True)
        sys.exit(1)
    print("[ok] " + msg + "  (%.0fs)" % (time.time() - T0), flush=True)


# ------------------------------------------------------------------ the field, vectors and subspaces
# F_4 = {0, 1, w, w^2} coded 0, 1, 2, 3 (w^2 = w + 1); addition is XOR; conj(x) = x^2.
MUL = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]
INV = [None, 1, 3, 2]
CONJ = [0, 1, 3, 2]
NV = 256
ZERO = 1
FULL = (1 << NV) - 1


def vt(c):
    return tuple((c >> (2 * i)) & 3 for i in range(4))


def vc(t):
    return sum(x << (2 * i) for i, x in enumerate(t))


SMUL = [[vc(tuple(MUL[a][x] for x in vt(c))) for c in range(NV)] for a in range(4)]


def popcount(m):
    return m.bit_count()


def bits(m):
    while m:
        b = m & -m
        yield b.bit_length() - 1
        m ^= b


def span_add(U, v):
    if U >> v & 1:
        return U
    r = U
    mem = list(bits(U))
    for a in (1, 2, 3):
        w = SMUL[a][v]
        for u in mem:
            r |= 1 << (u ^ w)
    return r


def span(vs):
    U = ZERO
    for v in vs:
        U = span_add(U, v)
    return U


def basis_of(m):
    B, U = [], ZERO
    for v in bits(m):
        if not U >> v & 1:
            B.append(v)
            U = span_add(U, v)
            if U == m:
                break
    return B


def ssum(U, W):
    for v in basis_of(W):
        U = span_add(U, v)
    return U


def sub(U, W):
    return U & ~W == 0


def all_subspaces():
    subs, frontier = {ZERO}, [ZERO]
    while frontier:
        new = []
        for U in frontier:
            for v in range(NV):
                if not U >> v & 1:
                    W = span_add(U, v)
                    if W not in subs:
                        subs.add(W)
                        new.append(W)
        frontier = new
    return sorted(subs, key=lambda m: (popcount(m), m))


def normalise(t):
    lead = next(x for x in t if x)
    return tuple(MUL[INV[lead]][x] for x in t)


def code(t):
    return "".join(map(str, t))


def uncode(s):
    return tuple(int(c) for c in s)


PTS = [t for t in itertools.product(range(4), repeat=4) if any(t) and next(x for x in t if x) == 1]


def ptm(t):
    return span([vc(t)])


def dot(u, v):
    s = 0
    for a, b in zip(u, v):
        s ^= MUL[a][b]
    return s


def form(u, v, herm, c=(1, 1, 1, 1)):
    s = 0
    for i in range(4):
        s ^= MUL[c[i]][MUL[u[i]][CONJ[v[i]] if herm else v[i]]]
    return s


def perp(U, herm, c=(1, 1, 1, 1)):
    B = [vt(x) for x in basis_of(U)]
    return sum(1 << y for y in range(NV) if all(form(x, vt(y), herm, c) == 0 for x in B))


def coord(T):
    return sum(1 << v for v in range(NV) if all(vt(v)[i] == 0 for i in range(4) if i not in T))


B16 = {}
for r in range(5):
    for T in itertools.combinations(range(4), r):
        B16[coord(set(T))] = coord(set(range(4)) - set(T))
EM = [coord({i}) for i in range(4)]
HM = [coord(set(range(4)) - {i}) for i in range(4)]

SUBS = all_subspaces()
bydim = [sum(1 for U in SUBS if popcount(U) == 4 ** d) for d in range(5)]
ok(bydim == [1, 85, 357, 85, 1], "L(F_4^4) has 1 + 85 + 357 + 85 + 1 = 529 subspaces")
POINTS = [U for U in SUBS if popcount(U) == 4]
LINES = [U for U in SUBS if popcount(U) == 16]
HYPS = [U for U in SUBS if popcount(U) == 64]


# ------------------------------------------------------------------ definitions for families
def compatible_with(fam, A, Ac):
    """can the pair {A, Ac} be added to the compatible family fam (from the definition)"""
    if A in fam or Ac in fam or A & Ac != ZERO or popcount(A) * popcount(Ac) != NV:
        return False
    for X, Xc in ((A, Ac), (Ac, A)):
        for U, Uc in fam.items():
            if sub(U, X) and not sub(Xc, Uc):
                return False
            if sub(X, U) and not sub(Uc, Xc):
                return False
    return True


def is_compatible(fam):
    if any(fam.get(U) != C for U, C in B16.items()):
        return False
    for U, W in fam.items():
        if fam.get(W) != U or U & W != ZERO or popcount(U) * popcount(W) != NV:
            return False
    items = list(fam.items())
    for U, Uc in items:
        for W, Wc in items:
            if sub(U, W) and not sub(Wc, Uc):
                return False
    return True


class Poset:
    def __init__(self, fam):
        self.el = sorted(fam, key=lambda m: (popcount(m), m))
        self.n = len(self.el)
        idx = {m: i for i, m in enumerate(self.el)}
        self.comp = [idx[fam[m]] for m in self.el]
        self.up = [0] * self.n
        self.down = [0] * self.n
        for i, a in enumerate(self.el):
            for j, b in enumerate(self.el):
                if sub(a, b):
                    self.up[i] |= 1 << j
                    self.down[j] |= 1 << i

    def join(self, i, j):
        ub = self.up[i] & self.up[j]
        c = (ub & -ub).bit_length() - 1
        return c if ub & ~self.up[c] == 0 else None

    def meet(self, i, j):
        lb = self.down[i] & self.down[j]
        c = lb.bit_length() - 1
        return c if lb & ~self.down[c] == 0 else None

    def is_lattice(self):
        return all(self.join(i, j) is not None and self.meet(i, j) is not None
                   for i in range(self.n) for j in range(i + 1, self.n))

    def is_oml(self):
        if not self.is_lattice():
            return False
        for i in range(self.n):
            for j in bits(self.up[i]):
                if self.join(i, self.meet(j, self.comp[i])) != j:
                    return False
        return True


def find_state(fam):
    """a two-valued state from the definition, by propagation and backtracking; None if there is none"""
    cons = []
    for U in fam:
        if U == ZERO:
            continue
        for W in fam:
            if W != ZERO and sub(U, fam[W]):
                T = ssum(U, W)
                if T in fam:
                    cons.append((U, W, T))
    var, n = {}, 0
    for U in sorted(fam, key=lambda m: (popcount(m), m)):
        if U not in var:
            var[U] = (n, 0)
            var[fam[U]] = (n, 1)
            n += 1
    of = [[] for _ in range(n)]
    tri = [(var[U], var[W], var[T]) for U, W, T in cons]
    for c in tri:
        for k, _ in c:
            of[k].append(c)
    val = [None] * n

    def get(v):
        x = val[v[0]]
        return None if x is None else x ^ v[1]

    def setv(v, x, trail):
        y = x ^ v[1]
        if val[v[0]] is None:
            val[v[0]] = y
            trail.append(v[0])
            return True
        return val[v[0]] == y

    def prop(start, trail):
        stack = list(start)
        while stack:
            k = stack.pop()
            for u, w, t in of[k]:
                a, b, c = get(u), get(w), get(t)
                if a is not None and b is not None and c is not None:
                    if c != a + b:
                        return False
                    continue
                if a == 1 and b == 1:
                    return False
                forced = []
                if a is not None and b is not None:
                    forced.append((t, a + b))
                elif c is not None:
                    if c == 0:
                        forced += [(u, 0), (w, 0)]
                    elif a is not None:
                        forced.append((w, 1 - a))
                    elif b is not None:
                        forced.append((u, 1 - b))
                elif a == 1 or b == 1:
                    forced += [(t, 1), (w, 0) if a == 1 else (u, 0)]
                for v, x in forced:
                    before = len(trail)
                    if not setv(v, x, trail):
                        return False
                    if len(trail) > before:
                        stack.append(v[0])
        return True

    tr = []
    if not (setv(var[ZERO], 0, tr) and setv(var[FULL], 1, tr) and prop([var[ZERO][0]], tr)):
        return None

    def rec():
        free = [k for k in range(n) if val[k] is None]
        if not free:
            return True
        k = free[0]
        for x in (0, 1):
            trail = []
            if setv((k, 0), x, trail) and prop([k], trail) and rec():
                return True
            for kk in trail:
                val[kk] = None
        return False

    if not rec():
        return None
    return {U: get(var[U]) for U in fam}


def check_state(fam, s):
    if s.get(FULL) != 1:
        return False
    for U in fam:
        for W in fam:
            if sub(U, fam[W]):
                T = ssum(U, W)
                if T in fam and s[T] != s[U] + s[W]:
                    return False
    return True


def crit_lattice(fam):
    P = [U for U in fam if popcount(U) == 4]
    for p, q in itertools.combinations(P, 2):
        if ssum(p, q) not in fam and sum(1 for r in P if sub(r, fam[p] & fam[q])) > 1:
            return False
    return True


def crit_oml(fam):
    P = [U for U in fam if popcount(U) == 4]
    Ps = set(P)
    for l in fam:
        if popcount(l) == 16:
            for p in P:
                if sub(p, l) and (l & fam[p]) not in Ps:
                    return False
    for p, q in itertools.combinations(P, 2):
        if sub(p, fam[q]):
            w = fam[p] & fam[q]
            if w not in fam and not any(sub(r, w) for r in P):
                return False
    return True


# ================================================================== Theorem 1: the compatibility graph
def supp(t):
    return frozenset(i for i in range(4) if t[i])


PT_T = {ptm(t): t for t in PTS}
HYP_A = {}
for a in PTS:
    HYP_A[sum(1 << v for v in range(NV) if dot(a, vt(v)) == 0)] = a
ph_def = set((p, h) for p in POINTS for h in HYPS if p & h == ZERO and compatible_with(B16, p, h))
ph_crit = set((p, h) for p in POINTS for h in HYPS
              if supp(PT_T[p]) == supp(HYP_A[h]) and dot(HYP_A[h], PT_T[p]) != 0 and p not in B16)
ok(ph_def == ph_crit and len(ph_def) == 828,
   "828 admissible point-hyperplane pairs; criterion supp p = supp a, a.p != 0 agrees with the definition")
cnt = {}
for p, h in ph_def:
    s = len(supp(PT_T[p]))
    cnt[s] = cnt.get(s, 0) + 1
ok(cnt == {2: 36, 3: 252, 4: 540}, "point-hyperplane pairs by support size: 2: 36, 3: 252, 4: 540")


def EZ(l):
    return (frozenset(i for i in range(4) if sub(EM[i], l)), frozenset(i for i in range(4) if sub(l, HM[i])))


ll_def = set()
for a_, l in enumerate(LINES):
    for m in LINES[a_ + 1:]:
        if l & m == ZERO and compatible_with(B16, l, m):
            ll_def.add((l, m))
ll_crit = set()
for a_, l in enumerate(LINES):
    El, Zl = EZ(l)
    for m in LINES[a_ + 1:]:
        Em, Zm = EZ(m)
        if l not in B16 and m not in B16 and l & m == ZERO and El == Zm and Em == Zl:
            ll_crit.add((l, m))
ok(ll_def == ll_crit and len(ll_def) == 21051,
   "21051 admissible line pairs; criterion l n m = 0, E(l) = Z(m), E(m) = Z(l) agrees with the definition")
ltypes = {}
for l in LINES:
    if l not in B16:
        El, Zl = EZ(l)
        ltypes[(len(Zl), len(El))] = ltypes.get((len(Zl), len(El)), 0) + 1
ok(ltypes == {(1, 1): 36, (1, 0): 36, (0, 1): 36, (0, 0): 243},
   "non-coordinate lines by (|Z|, |E|): (1,1) 36, (1,0) 36, (0,1) 36, (0,0) 243")
ptypes = {}
for l, m in ll_def:
    k = tuple(sorted([(len(EZ(l)[1]), len(EZ(l)[0])), (len(EZ(m)[1]), len(EZ(m)[0]))]))
    ptypes[k] = ptypes.get(k, 0) + 1
ok(ptypes == {((1, 1), (1, 1)): 36, ((0, 1), (1, 0)): 252, ((0, 0), (0, 0)): 20763},
   "line pairs by types: 36 + 252 + 20763")
PH = sorted(ph_def)
LL = sorted(ll_def)
# point-hyperplane / point-hyperplane edges, by the criterion and by the definition
e1c = e1d = 0
for i in range(len(PH)):
    p, h = PH[i]
    fam1 = dict(B16)
    fam1[p] = h
    fam1[h] = p
    for j in range(i + 1, len(PH)):
        q, k = PH[j]
        if p != q and h != k and sub(p, k) == sub(q, h):
            e1c += 1
        if compatible_with(fam1, q, k):
            e1d += 1
ok(e1c == e1d == 204714, "204714 point-hyperplane/point-hyperplane edges (criterion and definition)")
# point-hyperplane / line-pair edges: (p in l <=> m in h) and (p in m <=> l in h), counted with bitsets
nl = len(LL)
first = {}
second = {}
for v, (l, m) in enumerate(LL):
    first[l] = first.get(l, 0) | 1 << v
    second[m] = second.get(m, 0) | 1 << v
ALLV = (1 << nl) - 1
through = {p: [l for l in LINES if sub(p, l)] for p in POINTS}
inside = {h: [l for l in LINES if sub(l, h)] for h in HYPS}
e2 = 0
for p, h in PH:
    A1 = B1 = C1 = D1 = 0
    for l in through[p]:
        A1 |= first.get(l, 0)       # p in l (first line)
        C1 |= second.get(l, 0)      # p in m (second line)
    for l in inside[h]:
        B1 |= second.get(l, 0)      # m in h
        D1 |= first.get(l, 0)       # l in h
    e2 += popcount(ALLV & ~(A1 ^ B1) & ~(C1 ^ D1))
ok(e2 == 13143348, "13143348 point-hyperplane/line-pair edges (criterion)")
# the criterion against the definition on random pairs of the two kinds
rng0 = random.Random(4)
agree2 = 0
for _ in range(4000):
    p, h = rng0.choice(PH)
    l, m = rng0.choice(LL)
    fam1 = dict(B16)
    fam1[p], fam1[h] = h, p
    agree2 += compatible_with(fam1, l, m) == (sub(p, l) == sub(m, h) and sub(p, m) == sub(l, h))
ok(agree2 == 4000, "the criterion agrees with the definition on 4000 random point-hyperplane/line-pair pairs")
if FULLRUN:
    e2d = 0
    for p, h in PH:
        TP, IH = set(through[p]), set(inside[h])
        for l, m in LL:
            if ((l in TP) == (m in IH)) and ((m in TP) == (l in IH)):
                e2d += 1
    ok(e2d == 13143348, "FULL: the same count by testing every pair directly")
deg = {}
for l, m in LL:
    deg[l] = deg.get(l, 0) + 1
    deg[m] = deg.get(m, 0) + 1
e3a = nl * (nl - 1) // 2 - sum(d * (d - 1) // 2 for d in deg.values())
e3b = sum(nl - 1 - (deg[l] - 1) - (deg[m] - 1) for l, m in LL) // 2
ok(e3a == e3b == 218032785, "218032785 line-pair/line-pair edges (pairs sharing no line; two counts)")
ok(e1c + e2 + e3a == 231380847 and len(PH) + len(LL) == 21879,
   "compatibility graph: 21879 vertices, 231380847 edges")

# ================================================================== Proposition 2: the two forms
FORMS = {}
for name, herm in (("H", True), ("S", False)):
    good = [p for p in PTS if form(p, p, herm)]
    G = len(good)
    gm = [ptm(p) for p in good]
    gid = {m: i for i, m in enumerate(gm)}
    pm_perp = {U: perp(U, herm) for U in SUBS}
    NP = [U for U in SUBS if U & pm_perp[U] == ZERO]
    orth = [[form(p, q, herm) == 0 for q in good] for p in good]
    frames = [c for c in itertools.combinations(range(G), 4) if all(orth[a][b] for a, b in itertools.combinations(c, 2))]
    E = [gid[EM[i]] for i in range(4)]
    f0 = frames.index(tuple(sorted(E)))
    nd = [l for l in LINES if l & pm_perp[l] == ZERO]
    lpairs = []
    for l in nd:
        m = pm_perp[l]
        if l < m:
            sides = []
            for X in (l, m):
                on = [i for i in range(G) if sub(gm[i], X)]
                sides.append([(a, b) for a, b in itertools.combinations(on, 2) if orth[a][b]])
            lpairs.append((l, m, sides[0], sides[1], l in B16))
    FORMS[name] = dict(herm=herm, good=good, G=G, gm=gm, gid=gid, perp=pm_perp, NP=NP, orth=orth,
                       frames=frames, E=E, f0=f0, lpairs=lpairs)
H_, S_ = FORMS["H"], FORMS["S"]
ok([sum(1 for U in H_["NP"] if popcount(U) == 4 ** d) for d in range(5)] == [1, 40, 240, 40, 1]
   and len(H_["frames"]) == 40, "Hermitian: N(perp) has 1 + 40 + 240 + 40 + 1 = 322 elements, 40 frames")
ok([sum(1 for U in S_["NP"] if popcount(U) == 4 ** d) for d in range(5)] == [1, 64, 272, 64, 1]
   and len(S_["frames"]) == 160, "bilinear: N(perp) has 1 + 64 + 272 + 64 + 1 = 402 elements, 160 frames")
ok(all(len(a) == 1 and len(b) == 1 for l, m, a, b, c in H_["lpairs"]) and len(H_["lpairs"]) == 120,
   "Hermitian: 120 perp pairs of nondegenerate lines, each line with exactly one orthogonal pair")
prof = {}
for l, m, a, b, c in S_["lpairs"]:
    k = tuple(sorted((len(a), len(b)), reverse=True))
    prof[k] = prof.get(k, 0) + 1
ok(prof == {(2, 2): 120, (2, 0): 16}, "bilinear: 136 perp pairs, 120 of profile (2,2) and 16 of profile (2,0)")

# the polarities extending the coordinate complement: diagonal reflexive sesquilinear forms
REFL = []
for herm in (False, True):
    for c in [(1,) + t for t in itertools.product((1, 2, 3), repeat=3)]:
        if all((form(p, q, herm, c) == 0) == (form(q, p, herm, c) == 0) for p in PTS for q in PTS):
            REFL.append((herm, c))
ok(len(REFL) == 28 and sum(1 for h, c in REFL if h) == 1,
   "28 diagonal reflexive forms up to a scalar (27 bilinear, 1 Hermitian)")
conj_ok = True
for herm, c in REFL:
    if herm:
        continue
    d = [next(x for x in (1, 2, 3) if MUL[MUL[x][x]][ci] == 1) for ci in c]
    for p in PTS:
        for q in PTS:
            dp = tuple(MUL[d[i]][p[i]] for i in range(4))
            dq = tuple(MUL[d[i]][q[i]] for i in range(4))
            if (form(dp, dq, False, c) == 0) != (form(p, q, False) == 0):
                conj_ok = False
ok(conj_ok, "each bilinear S_c is carried to S by a diagonal map, which fixes every member of B16")


# ================================================================== Theorems 5 and 6: frames
def colour_dfs(frs, npts):
    """exact-one assignment by choosing the frame with fewest free points"""
    of = [[] for _ in range(npts)]
    for k, f in enumerate(frs):
        for p in f:
            of[p].append(k)
    val = {}

    def rec():
        best = None
        for f in frs:
            ones = sum(1 for p in f if val.get(p) == 1)
            free = [p for p in f if p not in val]
            if ones > 1 or (ones == 0 and not free):
                return False
            if ones == 0 and (best is None or len(free) < len(best)):
                best = free
        if best is None:
            return True
        for p in best:
            saved = [p]
            val[p] = 1
            for q in best:
                if q != p:
                    val[q] = 0
                    saved.append(q)
            bad = False
            for k in of[p]:
                for q in frs[k]:
                    if q != p:
                        if val.get(q) == 1:
                            bad = True
                        elif q not in val:
                            val[q] = 0
                            saved.append(q)
            if not bad and rec():
                return True
            for q in saved:
                del val[q]
        return False

    return rec()


def colour_points(frs, npts):
    """exact-one assignment by assigning points in a fixed order (second, independent method)"""
    pts = sorted(set(p for f in frs for p in f))
    last = {}
    for k, f in enumerate(frs):
        last.setdefault(max(pts.index(p) for p in f), []).append(k)
    of = {p: [k for k, f in enumerate(frs) if p in f] for p in pts}
    ones = [0] * len(frs)

    def rec(i):
        if i == len(pts):
            return True
        p = pts[i]
        for v in (0, 1):
            if v:
                for k in of[p]:
                    ones[k] += 1
            good = all(ones[k] <= 1 for k in of[p]) and all(ones[k] == 1 for k in last.get(i, []))
            if good and rec(i + 1):
                return True
            if v:
                for k in of[p]:
                    ones[k] -= 1
        return False

    return rec(0)


def gf2_solvable(rows, ncols, target):
    """is there y with sum_j rows[j] * y_j = target over GF(2)?  rows: list of column-bitmasks"""
    basis = {}
    for r in rows:
        x = r
        while x:
            h = x.bit_length() - 1
            if h in basis:
                x ^= basis[h]
            else:
                basis[h] = x
                break
    x = target
    while x:
        h = x.bit_length() - 1
        if h not in basis:
            return False, len(basis)
        x ^= basis[h]
    return True, len(basis)


for name in ("H", "S"):
    D = FORMS[name]
    rows = [sum(1 << k for k, f in enumerate(D["frames"]) if p in f) for p in range(D["G"])]
    solv, rank = gf2_solvable(rows, len(D["frames"]), (1 << len(D["frames"])) - 1)
    ok(solv, f"{name}: some point set meets every frame an odd number of times, so no odd set of frames "
             f"covers every point an even number of times (GF(2) rank {rank})")

Hd = FORMS["H"]
G, frames, orth = Hd["G"], Hd["frames"], Hd["orth"]
ok(all(sum(1 for q in f if orth[p][q]) == 1 for f in frames for p in range(G) if p not in f)
   and all(sum(1 for f in frames if p in f and q in f) == 1 for p, q in itertools.combinations(range(G), 2) if orth[p][q])
   and all(sum(1 for f in frames if p in f) == 4 for p in range(G)),
   "Hermitian frames: 4 per point, one through each orthogonal pair, and a point off a frame is orthogonal "
   "to exactly one of its points (generalized quadrangle of order (3,3))")

UNCOL = {
    "H": "0001-0010-0100-1000 0001-1130-1220-1310 0010-1101-1203-1302 0010-1103-1202-1301 0100-1012-1021-1033 "
         "0100-1013-1022-1031 0111-1033-1303-1330 0112-1012-1102-1110 0112-1023-1203-1220 0113-0122-0131-1000 "
         "0113-1032-1302-1330 0121-1013-1303-1310 0121-1021-1101-1120 0122-1011-1301-1310 0122-1022-1102-1120 "
         "0122-1033-1203-1230 0123-1023-1103-1120 0123-1031-1201-1230 0131-1012-1202-1210 0132-1013-1203-1210 "
         "0132-1032-1102-1130 0133-1011-1201-1210 0133-1022-1302-1320",
    "S": "0001-0010-0100-1000 0001-0100-1020-1030 0001-1030-1120-1220 0010-1002-1103-1303 0012-0013-1200-1300 "
         "0012-1213-1232-1300 0102-0113-0133-1000 0102-0133-1113-1332 0102-1113-1123-1201 0113-1121-1211-1220 "
         "0120-0131-0133-1000 0120-0133-1131-1323 0120-1130-1211-1213 0131-0133-1120-1310 0131-1112-1202-1211 "
         "1002-1103-1323-1333 1020-1130-1332-1333 1030-1121-1123-1220 1102-1120-1222-1311 1112-1121-1211-1333 "
         "1113-1131-1222-1311 1200-1310-1332-1333 1201-1222-1232-1300 1211-1213-1220-1300",
}
for name, txt in UNCOL.items():
    D = FORMS[name]
    pid = {p: i for i, p in enumerate(D["good"])}
    frs = [tuple(sorted(pid[uncode(x)] for x in w.split("-"))) for w in txt.split()]
    fs = set(D["frames"])
    ok(all(f in fs for f in frs) and D["frames"][D["f0"]] in frs and len(set(frs)) == len(frs)
       and not colour_dfs(frs, D["G"]) and not colour_points(frs, D["G"]),
       f"{name}: an explicit set of {len(frs)} frames containing the coordinate frame has no exact-one "
       f"assignment (two search orders)")


def enumerate_bad(frames, G, f0, k, fix=None):
    """all bad-frame sets (as bitmasks) of assignments with the coordinate frame exact-one and <= k bad frames;
    fix: optional dict point -> value"""
    fix = fix or {}
    of = [[] for _ in range(G)]
    for j, f in enumerate(frames):
        for p in f:
            of[p].append(j)
    order, seen = [], set()
    for f in [frames[f0]] + frames:
        for p in f:
            if p not in seen:
                seen.add(p)
                order.append(p)
    pos = {p: i for i, p in enumerate(order)}
    closes = [[] for _ in range(G)]
    for j, f in enumerate(frames):
        closes[max(pos[p] for p in f)].append(j)
    ones = [0] * len(frames)
    out = set()

    def rec(i, nb, bm):
        if i == G:
            out.add(bm)
            return
        p = order[i]
        for v in ((fix[p],) if p in fix else (0, 1)):
            if v:
                for j in of[p]:
                    ones[j] += 1
            nb2, bm2 = nb, bm
            for j in of[p]:
                if v and ones[j] == 2:
                    nb2 += 1
                    bm2 |= 1 << j
            for j in closes[i]:
                if ones[j] == 0:
                    nb2 += 1
                    bm2 |= 1 << j
            if not (bm2 >> f0 & 1) and nb2 <= k:
                rec(i + 1, nb2, bm2)
            if v:
                for j in of[p]:
                    ones[j] -= 1

    rec(0, 0, 0)
    return out


badH = enumerate_bad(Hd["frames"], Hd["G"], Hd["f0"], 5)
ok(len(badH) == 36 and all(popcount(b) == 4 for b in badH),
   "Hermitian: every assignment with the coordinate frame exact-one has at least 4 bad frames; exactly 36 "
   "bad-frame sets of size 4 occur, and none of size 5")
kS = 14 if FULLRUN else 10
# the axis permutations preserve S and the coordinate frame, so the value 1 may be put on e_1
badS = enumerate_bad(S_["frames"], S_["G"], S_["f0"], kS, {e: int(j == 0) for j, e in enumerate(S_["E"])})
ok(not badS, f"bilinear: every assignment with the coordinate frame exact-one has more than {kS} bad frames"
             + ("" if FULLRUN else " (--full: more than 14)"))


# ================================================================== Theorems 2 to 4 against the definitions
def model_has_state(fam):
    """Theorem 4: values t on points and x on line pairs with t(p) + t(q) = x(p + q) for conjugate p, q"""
    P = sorted(U for U in fam if popcount(U) == 4)
    L = sorted(U for U in fam if popcount(U) == 16 and U < fam[U])
    lv = {}
    for k, l in enumerate(L):
        lv[l] = (k, 0)
        lv[fam[l]] = (k, 1)
    nP = len(P)
    cons = []
    for a, b in itertools.combinations(range(nP), 2):
        if sub(P[a], fam[P[b]]):
            l = ssum(P[a], P[b])
            if l in lv:
                k, f = lv[l]
                cons.append((a, b, nP + k, f))
    nv = nP + len(L)
    nb = [[] for _ in range(nv)]
    for c in cons:
        for v in c[:3]:
            nb[v].append(c)
    order, placed, score = [], set(), [0] * nv
    rest = set(range(nv))
    while rest:
        v = max(rest, key=lambda u: (score[u], len(nb[u]), -u))
        rest.discard(v)
        order.append(v)
        placed.add(v)
        for c in nb[v]:
            for u in c[:3]:
                if u not in placed:
                    score[u] += 1
    pos = {v: i for i, v in enumerate(order)}
    at = [[] for _ in range(nv)]
    for c in cons:
        at[max(pos[c[0]], pos[c[1]], pos[c[2]])].append(c)
    val = [None] * nv

    def rec(i):
        if i == nv:
            return True
        v = order[i]
        for x in (0, 1):
            val[v] = x
            if all(val[a] + val[b] == (val[k] ^ f) for a, b, k, f in at[i]) and rec(i + 1):
                return True
        val[v] = None
        return False

    return rec(0)


rng = random.Random(119)


def random_family(kind):
    fam = dict(B16)
    if kind in ("H", "S"):
        D = FORMS[kind]
        dp, dl = rng.random() * 0.45, rng.random()
        for i in range(D["G"]):
            if D["gm"][i] not in fam and rng.random() < dp:
                fam[D["gm"][i]] = D["perp"][D["gm"][i]]
                fam[D["perp"][D["gm"][i]]] = D["gm"][i]
        for l, m, a, b, c in D["lpairs"]:
            if not c and rng.random() < dl:
                fam[l], fam[m] = m, l
        return fam
    if kind in ("HF", "SF"):
        D = FORMS[kind[0]]
        frs = rng.sample(D["frames"], rng.randint(1, 6))
        pts = set(p for f in frs for p in f)
        for i in pts:
            if D["gm"][i] not in fam:
                fam[D["gm"][i]] = D["perp"][D["gm"][i]]
                fam[D["perp"][D["gm"][i]]] = D["gm"][i]
        for l, m, a, b, c in D["lpairs"]:
            on = set(x for pr in a + b for x in pr)
            if not c and on & pts and rng.random() < 0.9:
                fam[l], fam[m] = m, l
        return fam
    nph, nll = rng.randint(0, 30), rng.randint(0, 40)
    cand = [("p", x) for x in rng.sample(PH, 600)] + [("l", x) for x in rng.sample(LL, 600)]
    rng.shuffle(cand)
    a = b = 0
    for typ, (A, Ac) in cand:
        if (typ == "p" and a >= nph) or (typ == "l" and b >= nll):
            continue
        if compatible_with(fam, A, Ac):
            fam[A], fam[Ac] = Ac, A
            if typ == "p":
                a += 1
            else:
                b += 1
    return fam


agree = {"lattice": 0, "oml": 0, "state": 0, "oml_true": 0, "lattice_false": 0, "no_state": 0}
NT = 120 if FULLRUN else 36
for it in range(NT):
    fam = random_family(["H", "S", "HF", "SF", "G", "G"][it % 6])
    assert is_compatible(fam)
    pos_ = Poset(fam)
    lat = pos_.is_lattice()
    oml = pos_.is_oml()
    st_ = find_state(fam)
    if st_ is not None:
        assert check_state(fam, st_)
    agree["lattice"] += lat == crit_lattice(fam)
    agree["oml"] += oml == (crit_lattice(fam) and crit_oml(fam))
    agree["state"] += (st_ is not None) == model_has_state(fam)
    agree["oml_true"] += oml
    agree["lattice_false"] += not lat
    agree["no_state"] += st_ is None
ok(agree["lattice"] == agree["oml"] == agree["state"] == NT,
   f"Theorems 2 to 4 agree with the definitions on {NT} random compatible families "
   f"({agree['oml_true']} orthomodular, {agree['lattice_false']} not lattices, {agree['no_state']} without a state)")


# two families without a state: the points and split lines of the explicit uncolourable frame sets
for name, txt in UNCOL.items():
    D = FORMS[name]
    pid = {p: i for i, p in enumerate(D["good"])}
    frs = [set(pid[uncode(x)] for x in w.split("-")) for w in txt.split()]
    fam = dict(B16)
    for fr in frs:
        for i in fr:
            fam[D["gm"][i]], fam[D["perp"][D["gm"][i]]] = D["perp"][D["gm"][i]], D["gm"][i]
    for l, m, a, b, c in D["lpairs"]:
        if any(set(x) | set(y) in frs for x in a for y in b):
            fam[l], fam[m] = m, l
    pos_ = Poset(fam)
    ok(is_compatible(fam) and find_state(fam) is None and not model_has_state(fam)
       and pos_.is_lattice() == crit_lattice(fam) and pos_.is_oml() == (crit_lattice(fam) and crit_oml(fam)),
       f"{name}: the {len(fam)}-element family of the points and split lines of the {len(frs)} frames has no "
       f"two-valued state, by the definition and by Theorem 4")


# ================================================================== Theorem 7: perp-closed families with a state
STAR = 2


def deficit_search(D, budget, fix):
    """all-or-nothing search for values 0, 1, STAR (STAR = point left out) with deficit <= budget;
    deficit = (#points left out) + (#non-coordinate line pairs whose equations are unsolvable)"""
    G = D["G"]
    lp = [(a, b, c) for l, m, a, b, c in D["lpairs"]]
    occ = [[] for _ in range(G)]
    for k, (Al, Am, c) in enumerate(lp):
        for side, A in ((0, Al), (1, Am)):
            for a, b in A:
                occ[a].append((k, side, b))
                occ[b].append((k, side, a))
    placed = list(fix)
    rest = [p for p in range(G) if p not in fix]
    score = [0] * G
    for p in placed:
        for k, s, q in occ[p]:
            score[q] += 1
    while rest:
        p = max(rest, key=lambda q: (score[q], -q))
        rest.remove(p)
        placed.append(p)
        for k, s, q in occ[p]:
            score[q] += 1
    order = placed
    val = [None] * G
    req = [None] * len(lp)
    coordflag = [c for (a, b, c) in lp]
    state = {"stars": 0, "dead": 0}
    E = set(D["E"])

    def assign(p, v):
        val[p] = v
        undo = []
        if v == STAR:
            state["stars"] += 1
            return True, undo
        good_ = True
        for k, side, q in occ[p]:
            w = val[q]
            if w is None or w == STAR:
                continue
            x = (v + w) if side == 0 else 1 - (v + w)
            old = req[k]
            if old == "D":
                continue
            if x not in (0, 1) or (old is not None and old != x):
                undo.append((k, old))
                req[k] = "D"
                state["dead"] += 1
                if coordflag[k]:
                    good_ = False
            elif old is None:
                undo.append((k, old))
                req[k] = x
        return good_, undo

    def unassign(p, undo):
        if val[p] == STAR:
            state["stars"] -= 1
        for k, old in reversed(undo):
            if req[k] == "D":
                state["dead"] -= 1
            req[k] = old
        val[p] = None

    def rec(i):
        if state["stars"] + state["dead"] > budget:
            return None
        if i == G:
            return list(val)
        p = order[i]
        opts = (fix[p],) if p in fix else ((0, 1) if p in E else (0, 1, STAR))
        for v in opts:
            g_, undo = assign(p, v)
            r = rec(i + 1) if g_ else None
            unassign(p, undo)
            if r is not None:
                return r
        return None

    return rec(0)


def family_from_values(D, val):
    fam = dict(B16)
    for i in range(D["G"]):
        if val[i] != STAR:
            fam[D["gm"][i]] = D["perp"][D["gm"][i]]
            fam[D["perp"][D["gm"][i]]] = D["gm"][i]
    for l, m, a, b, c in D["lpairs"]:
        xs = set()
        for x, y in a:
            if val[x] != STAR and val[y] != STAR:
                xs.add(val[x] + val[y])
        for x, y in b:
            if val[x] != STAR and val[y] != STAR:
                xs.add(1 - val[x] - val[y])
        if len(xs) <= 1 and xs <= {0, 1}:
            fam[l], fam[m] = m, l
    return fam


def perp_closed_check(D, fam):
    return (is_compatible(fam) and all(fam[U] == D["perp"][U] for U in fam)
            and all(U & D["perp"][U] == ZERO for U in fam))


for name, nN in (("H", 322), ("S", 402)):
    D = FORMS[name]
    ok(2 + 2 * D["G"] + 2 * len(D["lpairs"]) == nN, f"{name}: |N(perp)| = 2 + 2*{D['G']} + 2*{len(D['lpairs'])} = {nN}")
fixH = {e: (1 if j == 0 else 0) for j, e in enumerate(H_["E"])}
fixS = {e: (1 if j == 0 else 0) for j, e in enumerate(S_["E"])}
ok(deficit_search(H_, 3, fixH) is None,
   "Hermitian: no perp-closed subfamily of N(perp) containing B16 with a state has deficit <= 3")
EX = {
    "H": ("1031 1103 1203 1303", "1000 1021 1022 1032 1110 1210 1310"),
    "S": ("0012 0111 1012 1013 1021 1101 1103 1110 1200 1201 1220 1222 1300 1303",
          "0010 0112 0130 0133 1020 1112 1210 1213 1321 1322"),
}
for name, (stars, ones) in EX.items():
    D = FORMS[name]
    pid = {p: i for i, p in enumerate(D["good"])}
    val = [0] * D["G"]
    for w in stars.split():
        val[pid[uncode(w)]] = STAR
    for w in ones.split():
        val[pid[uncode(w)]] = 1
    fam = family_from_values(D, val)
    s = find_state(fam)
    size = len(fam)
    ok(perp_closed_check(D, fam) and s is not None and check_state(fam, s) and not Poset(fam).is_lattice(),
       f"{name}: an explicit perp-closed subfamily with {size} elements has a two-valued state (not a lattice)")
    if name == "H":
        ok(size == 314, "Hermitian: hence the largest such family has 322 - 2*4 = 314 elements")
    else:
        ok(size == 374, "bilinear: 374 elements, deficit 14")
bS = 5 if FULLRUN else 4
ok(deficit_search(S_, bS, fixS) is None,
   f"bilinear: no such subfamily has deficit <= {bS}" + ("" if FULLRUN else " (--full: <= 5, so at most 390 elements)"))


# ================================================================== Theorem 8: orthomodular perp-closed families
def free_of_lonely(D, Pset, l_sides):
    return all((x in Pset) == (y in Pset) for side in l_sides for x, y in side)


for name, size_ in (("H", 178), ("S", 202)):
    D = FORMS[name]
    Pset = set(D["E"])
    fam = dict(B16)
    for l, m, a, b, c in D["lpairs"]:
        if c or free_of_lonely(D, Pset, (a, b)):
            fam[l], fam[m] = m, l
    s = find_state(fam)
    ok(len(fam) == size_ and perp_closed_check(D, fam) and Poset(fam).is_oml() and s is not None and check_state(fam, s)
       and crit_lattice(fam) and crit_oml(fam),
       f"{name}: the orthomodular perp-closed family on the coordinate points has {size_} elements and a state")

# bilinear upper bound: tangent pairs, spectral gap of the orthogonality graph, cut counting
SD = FORMS["S"]
gS, GS = SD["gm"], SD["G"]
tpairs, seen_ = [], set()
for U in LINES:
    if U in seen_:
        continue
    W = SD["perp"][U]
    if U & W == ZERO:
        continue
    seen_.update((U, W))
    a = [i for i in range(GS) if sub(gS[i], U)]
    b = [i for i in range(GS) if sub(gS[i], W)]
    if a and b:
        tpairs.append((a, b))
inc = [0] * GS
for a, b in tpairs:
    for x in a + b:
        inc[x] += 1
ok(len(tpairs) == 40 and all(len(a) == len(b) == 4 for a, b in tpairs) and set(inc) == {5},
   "bilinear: 40 pairs {T, T^perp} of tangent lines with 4 non-isotropic points each; every such point lies on 5")


def tangent_min_removed(maxQ):
    """is there Q (no coordinate point), |Q| <= maxQ, with >= 3 points of Q on one line of every tangent pair?"""
    Es = set(SD["E"])
    order = []
    for a, b in tpairs:
        for x in a + b:
            if x not in Es and x not in order:
                order.append(x)
    val = {}

    def bound(nq):
        need = 0
        for a, b in tpairs:
            qa = sum(1 for x in a if val.get(x) == 1)
            ua = sum(1 for x in a if x not in Es and x not in val)
            qb = sum(1 for x in b if val.get(x) == 1)
            ub = sum(1 for x in b if x not in Es and x not in val)
            if qa >= 3 or qb >= 3:
                continue
            if qa + ua < 3 and qb + ub < 3:
                return None
            need += min(3 - qa if qa + ua >= 3 else 99, 3 - qb if qb + ub >= 3 else 99)
        return nq + (need + 4) // 5

    def rec(i, nq):
        lb_ = bound(nq)
        if lb_ is None or lb_ > maxQ:
            return False
        if i == len(order):
            return True
        x = order[i]
        for v in (1, 0):
            val[x] = v
            if rec(i + 1, nq + v):
                return True
            del val[x]
        return False

    return rec(0, 0)


def tangent_max_points(target):
    """second method: is there P (all coordinate points) with |P| >= target and, for every tangent pair,
    at most one point of P on one of its lines?"""
    st_ = [None] * GS
    for e in SD["E"]:
        st_[e] = 1
    order = [x for x in range(GS) if x not in SD["E"]]

    def bound():
        tot = 0
        for a, b in tpairs:
            ai = sum(1 for x in a if st_[x] == 1)
            af = sum(1 for x in a if st_[x] is None)
            bi = sum(1 for x in b if st_[x] == 1)
            bf = sum(1 for x in b if st_[x] is None)
            best = -1
            if bi <= 1:
                best = max(best, ai + af + min(1, bi + bf))
            if ai <= 1:
                best = max(best, bi + bf + min(1, ai + af))
            if best < 0:
                return -1
            tot += best
        return tot

    def rec(i):
        if bound() < 5 * target:
            return False
        if i == len(order):
            return True
        x = order[i]
        for v in (1, 0):
            st_[x] = v
            if rec(i + 1):
                return True
        st_[x] = None
        return False

    return rec(0)


ok(not tangent_min_removed(26) and not tangent_max_points(38),
   "bilinear: an orthomodular perp-closed family has at most 37 points (two searches)")
if FULLRUN:
    ok(not tangent_min_removed(28), "FULL: at most 35 points")
AS = [[1 if (i != j and SD["orth"][i][j]) else 0 for j in range(GS)] for i in range(GS)]


def mmul(X, Y):
    Yt = list(zip(*Y))
    return [[sum(a * b for a, b in zip(r, c)) for c in Yt] for r in X]


def shift(X, c):
    return [[X[i][j] + (c if i == j else 0) for j in range(len(X))] for i in range(len(X))]


Zm = mmul(mmul(shift(AS, -16), shift(AS, -4)), mmul(AS, shift(AS, 4)))
comp_, stk = {0}, [0]
while stk:
    u = stk.pop()
    for v in range(GS):
        if AS[u][v] and v not in comp_:
            comp_.add(v)
            stk.append(v)
ok(all(v == 0 for r in Zm for v in r) and len(comp_) == GS and all(sum(r) == 16 for r in AS),
   "bilinear: the orthogonality graph of the 64 points is 16-regular and connected with eigenvalues in "
   "{16, 4, 0, -4}, so its Laplacian has spectral gap 12")
ok(sorted(set(len(a) + len(b) for l, m, a, b, c in SD["lpairs"])) == [2, 4],
   "bilinear: each perp line pair carries 2 or 4 orthogonal pairs of points")
worst = max(n + 136 - (-(-(-(-12 * n * (64 - n) // 64)) // 4)) for n in range(5, 38))
ok(worst == 127, "bilinear: for 5 <= |P| <= 37, |P| + 136 - ceil(ceil(12|P|(64-|P|)/64)/4) <= 127, so an "
                 "orthomodular perp-closed family has at most 2 + 2*127 = 256 elements")


# ================================================================== Theorem 9: a family that is not a restriction
free = [l for l in LINES if not any(sub(e, l) for e in EM) and not any(sub(l, h) for h in HM)]
# a matching of skew pairs: greedy, then augmenting paths u - a = b - v of length three
nfree = len(free)
adjF = [[j for j in range(nfree) if j != i and free[i] & free[j] == ZERO] for i in range(nfree)]
mate = [-1] * nfree
for i in range(nfree):
    if mate[i] == -1:
        for j in adjF[i]:
            if mate[j] == -1:
                mate[i], mate[j] = j, i
                break
improved = True
while improved:
    improved = False
    for u in range(nfree):
        if mate[u] != -1:
            continue
        for a in adjF[u]:
            b = mate[a]
            if b == -1:
                mate[u], mate[a] = a, u
                improved = True
                break
            v = next((v for v in adjF[b] if mate[v] == -1 and v != u), None)
            if v is not None:
                mate[u], mate[a], mate[b], mate[v] = a, u, v, b
                improved = True
                break
match = [(free[i], free[mate[i]]) for i in range(nfree) if mate[i] > i]
famF = dict(B16)
for l, m in match:
    famF[l], famF[m] = m, l
ok(len(free) == 243 and len(match) == 121 and len(famF) == 258,
   "243 lines with no coordinate point in no coordinate hyperplane; a matching of 121 skew pairs; 258 elements")
posF = Poset(famF)
sF = find_state(famF)
ok(is_compatible(famF) and posF.is_oml() and sF is not None and check_state(famF, sF),
   "the 258-element family is compatible and an orthomodular lattice with a two-valued state")
inst = 0
for U in famF:
    for W in famF:
        if U != ZERO and W != ZERO and sub(U, famF[W]) and ssum(U, W) in famF:
            inst += 1
            assert (U in B16 and W in B16) or W == famF[U]
ok(inst == 292, "its 292 instances of additivity lie in B16 or are U + U' = V, so it has 4 * 2^121 states")
ok(all(any(perp(l, herm, c) != m for l, m in match) for herm, c in REFL),
   "it is the restriction of none of the 28 polarities extending the coordinate complement")


# ================================================================== Theorem 6: lower bounds for m_H and m_S
# Stored data.  An assignment of the non-isotropic points is a hexadecimal number whose bit i is the value
# of the i-th point in the order of the labels (the order of D["good"]).  LB_H_DATA: Hermitian assignments,
# exact-one on the coordinate frame.  LB_S_DATA: bilinear assignments, each with one rational weight for
# its orbit, as "hex:weight".
H_LB = 22
LB_H_DATA = (
    'c83804b000 c10181b100 e051131008 2824283420 6456101208 e064083020 a0410b7000 6041897008 1a2c003420 '
    '4d04a8f000 50c11b1000 407c309000 c06488b000 c030449000 51c1191080 407428b000 5101505090 4030649090 '
    '4420e49000 c15c10d000 60c4981028 c020c0b180 831044d400 61044d008 c9110002c4 '
)
S_LB = 6
LB_S_DATA = (
    '62308018c8004c50:1/100 4240945084025045:1/500 a610801048084e50:27/500 49241a0401630088:57/1000 '
    '4b8006640045290:1/1000 600410820630b08a:3/500 ea5444040c30800:19/1000 804084009908246d:21/500 '
    '9b4006346210080:7/500 9b5006246250080:11/1000 '
)


def group_point_perms(D):
    gid = {p: i for i, p in enumerate(D["good"])}
    perms = set()
    for sig in itertools.permutations(range(4)):
        for d in itertools.product((1, 2, 3), repeat=4):
            if not D["herm"] and len(set(d)) > 1:
                continue
            for frob in (0, 1):
                img = []
                for p in D["good"]:
                    x = tuple(CONJ[c] for c in p) if frob else p
                    img.append(gid[normalise(tuple(MUL[d[i]][x[sig[i]]] for i in range(4)))])
                perms.add(tuple(img))
    return sorted(perms)


def frame_group(D):
    PPm = group_point_perms(D)
    fidx = {f: k for k, f in enumerate(D["frames"])}
    return [tuple(fidx[tuple(sorted(pp[x] for x in f))] for f in D["frames"]) for pp in PPm]


def bad_mask_of(D, t):
    return sum(1 << j for j, f in enumerate(D["frames"]) if sum(t[p] for p in f) != 1)


def unhex(D, h):
    v = int(h, 16)
    return [v >> i & 1 for i in range(D["G"])]


FGH = frame_group(H_)
FGS = frame_group(S_)
ok(len(FGH) == 1296 and len(FGS) == 48, "the stabilisers of B16 act on the frames as groups of orders 1296 and 48")
orbH = sorted(len(set(fp[k] for fp in FGH)) for k in range(len(H_["frames"])) if k != H_["f0"])
ok(sorted(set(orbH)) == [12, 27] and orbH.count(12) == 12, "Hermitian: orbits of 12 and 27 frames besides the coordinate frame")

# bilinear: invariant fractional packing of bad-frame sets
fracS = [(unhex(S_, h), Fraction(w)) for h, w in (x.split(":") for x in LB_S_DATA.split())]
loadS = [Fraction(0)] * len(S_["frames"])
totS = Fraction(0)
for t, w in fracS:
    m = bad_mask_of(S_, t)
    assert sum(t[p] for p in S_["frames"][S_["f0"]]) == 1 and not m >> S_["f0"] & 1 and w > 0
    for B in set(sum(1 << fp[k] for k in bits(m)) for fp in FGS):
        totS += w
        for k in bits(B):
            loadS[k] += w
ok(max(loadS) <= 1 and 1 + -(-totS // 1) == S_LB,
   f"bilinear: {len(fracS)} orbits of bad-frame sets with weights of total {totS} load every frame at most 1, "
   f"so m_S >= {S_LB}")
ok(min(popcount(bad_mask_of(S_, t)) for t, w in fracS) == 32,
   "bilinear: one of these assignments, exact-one on the coordinate frame, has 32 bad frames")

# Hermitian: stored assignments, then (FULL) the exhaustive hitting-set search
tH = [unhex(H_, h) for h in LB_H_DATA.split()]
ok(all(sum(t[p] for p in H_["frames"][H_["f0"]]) == 1 for t in tH),
   f"Hermitian: {len(tH)} stored assignments are exact-one on the coordinate frame")
if FULLRUN:
    # cuts: all bad-frame sets with at most 8 frames, and the orbits of the stored ones
    cutsH = set(enumerate_bad(H_["frames"], H_["G"], H_["f0"], 8))
    for t in tH:
        m = bad_mask_of(H_, t)
        cutsH |= set(sum(1 << fp[k] for k in bits(m)) for fp in FGH)
    cutsH = sorted(cutsH, key=lambda c: (c.bit_count(), c))
    F_, f0_ = len(H_["frames"]), H_["f0"]

    def orbits_under(group, elems):
        out, seen = [], set()
        for k in sorted(elems):
            if k not in seen:
                o = sorted(set(fp[k] for fp in group))
                seen |= set(o)
                out.append((len(o), k, o))
        return sorted(out)

    # a frame set F through f0 either avoids `rest` or can be moved by `group` to contain the representative
    # q of the first orbit it meets while avoiding the earlier orbits; five levels of this
    items = []

    def branch(level, group, forced, excl, rest):
        if level == 5 or not rest:
            items.append((forced, excl))
            return
        ex = excl
        for _, q, o in orbits_under(group, rest):
            branch(level + 1, [fp for fp in group if fp[q] == q], forced | 1 << q, ex,
                   [k for k in rest if k != q and not ex >> k & 1])
            ex |= sum(1 << k for k in o)
        items.append((forced, ex))

    branch(0, FGH, 1 << f0_, 0, [k for k in range(F_) if k != f0_])

    def no_small_hitting_set(forced, excl, smax):
        """True if no set of at most smax frames containing forced and avoiding excl meets every cut"""
        cs = []
        for c in cutsH:
            if c & forced:
                continue
            if not c & ~excl:
                return True
            cs.append(c & ~excl)

        def rec(X, unhit, size):
            if not unhit:
                return False
            if size >= smax:
                return True
            room = smax - size
            bc, bw, un2, used, n = 0, 99, [], 0, 0
            for c in unhit:
                c2 = c & ~X
                if not c2:
                    return True
                un2.append(c2)
                if not c2 & used:          # disjoint unmet cuts need distinct frames
                    used |= c2
                    n += 1
                    if n > room:
                        return True
                w = c2.bit_count()
                if w < bw:
                    bw, bc = w, c2
            X2 = X
            while bc:                      # some frame of the smallest unmet cut is in the set
                b = bc & -bc
                bc ^= b
                if not rec(X2, [c for c in un2 if not c & b], size + 1):
                    return False
                X2 |= b
            return True

        return rec(0, cs, popcount(forced))

    ok(all(no_small_hitting_set(fo, ex, H_LB - 1) for fo, ex in items),
       f"FULL: Hermitian: no {H_LB - 1} frames containing the coordinate frame meet all {len(cutsH)} bad-frame "
       f"sets ({len(items)} cases up to symmetry), so m_H >= {H_LB}")

print("RESULT: as stated")
