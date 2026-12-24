"""Compatible complements on the subspaces of one cell F_4^3 (exact, standard library only).

V = F_4^3 and L(V) is the set of its 44 linear subspaces, ordered by inclusion.  B_8 is the set of the eight
coordinate subspaces, with the coordinate complement.  A compatible family is a pair (S, ') with
B_8 <= S <= L(V), ' an inclusion-reversing involution of S that equals the coordinate complement on B_8, and
U ∩ U' = 0 and U + U' = V for every U in S.  A family extends another when it contains it and its involution
restricts to the other one; maximal means maximal for this order.

F_4 = {0, 1, w, w^2} is coded 0, 1, 2, 3 with w^2 = w + 1; addition is XOR and conj(x) = x^2 swaps 2 and 3.
A vector (x1, x2, x3) is coded x1 + 4 x2 + 16 x3, so that vector addition is XOR, and a subspace is the
64-bit mask of its vectors.  A point is written as its vector whose first non-zero entry is 1, and a line as
the normal vector a of {x : a1 x1 + a2 x2 + a3 x3 = 0}, normalised the same way.  The pair formed by a point p
and a line l is written p:a, for instance 111:111 for (1, 1, 1) and x1 + x2 + x3 = 0.

Part 1   the field, the 44 subspaces and B_8.
Part 2   the admissible pairs and the graph on them, once from the definition of a compatible family and once
         from the incidence criterion of Theorem 1; the two graphs coincide.
Part 3   the 108 symmetries of B_8, and the duality of the form sum x_i y_i.
Part 4   all compatible families, counted by enumeration and by orbit representatives; Burnside's lemma.
Part 5   the 1288 polarities, the ten that extend the coordinate complement, and the families they induce.
Part 6   the maximal compatible families (Table 1); each representative re-checked from the definition.
Part 7   two-valued states.
Part 8   the orthomodular compatible families and the maximal ones (Table 2), re-checked from the definition.
Part 9   the twelve-element example.
Part 10  underlying sets, and orbits under the group extended by the duality.

Run:  python3 f4-cell-compatible-complements-certificate.py          (under a minute)
The last line is `RESULT: as stated` and the exit status is 0 when every check passes."""
import itertools
import sys
import time
from collections import Counter

T0 = time.time()
MUL = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]
INV = [None, 1, 3, 2]
CONJ = [0, 1, 3, 2]
CHECKS = []


def check(name, got, want):
    ok = got == want
    CHECKS.append(ok)
    print(f"  [{'ok' if ok else 'FAIL'}] {name}: {got}" + ("" if ok else f"   expected {want}"))


def bits(m):
    while m:
        b = m & -m
        yield b.bit_length() - 1
        m ^= b


def popcount(m):
    return bin(m).count("1")


# Table 1: the maximal compatible families, one representative per orbit under the group G of order 108.
# Columns: representative (the orbit member whose sorted list of pairs is lexicographically least), number of
# elements, orbit length, frames, orthomodular, restriction of a polarity, closed under + and ∩, two-valued states.
# Every family is a lattice (Theorem 3), so that column is not repeated here.
TABLE1 = [
    ('011:012 013:011 101:102 103:101 111:112 112:113 113:111 120:120 122:123 123:121 130:130 131:132 132:133', 34, 9, 10, True, True, False, 12),
    ('111:111 112:113 113:112 121:131 122:133 123:132 131:121 132:123 133:122', 26, 1, 4, True, True, False, 81),
    ('111:111 112:112 113:113 121:121 122:122 123:132 131:131 132:123 133:133', 26, 9, 2, False, False, False, 576),
    ('111:111 112:112 113:113 121:133 122:131 123:132 131:122 132:123 133:121', 26, 9, 2, False, False, False, 576),
    ('011:012 013:011 101:102 112:132 113:111 122:123 123:121 130:130 131:113', 26, 54, 4, False, False, False, 100),
    ('011:012 013:011 101:102 110:120 112:132 121:133 122:123 123:121 131:113', 26, 108, 2, False, False, False, 640),
    ('011:012 013:011 101:102 103:101 110:120 122:123 123:121', 22, 54, 3, False, False, False, 64),
    ('011:012 013:011 101:102 103:101 120:110 122:123 123:121', 22, 54, 3, False, False, False, 64),
    ('011:012 101:102 111:112 112:113 113:111 122:132 131:123', 22, 54, 1, False, False, False, 384),
    ('011:012 013:011 101:102 111:112 121:133 122:123 123:121', 22, 108, 3, False, False, False, 64),
    ('011:012 013:011 101:102 111:112 122:123 123:121 132:122', 22, 108, 3, False, False, False, 64),
    ('011:012 013:011 101:102 103:101 110:120 130:110', 20, 18, 4, True, False, False, 12),
    ('111:112 112:111 113:113 121:133 122:132 123:131', 20, 18, 1, False, False, False, 192),
    ('111:112 112:121 113:131 121:111 131:123 132:113', 20, 36, 1, False, False, False, 192),
    ('011:012 013:011 111:112 113:122 121:133 122:123', 20, 54, 4, True, False, False, 12),
    ('111:112 112:121 113:122 131:123 132:113 133:111', 20, 54, 1, False, False, False, 192),
    ('011:012 101:102 111:112 121:133 122:132 123:131', 20, 108, 1, False, False, False, 192),
    ('011:012 101:102 112:123 113:111 122:132 131:113', 20, 108, 1, False, False, False, 192),
    ('011:012 101:103 111:112 112:121 113:122 131:123', 20, 108, 1, False, False, False, 192),
    ('011:012 111:112 113:122 121:133 122:132 123:131', 20, 108, 2, False, False, False, 72),
    ('011:012 111:112 121:111 131:123 132:122 133:121', 20, 108, 2, False, False, False, 72),
    ('111:112 112:111 113:113 121:121 123:131 131:132', 20, 108, 1, False, False, False, 192),
    ('011:012 013:011 112:113 123:132 131:121', 18, 9, 2, True, False, False, 40),
    ('011:012 101:102 111:112 121:133 133:121', 18, 54, 1, False, False, False, 96),
    ('011:012 101:102 111:112 123:131 132:122', 18, 54, 1, False, False, False, 96),
    ('011:012 101:102 111:113 123:131 132:122', 18, 54, 1, False, False, False, 96),
    ('011:012 101:102 112:112 121:133 133:121', 18, 54, 1, False, False, False, 96),
    ('111:112 112:111 113:113 121:133 133:121', 18, 54, 1, False, False, False, 96),
    ('011:012 101:102 111:113 123:121 132:122', 18, 108, 1, False, False, False, 96),
    ('011:012 101:102 112:112 121:133 123:121', 18, 108, 1, False, False, False, 96),
    ('011:012 101:102 112:123 121:133 133:121', 18, 108, 1, False, False, False, 96),
    ('011:012 101:102 122:113 123:131 132:122', 18, 108, 1, False, False, False, 96),
    ('011:012 111:112 112:121 121:111 131:123', 18, 108, 1, False, False, False, 96),
    ('011:012 111:112 113:122 122:132 123:113', 18, 108, 1, False, False, False, 96),
    ('011:012 111:112 113:122 122:132 131:123', 18, 108, 1, False, False, False, 96),
    ('011:012 111:112 113:122 123:131 131:132', 18, 108, 1, False, False, False, 96),
    ('011:012 111:112 121:111 122:132 131:123', 18, 108, 1, False, False, False, 96),
    ('011:012 111:112 121:111 131:132 133:121', 18, 108, 1, False, False, False, 96),
    ('111:112 112:121 113:122 121:133 133:111', 18, 108, 1, False, False, False, 96),
    ('111:112 112:121 113:131 121:111 133:133', 18, 108, 1, False, False, False, 96),
    ('011:012 111:113 131:121 133:132', 16, 54, 1, False, False, False, 48),
    ('011:012 112:112 123:132 131:131', 16, 54, 1, False, False, False, 48),
]

# Table 2: the maximal orthomodular compatible families, one representative per orbit under G.
# Columns: representative, number of elements, orbit length, maximal as a compatible family, frames,
# restriction of a polarity, underlying set inside N(perp) for some polarity, two-valued states.
TABLE2 = [
    ('011:012 013:011 101:102 103:101 111:112 112:113 113:111 120:120 122:123 123:121 130:130 131:132 132:133', 34, 9, True, 10, True, True, 12),
    ('111:111 112:113 113:112 121:131 122:133 123:132 131:121 132:123 133:122', 26, 1, True, 4, True, True, 81),
    ('011:012 013:011 101:102 103:101 110:120 130:110', 20, 18, True, 4, False, False, 12),
    ('111:111 112:112 121:121 123:132 132:123 133:133', 20, 18, False, 2, False, True, 72),
    ('111:111 112:112 121:133 123:132 132:123 133:121', 20, 18, False, 2, False, True, 72),
    ('011:012 013:011 111:112 113:122 121:133 122:123', 20, 54, True, 4, False, False, 12),
    ('011:012 013:011 112:113 123:132 131:121', 18, 9, True, 2, False, True, 40),
    ('011:012 013:011 112:121 123:113 131:132', 18, 18, False, 2, False, True, 40),
    ('111:111 112:112 113:113 123:132 132:123', 18, 27, False, 2, False, True, 36),
    ('111:112 112:111 121:121 133:133', 16, 54, False, 1, False, True, 48),
    ('111:112 112:111 121:133 133:121', 16, 54, False, 1, False, True, 48),
    ('111:112 112:121 121:111 133:133', 16, 108, False, 1, False, True, 48),
    ('111:112 112:121 121:133 133:111', 16, 108, False, 1, False, True, 48),
    ('111:112 113:122 133:111', 14, 36, False, 1, False, True, 24),
]

# ---------------------------------------------------------------- Part 1
print("Part 1: the field, the subspaces of F_4^3 and B_8")
field_ok = all(MUL[a][MUL[b][c]] == MUL[MUL[a][b]][c] and MUL[a][b] == MUL[b][a] and MUL[a][b ^ c] == MUL[a][b] ^ MUL[a][c]
               for a in range(4) for b in range(4) for c in range(4)) \
    and all(MUL[a][INV[a]] == 1 for a in (1, 2, 3)) and MUL[2][2] == 3 and all(MUL[a][a] == CONJ[a] for a in range(4))
check("F_4: multiplication associative, commutative, distributive over XOR, with inverses; w^2 = w + 1; conj(x) = x^2", field_ok, True)


def vt(c):
    return (c & 3, c >> 2 & 3, c >> 4 & 3)


def vc(t):
    return t[0] | t[1] << 2 | t[2] << 4


def smul(a, c):
    return vc(tuple(MUL[a][x] for x in vt(c)))


FULL = (1 << 64) - 1
ZERO = 1                                          # the zero subspace {0}: bit 0 is the zero vector


def members(m):
    return [v for v in range(64) if m >> v & 1]


subs = {ZERO}
frontier = [ZERO]
while frontier:                                   # spans: every subspace is reached by adding one vector at a time
    new = []
    for U in frontier:
        mem = members(U)
        for v in range(64):
            if not U >> v & 1:
                W = 0
                for u in mem:
                    for a in range(4):
                        W |= 1 << (u ^ smul(a, v))
                if W not in subs:
                    subs.add(W)
                    new.append(W)
    frontier = new
SUBS = sorted(subs, key=lambda m: (popcount(m), m))
DIM = {m: {1: 0, 4: 1, 16: 2, 64: 3}[popcount(m)] for m in SUBS}
check("linear subspaces of F_4^3 by dimension", dict(sorted(Counter(DIM.values()).items())), {0: 1, 1: 21, 2: 21, 3: 1})
MEM = {m: members(m) for m in SUBS}
_SUM = {}


def ssum(U, W):
    """U + W = {u + w}, computed from the vectors"""
    key = (U, W)
    if key not in _SUM:
        r = 0
        for u in MEM[U]:
            for w in MEM[W]:
                r |= 1 << (u ^ w)
        _SUM[key] = r
    return _SUM[key]


def sub(U, W):
    return U & ~W == 0


def coord(S):
    return sum(1 << v for v in range(64) if all(vt(v)[i] == 0 for i in range(3) if i not in S))


B8 = {}
for r in range(4):
    for S in itertools.combinations(range(3), r):
        B8[coord(set(S))] = coord(set(range(3)) - set(S))
check("B_8: eight coordinate subspaces; the coordinate complement is an inclusion-reversing involution with U ∩ U^c = 0 and U + U^c = V",
      (len(B8), all(U in subs for U in B8), all(B8[B8[U]] == U for U in B8),
       all(sub(B8[W], B8[U]) for U in B8 for W in B8 if sub(U, W)),
       all(U & B8[U] == ZERO and ssum(U, B8[U]) == FULL for U in B8)), (8, True, True, True, True))


def is_compatible(fam):
    """fam: dict subspace -> its image under '; the definition of a compatible family, checked literally"""
    if any(fam.get(U) != C for U, C in B8.items()):
        return False
    for U, W in fam.items():
        if W not in fam or fam[W] != U or U & W != ZERO or ssum(U, W) != FULL:
            return False
    items = list(fam.items())
    return all(sub(Wc, Uc) for U, Uc in items for W, Wc in items if sub(U, W))


def extends(fam, U, W):
    """is fam together with U <-> W compatible?  fam is compatible already, so only the instances of the
    definition that involve U or W are checked"""
    if U in fam or W in fam or U == W or U & W != ZERO or ssum(U, W) != FULL:
        return False
    new = ((U, W), (W, U))
    for X, Xc in new:
        for Y, Yc in itertools.chain(fam.items(), new):
            if sub(X, Y) and not sub(Yc, Xc):
                return False
            if sub(Y, X) and not sub(Xc, Yc):
                return False
    return True


# ---------------------------------------------------------------- Part 2
print("Part 2: the reduction to a graph")
OUT = [m for m in SUBS if m not in B8]
CAND = []
for U, W in itertools.combinations(OUT, 2):
    if U & W == ZERO and ssum(U, W) == FULL:
        CAND.append((U, W) if DIM[U] < DIM[W] else (W, U))
check("pairs {U, W} of subspaces outside B_8 with U ∩ W = 0 and U + W = V; all of them a point and a line",
      (len(CAND), all(DIM[U] == 1 and DIM[W] == 2 for U, W in CAND)), (243, True))
ADM = [(U, W) for U, W in CAND if extends(B8, U, W)]
check("of these, pairs that extend B_8 to a compatible family (from the definition)", len(ADM), 81)

PTS = [t for t in itertools.product(range(4), repeat=3) if any(t) and next(x for x in t if x) == 1]
PIDX = {p: i for i, p in enumerate(PTS)}
COORDV = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]


def dot(u, v):
    s = 0
    for a, b in zip(u, v):
        s ^= MUL[a][b]
    return s


def span_mask(p):
    m = 0
    for a in range(4):
        m |= 1 << vc(tuple(MUL[a][x] for x in p))
    return m


def zero_mask(a):
    m = 0
    for v in range(64):
        if dot(vt(v), a) == 0:
            m |= 1 << v
    return m


def code(p, a):
    return "".join(map(str, p)) + ":" + "".join(map(str, a))


VB = [(p, a) for p in PTS if p not in COORDV for a in PTS if a not in COORDV
      if dot(p, a) != 0 and all((p[i] == 0) == (a[i] == 0) for i in range(3))]
VB.sort(key=lambda t: code(*t))
NV = len(VB)
check("pairs (p, a), p and a not coordinate, p not on the line a, supp p = supp a (Theorem 1); with one zero coordinate, with none",
      (NV, sum(1 for p, a in VB if 0 in p), sum(1 for p, a in VB if 0 not in p)), (81, 18, 63))
CODE = [code(p, a) for p, a in VB]
CIDX = {c: i for i, c in enumerate(CODE)}
VMASK = [(span_mask(p), zero_mask(a)) for p, a in VB]
VIDX = {m: i for i, m in enumerate(VMASK)}
check("they are the pairs found from the definition", set(VMASK) == set(ADM), True)
adjA = [0] * NV                                   # from the definition: B_8 with the two pairs is compatible
for i, j in itertools.combinations(range(NV), 2):
    U1, W1 = VMASK[i]
    U2, W2 = VMASK[j]
    fam = dict(B8)
    fam[U1], fam[W1] = W1, U1
    if extends(fam, U2, W2):
        adjA[i] |= 1 << j
        adjA[j] |= 1 << i
adjB = [0] * NV                                   # from the criterion: p != q, l != m, (p on m) == (q on l)
for i, (p, a) in enumerate(VB):
    for j, (q, b) in enumerate(VB):
        if i != j and p != q and a != b and (dot(p, b) == 0) == (dot(q, a) == 0):
            adjB[i] |= 1 << j
check("edges from the definition; edges from the criterion; the two graphs are equal",
      (sum(map(popcount, adjA)) // 2, sum(map(popcount, adjB)) // 2, adjA == adjB), (1638, 1638, True))
ADJ = adjB
ALLV = (1 << NV) - 1

# ---------------------------------------------------------------- Part 3
print("Part 3: the symmetries of B_8")


def mask_image(vmap, m):
    r = 0
    for v in MEM[m]:
        r |= 1 << vmap[v]
    return r


perms = {}
for sig in itertools.permutations(range(3)):
    for d in itertools.product((1, 2, 3), repeat=3):
        for frob in (0, 1):
            vmap = []
            for v in range(64):
                x = vt(v)
                if frob:
                    x = tuple(CONJ[c] for c in x)
                vmap.append(vc(tuple(MUL[d[i]][x[sig[i]]] for i in range(3))))
            perms.setdefault(tuple(mask_image(vmap, m) for m in SUBS), []).append((sig, d, frob))
identity = tuple(SUBS)
check("maps x -> (d_i phi(x_sigma(i)))_i; distinct permutations of L(V); maps that fix every subspace, all scalar",
      (sum(len(v) for v in perms.values()), len(perms), len(perms.get(identity, [])),
       all(s == (0, 1, 2) and f == 0 and d[0] == d[1] == d[2] for s, d, f in perms.get(identity, []))), (324, 108, 3, True))
GPERM = [dict(zip(SUBS, pm)) for pm in sorted(perms)]
ORDER = len(GPERM)

INC = [[dot(p, a) == 0 for a in PTS] for p in PTS]          # INC[point][line], a line given by its normal vector
LINE_OF = [[None] * 21 for _ in range(21)]
for i in range(21):
    for j in range(21):
        if i != j:
            LINE_OF[i][j] = next(l for l in range(21) if INC[i][l] and INC[j][l])
EPTS = [PIDX[e] for e in COORDV]
search_order = EPTS + [PIDX[(1, 1, 1)]] + [i for i in range(21) if i not in EPTS and PTS[i] != (1, 1, 1)]
found_coll = []
img = {}


def coll_rec(k):
    if k == 21:
        found_coll.append(tuple(img[i] for i in range(21)))
        return
    x = search_order[k]
    for t in (EPTS if k < 3 else range(21)):
        if t in img.values():
            continue
        if all(INC[x][LINE_OF[search_order[a]][search_order[b]]] == INC[t][LINE_OF[img[search_order[a]]][img[search_order[b]]]]
               for a in range(k) for b in range(a + 1, k)):
            img[x] = t
            coll_rec(k + 1)
            del img[x]


coll_rec(0)
pt_of_mask = {span_mask(p): i for i, p in enumerate(PTS)}
from_maps = set(tuple(pt_of_mask[g[span_mask(p)]] for p in PTS) for g in GPERM)
check("permutations of the 21 points preserving collinearity and mapping {e_1, e_2, e_3} to itself (exhaustive search); equal to the 108",
      (len(found_coll), set(found_coll) == from_maps), (108, True))
VP = []
ok_b8 = ok_graph = True
for g in GPERM:
    ok_b8 &= all(g[U] in B8 and g[B8[U]] == B8[g[U]] for U in B8)
    vp = [VIDX.get((g[U], g[W])) for U, W in VMASK]
    ok_graph &= None not in vp and len(set(vp)) == NV and all(
        sum(1 << vp[j] for j in bits(ADJ[i])) == ADJ[vp[i]] for i in range(NV))
    VP.append(vp)
check("each of them maps B_8 to itself and commutes with the coordinate complement; permutes the 81 pairs and preserves the edges",
      (ok_b8, ok_graph), (True, True))
perpS = {}
for U in SUBS:
    m = 0
    for y in range(64):
        if all(dot(vt(x), vt(y)) == 0 for x in MEM[U]):
            m |= 1 << y
    perpS[U] = m
dual = [VIDX.get((perpS[W], perpS[U])) for U, W in VMASK]
check("the polarity of sum x_i y_i: an inclusion-reversing involution of L(V), the coordinate complement on B_8; (p, l) -> (l^perp, p^perp) is an automorphism of the graph",
      (all(perpS[perpS[U]] == U for U in SUBS), all(sub(perpS[W], perpS[U]) for U in SUBS for W in SUBS if sub(U, W)),
       all(perpS[U] == B8[U] for U in B8), None not in dual and all(sum(1 << dual[j] for j in bits(ADJ[i])) == ADJ[dual[i]] for i in range(NV))),
      (True, True, True, True))
ext = set(tuple(vp) for vp in VP) | {tuple(dual)}
gens = list(ext)
frontier = list(ext)
while frontier:
    new = []
    for a in frontier:
        for b in gens:
            c = tuple(a[b[i]] for i in range(NV))
            if c not in ext:
                ext.add(c)
                new.append(c)
    frontier = new
EXT = sorted(ext)
check("order of the group generated by the 108 and this duality, acting on the pairs", len(EXT), 216)

# ---------------------------------------------------------------- Part 4
print("Part 4: counting the compatible families")
ALL = []


def enum_all(cand, cur):
    ALL.append(cur)
    while cand:
        b = cand & -cand
        cand ^= b
        enum_all(cand & adjA[b.bit_length() - 1], cur | b)


enum_all(ALLV, 0)
by_size = dict(sorted(Counter(popcount(X) for X in ALL).items()))
WANT_SIZES = {0: 1, 1: 81, 2: 1638, 3: 10974, 4: 29142, 5: 37332, 6: 31413, 7: 22059, 8: 13212, 9: 6616, 10: 2574, 11: 702, 12: 117, 13: 9}
check("compatible families by number of pairs (enumeration of the cliques of the graph from the definition)", by_size, WANT_SIZES)
check("total", len(ALL), 155870)
IMG = [[1 << vp[j] for j in range(NV)] for vp in VP]


def image(gi, X):
    r = 0
    for j in bits(X):
        r |= IMG[gi][j]
    return r


def canon(X):
    return min(image(gi, X) for gi in range(ORDER))


levels = [[0]]
while levels[-1]:
    nxt = set()
    for X in levels[-1]:
        common = ALLV
        for j in bits(X):
            common &= ADJ[j]
        for v in bits(common):
            nxt.add(canon(X | 1 << v))
    levels.append(sorted(nxt))
REPS = [X for lev in levels for X in lev]
STAB = {X: sum(1 for gi in range(ORDER) if image(gi, X) == X) for X in REPS}
WANT_ORBITS = {0: 1, 1: 3, 2: 24, 3: 127, 4: 310, 5: 390, 6: 336, 7: 239, 8: 147, 9: 79, 10: 33, 11: 11, 12: 3, 13: 1}
check("orbit representatives by orderly generation (graph from the criterion), by number of pairs",
      dict(sorted(Counter(popcount(X) for X in REPS).items())), WANT_ORBITS)
orbit_sum = Counter()
for X in REPS:
    orbit_sum[popcount(X)] += ORDER // STAB[X]
check("sum of the orbit lengths |G| / |stabiliser|, by number of pairs, equals the enumeration", dict(sorted(orbit_sum.items())) == by_size, True)


def count_cliques_weighted(n, adjm, weight):
    """number of cliques of a graph on n vertices, by total weight"""
    out = Counter()

    def rec(cand, w):
        out[w] += 1
        while cand:
            b = cand & -cand
            cand ^= b
            i = b.bit_length() - 1
            rec(cand & adjm[i], w + weight[i])

    rec((1 << n) - 1, 0)
    return out


fixed = Counter()
for vp in VP:                                     # a family fixed by g is a union of cycles of g that are cliques
    seen = set()
    good = []
    for i in range(NV):
        if i not in seen:
            cyc = [i]
            j = vp[i]
            while j != i:
                cyc.append(j)
                j = vp[j]
            seen.update(cyc)
            cm = sum(1 << c for c in cyc)
            if all((ADJ[c] | 1 << c) & cm == cm for c in cyc):
                good.append(cm)
    oadj = [0] * len(good)
    for a, b in itertools.combinations(range(len(good)), 2):
        if all(ADJ[c] & good[b] == good[b] for c in bits(good[a])):
            oadj[a] |= 1 << b
            oadj[b] |= 1 << a
    fixed.update(count_cliques_weighted(len(good), oadj, [popcount(cm) for cm in good]))
check("Burnside's lemma: (1/|G|) sum over g of the families fixed by g, by number of pairs",
      {k: v // ORDER for k, v in sorted(fixed.items()) if v % ORDER == 0}, WANT_ORBITS)
check("number of orbits", len(REPS), 1704)

# ---------------------------------------------------------------- Part 5
print("Part 5: polarities")
POL = []
pol = [None] * 21
used = [False] * 21


def pol_rec(k):
    if k == 21:
        POL.append(tuple(pol))
        return
    for l in range(21):
        if not used[l] and all(INC[k][pol[j]] == INC[j][l] for j in range(k)):
            pol[k] = l
            used[l] = True
            pol_rec(k + 1)
            used[l] = False
    pol[k] = None


pol_rec(0)
check("bijections points -> lines with p on pol(q) <=> q on pol(p) (exhaustive search), by number of absolute points",
      (len(POL), dict(sorted(Counter(sum(INC[p][P_[p]] for p in range(21)) for P_ in POL).items()))), (1288, {5: 1008, 9: 280}))
HLINE = [PIDX[e] for e in COORDV]                 # the coordinate line x_i = 0 has normal vector e_i
EXTP = [P_ for P_ in POL if all(P_[EPTS[i]] == HLINE[i] for i in range(3))]
check("those that extend the coordinate complement, by number of absolute points",
      dict(sorted(Counter(sum(INC[p][P_[p]] for p in range(21)) for P_ in EXTP).items())), {5: 9, 9: 1})


def normalise(v):
    lead = next(x for x in v if x)
    return tuple(MUL[INV[lead]][x] for x in v)


forms = set()
for c in itertools.product((1, 2, 3), repeat=3):
    forms.add(tuple(PIDX[normalise(tuple(MUL[c[i]][p[i]] for i in range(3)))] for p in PTS))
forms.add(tuple(PIDX[normalise(tuple(CONJ[x] for x in p))] for p in PTS))
check("they are the polarities of the forms sum c_i x_i y_i and sum x_i conj(y_i)", (len(forms), forms == set(EXTP)), (10, True))
HERM = tuple(PIDX[normalise(tuple(CONJ[x] for x in p))] for p in PTS)


def clique_of_polarity(P_):
    X = 0
    for p in range(21):
        if p not in EPTS and not INC[p][P_[p]]:
            X |= 1 << VIDX[(span_mask(PTS[p]), zero_mask(PTS[P_[p]]))]
    return X


def perp_map(P_):
    m = {ZERO: FULL, FULL: ZERO}
    for p in range(21):
        m[span_mask(PTS[p])] = zero_mask(PTS[P_[p]])
        m[zero_mask(PTS[P_[p]])] = span_mask(PTS[p])
    return m


POLX = {}
ok = True
for P_ in EXTP:
    X = clique_of_polarity(P_)
    POLX[P_] = X
    pm = perp_map(P_)
    N = {U: pm[U] for U in SUBS if U & pm[U] == ZERO}
    fam = dict(B8)
    for j in bits(X):
        U, W = VMASK[j]
        fam[U], fam[W] = W, U
    ok &= is_compatible(N) and N == fam and all(ADJ[j] & X == X & ~(1 << j) for j in bits(X))
check("for each of the ten, N(perp) = {U : U ∩ U^perp = 0} with perp is a compatible family, and its pairs form a clique", ok, True)
check("number of elements of N(perp): for the nine bilinear forms, for the Hermitian form",
      (sorted(set(8 + 2 * popcount(POLX[P_]) for P_ in EXTP if P_ != HERM)), 8 + 2 * popcount(POLX[HERM])), ([34], 26))
check("the families with 13 pairs are exactly the nine N(perp) of the bilinear forms",
      sorted(X for X in ALL if popcount(X) == 13) == sorted(POLX[P_] for P_ in EXTP if P_ != HERM), True)
XH = POLX[HERM]
common_H = ALLV
for j in bits(XH):
    common_H &= ADJ[j]
check("N(perp) of the Hermitian form is maximal; it is fixed by all 108 symmetries", (common_H == 0, all(image(gi, XH) == XH for gi in range(ORDER))), (True, True))
check("for each of the ten, every absolute point p has exactly four non-absolute points on its line p^perp (hypothesis of Theorem 5)",
      all(sum(1 for q in range(21) if INC[q][P_[p]] and not INC[q][P_[q]]) == 4 for P_ in EXTP for p in range(21) if INC[p][P_[p]]), True)
polsets = list(POLX.values())
direct = sum(1 for X in ALL if any(X & Y == X for Y in polsets))
incl_excl = 0
for r in range(1, 11):
    for I in itertools.combinations(polsets, r):
        inter = ALLV
        for Y in I:
            inter &= Y
        incl_excl += (-1) ** (r + 1) * 2 ** popcount(inter)
check("families that are restrictions of a polarity: counted directly; by inclusion-exclusion over the ten", (direct, incl_excl), (74168, 74168))

# ---------------------------------------------------------------- shared helpers for Parts 6 to 9
PMASKS = [{span_mask(PTS[p]): zero_mask(PTS[P_[p]]) for p in range(21)} for P_ in POL]
NSETS = []
for pm in PMASKS:
    full = dict(pm)
    for U, W in pm.items():
        full[W] = U
    full[ZERO], full[FULL] = FULL, ZERO
    NSETS.append(frozenset(U for U in SUBS if U & full[U] == ZERO))


def family(X):
    fam = dict(B8)
    for j in bits(X):
        U, W = VMASK[j]
        fam[U], fam[W] = W, U
    return fam


def lattice_tables(elems):
    """joins and meets of the poset (elems, inclusion), or None if some pair has no join or no meet"""
    n = len(elems)
    up = [0] * n
    down = [0] * n
    for i, a in enumerate(elems):
        for j, b in enumerate(elems):
            if sub(a, b):
                up[i] |= 1 << j
                down[j] |= 1 << i
    join = [[0] * n for _ in range(n)]
    meet = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            ub = up[i] & up[j]
            least = [c for c in bits(ub) if ub & ~up[c] == 0]
            lb = down[i] & down[j]
            greatest = [c for c in bits(lb) if lb & ~down[c] == 0]
            if len(least) != 1 or len(greatest) != 1:
                return None
            join[i][j] = join[j][i] = least[0]
            meet[i][j] = meet[j][i] = greatest[0]
    return join, meet


def direct_properties(fam):
    """from the definition: compatible; a lattice; orthomodular; closed under + and ∩ of subspaces"""
    elems = sorted(fam)
    idx = {U: i for i, U in enumerate(elems)}
    comp = [idx[fam[U]] for U in elems]
    compatible = is_compatible(fam)
    tables = lattice_tables(elems)
    oml = False
    if tables:
        join, meet = tables
        oml = all(join[i][meet[j][comp[i]]] == j for i in range(len(elems)) for j in range(len(elems)) if sub(elems[i], elems[j]))
    closed = all(ssum(U, W) in fam and U & W in fam for U in elems for W in elems)
    return compatible, tables is not None, oml, closed


def direct_states(fam):
    """two-valued states from the definition: s(V) = 1 and s(U + W) = s(U) + s(W) whenever U <= W' and U, W,
    U + W are in the family; counted by backtracking over the elements"""
    order = [ZERO, FULL] + [x for U in sorted(U for U in fam if DIM[U] == 1) for x in (U, fam[U])]
    pos = {U: k for k, U in enumerate(order)}
    cons = [[] for _ in order]
    for U in order:
        for W in order:
            if sub(U, fam[W]):
                T = ssum(U, W)
                if T in fam:
                    cons[max(pos[U], pos[W], pos[T])].append((pos[U], pos[W], pos[T]))
    s = [0] * len(order)
    count = 0

    def rec(k):
        nonlocal count
        if k == len(order):
            count += 1
            return
        for val in ((1,) if order[k] == FULL else (0, 1)):
            s[k] = val
            if all(s[t] == s[u] + s[w] for u, w, t in cons[k]):
                rec(k + 1)

    rec(0)
    return count


def is_polarity_restriction(fam):
    pts = [U for U in fam if DIM[U] == 1]
    return any(all(pm[U] == fam[U] for U in pts) for pm in PMASKS)


def set_inside_some_N(fam):
    s = frozenset(fam)
    return any(s <= N for N in NSETS)


def maximal_direct(fam):
    return not any(extends(fam, U, W) for U, W in CAND)


def frames_of(X):
    pts = list(COORDV) + [VB[j][0] for j in bits(X)]
    pi = {COORDV[i]: COORDV[i] for i in range(3)}
    for j in bits(X):
        pi[VB[j][0]] = VB[j][1]
    conj = lambda p, q: dot(p, pi[q]) == 0
    frames = [f for f in itertools.combinations(range(len(pts)), 3)
              if conj(pts[f[0]], pts[f[1]]) and conj(pts[f[0]], pts[f[2]]) and conj(pts[f[1]], pts[f[2]])]
    return pts, pi, frames


def states_by_frames(npts, frames):
    """0/1 on the points with exactly one 1 in every frame"""
    framed = sorted(set(x for f in frames for x in f))
    of = {x: [f for f in frames if x in f] for x in framed}
    val = {}
    count = 0

    def rec(k):
        nonlocal count
        if k == len(framed):
            count += 1
            return
        x = framed[k]
        for v in (0, 1):
            val[x] = v
            good = True
            for f in of[x]:
                assigned = [val[y] for y in f if y in val]
                if sum(assigned) > 1 or (len(assigned) == 3 and sum(assigned) != 1):
                    good = False
                    break
            if good:
                rec(k + 1)
        del val[x]

    rec(0)
    return count << (npts - len(framed))


def criterion_properties(X):
    """via Theorem 3: frames; orthomodular iff every conjugate pair lies in a frame; closed under + and ∩;
    restriction of a polarity; two-valued states as 0/1 on the points with one 1 in every frame"""
    pts, pi, frames = frames_of(X)
    n = len(pts)
    conj_pairs = [(a, b) for a, b in itertools.combinations(range(n), 2) if dot(pts[a], pi[pts[b]]) == 0]
    in_frame = set((f[a], f[b]) for f in frames for a, b in ((0, 1), (0, 2), (1, 2)))
    oml = all(pr in in_frame for pr in conj_pairs)
    lines = set(pi.values())
    closed = all(PTS[LINE_OF[PIDX[pts[a]]][PIDX[pts[b]]]] in lines for a, b in itertools.combinations(range(n), 2)) and \
        all(PTS[LINE_OF[PIDX[l]][PIDX[m]]] in set(pts) for l, m in itertools.combinations(lines, 2))
    polr = any(X & Y == X for Y in polsets)
    return len(frames), oml, polr, closed, states_by_frames(n, frames)


def lex_rep(members_):
    return min(sorted(CODE[j] for j in bits(X)) for X in members_)


def decode(rep):
    X = 0
    for c in rep.split():
        X |= 1 << CIDX[c]
    return X


def orbit_members(X):
    return set(image(gi, X) for gi in range(ORDER))


# ---------------------------------------------------------------- Part 6
print("Part 6: maximal compatible families")
MAXA = []
for X in ALL:
    common = ALLV
    for j in bits(X):
        common &= adjA[j]
    if common == 0:
        MAXA.append(X)
MAXB = []


def bron_kerbosch(R, P, X):
    if P == 0 and X == 0:
        MAXB.append(R)
        return
    u = max(bits(P | X), key=lambda i: popcount(P & ADJ[i]))
    for v in bits(P & ~ADJ[u]):
        b = 1 << v
        bron_kerbosch(R | b, P & ADJ[v], X & ADJ[v])
        P &= ~b
        X |= b


bron_kerbosch(0, ALLV, 0)
check("maximal families: filtered from the enumeration; by Bron-Kerbosch with pivoting; the same sets",
      (len(MAXA), len(MAXB), sorted(MAXA) == sorted(MAXB)), (3079, 3079, True))
check("maximal families by number of elements", dict(sorted(Counter(8 + 2 * popcount(X) for X in MAXA).items())),
      {16: 108, 18: 1575, 20: 828, 22: 378, 26: 181, 34: 9})
maxset = set(MAXA)
max_orbits = {}
for X in MAXA:
    max_orbits.setdefault(canon(X), []).append(X)
burn = sum(sum(1 for X in MAXA if image(gi, X) == X) for gi in range(ORDER))
check("orbits of maximal families; by Burnside's lemma", (len(max_orbits), burn // ORDER, burn % ORDER), (42, 42, 0))
rows1 = []
for key, mem in max_orbits.items():
    rep = lex_rep(mem)
    X = decode(" ".join(rep))
    nf, oml, polr, closed, st = criterion_properties(X)
    rows1.append((" ".join(rep), 8 + 2 * popcount(X), len(mem), nf, oml, polr, closed, st))
rows1.sort(key=lambda r: (-r[1], r[2], r[0]))
if len(TABLE1) < len(rows1):
    for r in rows1:
        print("    " + repr(r) + ",")
check("Table 1 (representatives and their invariants)", rows1 == TABLE1, True)
for k, row in enumerate(TABLE1):
    rep, ne, osz, nf, oml, polr, closed, st = row
    fam = family(decode(rep))
    comp_, lat, oml_d, closed_d = direct_properties(fam)
    got = (len(fam), comp_, maximal_direct(fam), lat, oml_d, is_polarity_restriction(fam), closed_d, direct_states(fam))
    check(f"M{k + 1} from the definition: elements, compatible, maximal, lattice, orthomodular, polarity, closed, states",
          got, (ne, True, True, True, oml, polr, closed, st))
check("sum of the orbit lengths in Table 1", sum(r[2] for r in TABLE1), 3079)

# ---------------------------------------------------------------- Part 7
print("Part 7: two-valued states")
rep_crit = {X: criterion_properties(X) for X in REPS}
st_hist = Counter()
for X in REPS:
    st_hist[rep_crit[X][4]] += ORDER // STAB[X]
check("two-valued states over all 155870 families (orbit representatives): smallest number; families without one; families with the smallest number",
      (min(st_hist), st_hist[0], st_hist[min(st_hist)]), (3, 0, 1))
check("the family with three states is B_8 alone", [X for X in REPS if rep_crit[X][4] == 3], [0])

# ---------------------------------------------------------------- Part 8
print("Part 8: orthomodular compatible families")
agree = True
lattice_all = True
oml_reps = []
for X in REPS:
    comp_, lat, oml_d, closed_d = direct_properties(family(X))
    lattice_all &= comp_ and lat
    agree &= oml_d == rep_crit[X][1] and closed_d == rep_crit[X][3]
    if oml_d:
        oml_reps.append(X)
check("all 1704 orbit representatives, from the definition, are compatible families and lattices", lattice_all, True)
check("orthomodular and closed under + and ∩ from the definition agree with the criteria of Theorem 3 on all of them", agree, True)
OMLS = set()
for X in oml_reps:
    OMLS |= orbit_members(X)
check("orthomodular families: orbits; families by number of pairs",
      (len(oml_reps), dict(sorted(Counter(popcount(X) for X in OMLS).items()))),
      (84, {0: 1, 1: 63, 2: 819, 3: 1902, 4: 747, 5: 297, 6: 147, 7: 99, 8: 54, 9: 1, 12: 9, 13: 9}))
CLOSED = [Y for X in REPS if rep_crit[X][3] for Y in orbit_members(X)]
bilinear = [POLX[P_] for P_ in EXTP if P_ != HERM]
C12 = [Y for Y in CLOSED if Y]
check("closed under + and ∩ (sublattices of L(V)): B_8 and nine families of twelve elements",
      dict(sorted(Counter(popcount(Y) for Y in CLOSED).items())), {0: 1, 2: 9})
check("each of the nine is the restriction of exactly three bilinear polarities and of no other polarity; "
      "each bilinear N(perp) contains three of them (Theorem 6 of the earlier note)",
      (sorted(set(sum(1 for Z in bilinear if Y & Z == Y) for Y in C12)), any(Y & XH == Y for Y in C12),
       sorted(set(sum(1 for Y in C12 if Y & Z == Y) for Z in bilinear))), ([3], False, [3]))
MAXO = []
for X in sorted(OMLS, key=lambda Y: -popcount(Y)):
    if not any(X & Y == X for Y in MAXO):
        MAXO.append(X)
check("maximal orthomodular families, by number of elements", (len(MAXO), dict(sorted(Counter(8 + 2 * popcount(X) for X in MAXO).items()))),
      (532, {14: 36, 16: 324, 18: 54, 20: 108, 26: 1, 34: 9}))
oml_orbits = {}
for X in MAXO:
    oml_orbits.setdefault(canon(X), []).append(X)
rows2 = []
for key, mem in oml_orbits.items():
    rep = lex_rep(mem)
    X = decode(" ".join(rep))
    nf, oml, polr, closed, st = criterion_properties(X)
    rows2.append((" ".join(rep), 8 + 2 * popcount(X), len(mem), X in maxset, nf, polr, set_inside_some_N(family(X)), st))
rows2.sort(key=lambda r: (-r[1], r[2], r[0]))
if len(TABLE2) < len(rows2):
    for r in rows2:
        print("    " + repr(r) + ",")
check("orbits of maximal orthomodular families; Table 2 (representatives and their invariants)", (len(oml_orbits), rows2 == TABLE2), (14, True))
for k, row in enumerate(TABLE2):
    rep, ne, osz, mxc, nf, polr, inside, st = row
    X = decode(rep)
    fam = family(X)
    comp_, lat, oml_d, closed_d = direct_properties(fam)
    exts = []                                      # all compatible families that properly extend it, from the definition

    def ext_rec(f, start):
        for c in range(start, len(CAND)):
            U, W = CAND[c]
            if extends(f, U, W):
                g = dict(f)
                g[U], g[W] = W, U
                exts.append(g)
                ext_rec(g, c + 1)

    ext_rec(fam, 0)
    none_oml = not any(direct_properties(g)[2] for g in exts)
    got = (len(fam), comp_ and lat and oml_d, none_oml, maximal_direct(fam), is_polarity_restriction(fam), set_inside_some_N(fam), direct_states(fam))
    check(f"O{k + 1} from the definition: elements, orthomodular, no proper extension orthomodular ({len(exts)} checked), maximal, polarity, set inside some N(perp), states",
          got, (ne, True, True, mxc, polr, inside, st))
check("maximal orthomodular families that are restrictions of a polarity; whose underlying set lies in N(perp) for some polarity",
      (sum(1 for X in MAXO if any(X & Y == X for Y in polsets)), sum(1 for X in MAXO if set_inside_some_N(family(X)))), (10, 460))

# ---------------------------------------------------------------- Part 9
print("Part 9: the twelve-element example")
EX = decode("111:111 133:121")
fam = family(EX)
comp_, lat, oml_d, closed_d = direct_properties(fam)
labels = {canon(decode(r[0])): f"O{k + 1}" for k, r in enumerate(TABLE2)}
containing = sorted(labels[canon(Y)] if canon(Y) in labels else "?" for Y in MAXO if EX & Y == EX)
check("B_8 with (1,1,1) <-> x1+x2+x3=0 and (1,w^2,w^2) <-> x1+w x2+x3=0: elements, compatible, orthomodular, restriction of a polarity",
      (len(fam), comp_, oml_d, is_polarity_restriction(fam)), (12, True, True, False))
check("maximal orthomodular families containing it, by their orbit in Table 2", containing, ["O4", "O5", "O9"])
alt = dict(B8)
U1, W1 = VMASK[CIDX["111:111"]]
U2, W2 = VMASK[CIDX["133:121"]]
alt[U1], alt[W2], alt[U2], alt[W1] = W2, U1, W1, U2
check("the involution (1,1,1) <-> x1+w x2+x3=0, (1,w^2,w^2) <-> x1+x2+x3=0 on the same twelve subspaces is also compatible", is_compatible(alt), True)

# ---------------------------------------------------------------- Part 10
print("Part 10: underlying sets and the extended group")
SETMASK = []
for X in ALL:
    m = 0
    for j in bits(X):
        p, a = VB[j]
        m |= 1 << PIDX[p] | 1 << (21 + PIDX[a])
    SETMASK.append(m)
mult = Counter(SETMASK)
check("distinct underlying sets; sets with more than one compatible involution; largest number of involutions on one set",
      (len(mult), sum(1 for v in mult.values() if v > 1), max(mult.values())), (133670, 17188, 24))
idx_of = {X: k for k, X in enumerate(ALL)}
nbytes = (len(ALL) + 7) // 8
has = [bytearray(nbytes) for _ in range(42)]     # has[b]: the families whose underlying set contains b
big = [bytearray(nbytes) for _ in range(15)]     # big[t]: the families with at least t pairs
for k, (X, m) in enumerate(zip(ALL, SETMASK)):
    for b in bits(m):
        has[b][k >> 3] |= 1 << (k & 7)
    for t in range(popcount(X) + 1):
        big[t][k >> 3] |= 1 << (k & 7)
HAS = [int.from_bytes(x, "little") for x in has]
BIG = [int.from_bytes(x, "little") for x in big]
inside = 0
for X in MAXA:
    acc = BIG[popcount(X) + 1] if popcount(X) < 13 else 0
    for b in bits(SETMASK[idx_of[X]]):
        acc &= HAS[b]
    inside += acc != 0
check("maximal families whose underlying set lies properly inside the underlying set of another compatible family", inside, 1035)


def ext_orbits(xs):
    """orbits under the group of order 216, given a set closed under the 108"""
    keys = set(canon(X) for X in xs)
    pairs = set()
    for key in keys:
        Y = 0
        for j in bits(key):
            Y |= 1 << dual[j]
        pairs.add(frozenset((key, canon(Y))))
    return len(pairs)


check("orbits under the group of order 216: all families; maximal families; maximal orthomodular families",
      (ext_orbits(REPS), ext_orbits(MAXA), ext_orbits(MAXO)), (1405, 31, 14))

print(f"time {time.time() - T0:.0f} s")
if all(CHECKS):
    print("RESULT: as stated")
    sys.exit(0)
print("RESULT: MISMATCH")
sys.exit(1)
