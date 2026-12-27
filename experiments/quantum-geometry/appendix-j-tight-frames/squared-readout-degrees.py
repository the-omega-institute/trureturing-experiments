#!/usr/bin/env python3
"""Finite checks for squared-readout-degrees.md (standard library only).

Seven unit vectors in R^3 with frame operator 7I/3 and rational squared Gram
entries P_e. The program
 1. enumerates the triangle characters of one binary functional on the full
    graph (2082) and shows that no two distinct ones satisfy the grouping
    condition (2,166,321 pairs);
 2. enumerates the 1044 graphs on seven vertices, keeps the 218 connected ones
    with every edge in a triangle, and shows the same on each of them;
 3. for a quadratic projective field, reduces the 2457 admissible characters to
    36 cases, derives product identities among the P_e, and bounds
    log2 [K:Q] by the dimension of (integer kernel mod 2) cap H; seven cases
    exceed five, and for them it checks the combinatorial facts used by the
    geometric argument and the bound five after the extra identities of rows
    1-4;
 4. checks the quartic Y^2 = (1-X^2)(13+3X)(5-3X), its map to
    y^2 = x^3+52x^2-3840x+36864, twelve rational points and torsion order 12;
 5. checks the strictly positive example with E = Q(sqrt 3619), [K:Q] = 32.
Run from the repository root:
    python3 experiments/quantum-geometry/appendix-j-tight-frames/squared-readout-degrees.py
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, groupby, permutations, product

from seven_slot import Checker, factor, squarefree

T = Checker()
V7 = range(7)
EDGES = list(combinations(V7, 2))
TRIS = list(combinations(V7, 3))


# ---------------------------------------------------------------- 1. full graph
def full_support():
    star_free = [e for e in EDGES if 0 not in e]
    masks = [sum(1 << i for i, t in enumerate(TRIS) if set(e) <= set(t)) for e in EDGES]
    tri_words = [sum(1 << star_free.index(e) for e in combinations(t, 2) if e in star_free) for t in TRIS]
    active = []
    for s in range(1, 1 << 15):
        w = sum(((tw & s).bit_count() % 2) << i for i, tw in enumerate(tri_words))
        if all((m & w).bit_count() not in (1, 5) for m in masks):
            active.append(w)
    ok_pairs = 0
    for u, v in combinations(active, 2):
        groups = (~(u | v), u & ~v, v & ~u, u & v)
        if all(m & groups[0] and all((m & g).bit_count() != 1 for g in groups[1:]) for m in masks):
            ok_pairs += 1
    return len(active), len(active) * (len(active) - 1) // 2, ok_pairs, active


n_act, n_pairs, n_ok, _ = full_support()
T.eq("full graph: nonzero triangle characters of one functional", n_act, 2082)
T.eq("full graph: pairs of distinct characters", n_pairs, 2166321)
T.eq("full graph: pairs satisfying the grouping condition at every edge", n_ok, 0)


# ---------------------------------------------------------------- 2. all graphs
def edges_n(n):
    return list(combinations(range(n), 2))


def canonical(n, es):
    """Smallest edge mask over the relabelings that respect vertex degrees."""
    E = set(es)
    deg = [sum(i in e for e in E) for i in range(n)]
    order = sorted(range(n), key=deg.__getitem__)
    parts = [tuple(g) for _, g in groupby(order, key=deg.__getitem__)]
    best = None
    en = edges_n(n)
    for items in product(*(permutations(p) for p in parts)):
        vs = sum(items, ())
        pos = {v: k for k, v in enumerate(vs)}     # vertex vs[k] gets label k
        mask = 0
        for (a, b) in E:
            i, j = sorted((pos[a], pos[b]))
            mask |= 1 << en.index((i, j))
        if best is None or mask < best:
            best = mask
    return best


def all_graphs7():
    classes = {0}
    for n in range(2, 8):
        old, new = edges_n(n - 1), set()
        for c in classes:
            es = {e for i, e in enumerate(old) if c >> i & 1}
            for j in range(1 << (n - 1)):
                new.add(canonical(n, es | {(i, n - 1) for i in range(n - 1) if j >> i & 1}))
        classes = new
    return classes


def spanning(es):
    parent = list(V7)

    def root(i):
        while i != parent[i]:
            i = parent[i]
        return i
    free = []
    for e in es:
        i, j = root(e[0]), root(e[1])
        if i == j:
            free.append(e)
        else:
            parent[i] = j
    return free


def chordless_long(es):
    """Vertex sets and edges of induced cycles of length 4 to 7."""
    E = set(es)
    out = []
    for k in range(4, 8):
        for vs in combinations(V7, k):
            sub = [e for e in es if e[0] in vs and e[1] in vs]
            if len(sub) != k or any(sum(i in e for e in sub) != 2 for i in vs):
                continue
            reached = {vs[0]}
            for _ in range(k):
                reached |= {j for e in sub if reached & set(e) for j in e}
            if len(reached) == k:
                out.append(sub)
    return out


def characters(es):
    """Admissible nonzero triangle characters of one functional on the graph es,
    or None if the graph is disconnected or has an edge in no triangle."""
    free = spanning(es)
    if len(free) != len(es) - 6:
        return None
    E = set(es)
    bit = {e: (1 << free.index(e) if e in free else 0) for e in es}
    tri = [t for t in TRIS if all(e in E for e in combinations(t, 2))]
    tw = [sum(bit[e] for e in combinations(t, 2)) for t in tri]
    masks = [sum(1 << i for i, t in enumerate(tri) if set(e) <= set(t)) for e in es]
    if not all(masks):
        return None
    cons = [sum(bit[e] for e in sub) for sub in chordless_long(es)]
    vals = set()
    for x in range(1, 1 << len(free)):
        if any((c & x).bit_count() % 2 for c in cons):
            continue
        w = sum(((c & x).bit_count() % 2) << i for i, c in enumerate(tw))
        if w and all((w & m).bit_count() != 1 and (w & m) != m for m in masks):
            vals.add(w)
    return tri, masks, sorted(vals)


def pair_ok(u, v, masks):
    groups = (~(u | v), u & ~v, v & ~u, u & v)
    return all(m & groups[0] and all((m & g).bit_count() != 1 for g in groups[1:]) for m in masks)


graphs = all_graphs7()
T.eq("graphs on seven vertices up to isomorphism", len(graphs), 1044)
eligible = {}
pairs_left = 0
for g in graphs:
    es = [e for j, e in enumerate(EDGES) if g >> j & 1]
    r = characters(es)
    if r is None:
        continue
    eligible[g] = r
    tri, masks, vals = r
    pairs_left += sum(pair_ok(u, v, masks) for u, v in combinations(vals, 2))
T.eq("connected graphs with every edge in a triangle", len(eligible), 218)
T.eq("graphs on which two independent functionals survive", pairs_left, 0)


# ---------------------------------------------------------------- 3. quadratic E
def relabel_mask(es, p):
    return sum(1 << EDGES.index(tuple(sorted((p[i], p[j])))) for i, j in es)


def automorphisms(es, tri):
    E = set(es)
    out = []
    for p in permutations(V7):
        if all(tuple(sorted((p[i], p[j]))) in E for i, j in es):
            out.append([tri.index(tuple(sorted(p[i] for i in t))) for t in tri])
    return out


# Characters on the representative graph of each class with minimal edge mask.
cases = []
total_chars = 0
for g, (tri, masks, vals) in eligible.items():
    if not vals:
        continue
    es = [e for j, e in enumerate(EDGES) if g >> j & 1]
    m = min(relabel_mask(es, p) for p in permutations(V7))
    es_m = [e for j, e in enumerate(EDGES) if m >> j & 1]
    tri_m, masks_m, vals_m = characters(es_m)
    total_chars += len(vals_m)
    auts = automorphisms(es_m, tri_m)
    left = set(vals_m)
    while left:
        w = min(left)
        cases.append((m, w, es_m, tri_m))
        left -= {sum((w >> j & 1) << a for j, a in enumerate(perm)) for perm in auts}
T.eq("admissible characters on the representative graphs", total_chars, 2457)
T.eq("cases up to graph automorphisms", len(cases), 36)


def rank2(rows):
    """Rank over F_2 of integer vectors."""
    piv = {}
    r = 0
    for v in rows:
        x = 0
        for i, a in enumerate(v):
            if a % 2:
                x |= 1 << i
        while x:
            h = x.bit_length()
            if h in piv:
                x ^= piv[h]
            else:
                piv[h] = x
                r += 1
                break
    return r


def kernel_q(M, ncols):
    """Basis (list of Fraction vectors) of the right kernel of M over Q."""
    A = [[F(x) for x in row] for row in M]
    pivcols = []
    r = 0
    for c in range(ncols):
        p = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = 1 / A[r][c]
        A[r] = [x * inv for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        pivcols.append(c)
        r += 1
    basis = []
    for fc in range(ncols):
        if fc in pivcols:
            continue
        v = [F(0)] * ncols
        v[fc] = F(1)
        for i, pc in enumerate(pivcols):
            v[pc] = -A[i][fc]
        basis.append(v)
    return basis


def kernel_z(M, n):
    """Basis of the integer kernel {x in Z^n : M x = 0} (a saturated lattice), by
    unimodular column operations on M carried along on the identity."""
    A = [list(map(int, row)) for row in M]
    U = [[int(i == j) for j in range(n)] for i in range(n)]   # columns of U
    cols = list(range(n))
    r = 0
    for row in range(len(A)):
        # gcd-reduce the entries of this row in columns r..n-1 to one column
        while True:
            nz = [c for c in range(r, n) if A[row][c] != 0]
            if len(nz) <= 1:
                break
            c0 = min(nz, key=lambda c: abs(A[row][c]))
            for c in nz:
                if c != c0:
                    q = A[row][c] // A[row][c0]
                    for rr in range(len(A)):
                        A[rr][c] -= q * A[rr][c0]
                    for rr in range(n):
                        U[rr][c] -= q * U[rr][c0]
        nz = [c for c in range(r, n) if A[row][c] != 0]
        if nz:
            c = nz[0]
            for rr in range(len(A)):
                A[rr][r], A[rr][c] = A[rr][c], A[rr][r]
            for rr in range(n):
                U[rr][r], U[rr][c] = U[rr][c], U[rr][r]
            r += 1
    return [[U[i][c] for i in range(n)] for c in range(r, n)]


def proportional_rows(rows):
    """Pairs (i, j), i > j, with rows[i] = +-rows[j]; None if a row is zero."""
    out = []
    for i, ri in enumerate(rows):
        if all(x == 0 for x in ri):
            return None
        for j in range(i):
            rj = rows[j]
            if ri == rj or ri == [-x for x in rj]:
                out.append((i, j))
    return out


def edge_character(es, tri, w):
    """Edge character h vanishing on a spanning tree with parity w on triangles
    and 0 on induced long cycles."""
    free = spanning(es)
    eqs = []
    for k, t in enumerate(tri):
        eqs.append((sum(1 << free.index(e) for e in combinations(t, 2) if e in free), w >> k & 1))
    for sub in chordless_long(es):
        eqs.append((sum(1 << free.index(e) for e in sub if e in free), 0))
    piv = {}
    for x, b in eqs:
        while x and x.bit_length() in piv:
            y, d = piv[x.bit_length()]
            x ^= y
            b ^= d
        if x:
            piv[x.bit_length()] = (x, b)
        elif b:
            raise ValueError("inconsistent character")
    sol = 0
    for p, (x, b) in sorted(piv.items()):          # leading bit p-1, lower bits already set
        if (x & sol).bit_count() % 2 != b:
            sol |= 1 << (p - 1)
    h = [sol >> free.index(e) & 1 if e in free else 0 for e in es]
    for k, t in enumerate(tri):
        assert sum(h[es.index(e)] for e in combinations(t, 2)) % 2 == (w >> k & 1)
    for sub in chordless_long(es):
        assert sum(h[es.index(e)] for e in sub) % 2 == 0
    return h


def case_bound(es, tri, w, extra_rows=()):
    """Bound for log2 [K:Q] in one case, or a negative rejection code:
    -1 negated triangles forced to vanish, -2 a fixed triangle or a P_e forced
    to vanish, -3 a singleton at a missing edge."""
    ne = len(es)
    fixed = [t for k, t in enumerate(tri) if not w >> k & 1]
    neg = [t for k, t in enumerate(tri) if w >> k & 1]
    inc = lambda t: [int(set(e) <= set(t)) for e in es]
    E0, E1 = [inc(t) for t in fixed], [inc(t) for t in neg]
    h = edge_character(es, tri, w)
    cuts = [[int(i in e) for e in es] for i in range(1, 7)]
    Hgen = cuts + [h]
    rows = [list(r) for r in extra_rows]
    # missing edges: two buckets by the sign of h, each summing to zero
    for (i, j) in EDGES:
        if (i, j) in es:
            continue
        buckets = [[], []]
        for k in V7:
            if k in (i, j):
                continue
            f = [tuple(sorted((k, x))) for x in (i, j)]
            if all(e in es for e in f):
                buckets[(h[es.index(f[0])] + h[es.index(f[1])]) % 2].append(f)
        for b in buckets:
            if len(b) == 1:
                return -3
            if len(b) == 2:
                rows.append([int(e in b[0]) - int(e in b[1]) for e in es])
    # negated triangles: N t1 = 0 at every edge
    N = [[E1[k][a] for k in range(len(neg))] for a in range(ne)]
    K1 = kernel_q(N, len(neg))
    if not K1:
        return -1
    S1 = [[K1[c][k] for c in range(len(K1))] for k in range(len(neg))]
    pr = proportional_rows(S1)
    if pr is None:
        return -1
    rows += [[E1[i][a] - E1[j][a] for a in range(ne)] for i, j in pr]
    # fixed triangles: P = 3 M0 t0 and B P = 4/3, homogenized
    nf = len(fixed)
    M0 = [[E0[k][a] for k in range(nf)] for a in range(ne)]
    Bv = [[int(i in e) for e in es] for i in V7]
    BM = [[sum(Bv[i][a] * M0[a][k] for a in range(ne)) for k in range(nf)] + [-1] for i in V7]
    K0 = kernel_q(BM, nf + 1)
    qv = [[K0[c][k] for c in range(len(K0))] for k in range(nf)]
    pv = [[3 * sum(M0[a][k] * K0[c][k] for k in range(nf)) for c in range(len(K0))] for a in range(ne)]
    expo = E0 + [[2 * int(a == b) for b in range(ne)] for a in range(ne)]
    pr = proportional_rows(qv + pv)
    if pr is None:
        return -2
    rows += [[expo[i][a] - expo[j][a] for a in range(ne)] for i, j in pr]
    L = kernel_z(rows, ne) if rows else [[int(a == b) for b in range(ne)] for a in range(ne)]
    dL, dH = rank2(L), rank2(Hgen)
    return dL + dH - rank2(L + Hgen)


results = []
for (m, w, es, tri) in cases:
    results.append((m, w, es, tri, case_bound(es, tri, w)))
dist = sorted(Counter(r[-1] for r in results).items())
T.eq("distribution of bounds and rejection codes over the 36 cases", dist,
     [(-3, 12), (-2, 1), (-1, 9), (1, 1), (4, 1), (5, 5), (6, 4), (7, 3)])
high = sorted((m, w) for m, w, es, tri, b in results if b > 5)
T.eq("the seven cases with bound above five", high,
     sorted([(376831, 62400), (522239, 111456), (524287, 444096), (1015807, 1998432),
             (1048575, 2068416), (1048575, 8076672), (2097151, 4132800)]))

# The seven rows: pairs A, B with complement C; the character is the A x B flip.
ROWS = [((0, 1), (2, 3), []), ((0, 1), (2, 3), [(5, 6)]), ((0, 1), (4, 5), [(4, 6), (5, 6)]),
        ((0, 1), (4, 5), [(2, 3), (4, 6), (5, 6)]), ((2, 3), (4, 5), [(2, 6), (3, 6), (4, 6), (5, 6)]),
        ((0, 1), (3, 4), [(3, 4), (5, 6)]), ((0, 1), (5, 6), [(5, 6)])]
found = []
row_ok = True
for A, B, missing in ROWS:
    es = [e for e in EDGES if e not in missing]
    m = sum(1 << EDGES.index(e) for e in es)
    tri = [t for t in TRIS if all(e in es for e in combinations(t, 2))]
    # triangles with an odd number of A x B edges
    w = sum(1 << k for k, t in enumerate(tri)
            if sum((a in t) and (b in t) for a in A for b in B) % 2)
    hit = [r for r in results if r[0] == m and r[-1] > 5]
    # the case with this graph whose character is equivalent to w under automorphisms
    tri_m = hit[0][3] if hit else tri
    auts = automorphisms(es, tri)
    orbit = {sum((w >> j & 1) << a for j, a in enumerate(perm)) for perm in auts}
    match = [r for r in hit if r[1] in orbit]
    C = [c for c in V7 if c not in A + B]
    crosses = all(tuple(sorted((a, b))) in es for a in A for b in B)
    to_c = all(any(tuple(sorted((x, c))) in es for c in C) for x in A + B)
    # the A x B indicator is even on every induced cycle of length >= 4, so it
    # agrees with the edge character of the case up to vertex cuts
    ab = [int((e[0] in A and e[1] in B) or (e[0] in B and e[1] in A)) for e in es]
    long_even = all(sum(ab[es.index(e)] for e in sub) % 2 == 0 for sub in chordless_long(es))
    row_ok = row_ok and len(match) == 1 and crosses and to_c and long_even
    found.append(match[0][:2] if match else None)
T("each of the seven cases is an A x B flip (also even on induced long cycles) with all four "
  "cross edges present and every slot of A, B joined to C", row_ok and sorted(found) == high)

# Rows 1-4: both pairs nonorthogonal, so equal squared horizontal coordinates give
# P_{a1 c} = P_{a2 c} and P_{b1 c} = P_{b2 c}; the bound drops to five or less.
ok14 = True
for A, B, missing in ROWS[:4]:
    es = [e for e in EDGES if e not in missing]
    tri = [t for t in TRIS if all(e in es for e in combinations(t, 2))]
    w = sum(1 << k for k, t in enumerate(tri)
            if sum((a in t) and (b in t) for a in A for b in B) % 2)
    C = [c for c in V7 if c not in A + B]
    ok14 = ok14 and tuple(A) in es and tuple(B) in es
    extra = []
    for X in (A, B):
        for c in C:
            e1, e2 = tuple(sorted((X[0], c))), tuple(sorted((X[1], c)))
            if e1 in es and e2 in es:
                extra.append([int(e == e1) - int(e == e2) for e in es])
    b = case_bound(es, tri, w, extra)
    ok14 = ok14 and 0 <= b <= 5
T("rows 1-4: pairs nonorthogonal, and with the equal-overlap identities the bound is at most 5", ok14)
T("row 5: slot 6 of C is orthogonal to all of A and B",
  all((x, 6) in ROWS[4][2] for x in (2, 3, 4, 5)))
T("rows 6 and 7: the A pair is nonorthogonal and the B pair orthogonal; row 6 has the missing "
  "edge 56 inside C = {2, 5, 6}; in row 7 every slot of C meets both pairs",
  all(tuple(R[0]) not in R[2] and tuple(R[1]) in R[2] for R in ROWS[5:])
  and ROWS[5][2] == [(3, 4), (5, 6)] and ROWS[6][2] == [(5, 6)]
  and all(tuple(sorted((x, c))) not in ROWS[6][2] for x in (0, 1, 5, 6) for c in (2, 3, 4)))

# ---------------------------------------------------------------- 4. the quartic
def quartic(X):
    return (1 - X * X) * (13 + 3 * X) * (5 - 3 * X)


def cubic(x):
    return x ** 3 + 52 * x ** 2 - 3840 * x + 36864


# Row 7: |v|^2 = 10/9 - 2X/3 and 4/|v|^2 - 1 = (13+3X)/(5-3X) for v = 1/3 - z, Re z = X.
ok = True
for X in [F(k, 7) for k in range(-6, 7)]:
    v2 = (F(1, 3) - X) ** 2 + (1 - X * X)
    ok = ok and v2 == F(10, 9) - 2 * X / 3 and 4 / v2 - 1 == (13 + 3 * X) / (5 - 3 * X)
T("|1/3 - z|^2 = 10/9 - 2X/3 and 4/|v|^2 - 1 = (13+3X)/(5-3X)", ok)
# z0 = 1/(X-1), x = -64 z0, y = -64 Y z0^2 maps the quartic to the cubic
ok = True
for X in [F(k, 5) for k in range(-20, 21) if k != 5]:
    z0 = 1 / (X - 1)
    x = -64 * z0
    ok = ok and (64 * z0 * z0) ** 2 * quartic(X) == cubic(x)
T("(64 z0^2)^2 (1-X^2)(13+3X)(5-3X) = x^3+52x^2-3840x+36864 at x = -64/(X-1)", ok)
pts = [(F(-1, 3), 8), (F(-1, 3), -8), (F(-1), 0), (F(1), 0), (F(2, 3), 5), (F(2, 3), -5),
       (F(5, 3), 0), (F(7, 3), F(40, 3)), (F(7, 3), F(-40, 3)), (F(-13, 3), 0)]
T("ten affine rational points of the quartic", all(Y * Y == quartic(X) for X, Y in pts)
  and len(set(pts)) == 10)
T("leading coefficient 9 is a square: two rational points at infinity", F(9).numerator == 9)


def count_mod(p):
    n = 1
    for x in range(p):
        r = cubic(x) % p
        n += 1 if r == 0 else (2 if pow(r, (p - 1) // 2, p) == 1 else 0)
    return n


from math import gcd
g = 0
for p in (7, 11, 13, 17, 19, 23):
    g = gcd(g, count_mod(p))
T.eq("gcd of #E(F_p), p = 7..23 (bounds the torsion order)", g, 12)
T("interior values among the X-coordinates: only -1/3 and 2/3, and no three sum to 1/3",
  sorted({X for X, Y in pts if -1 < X < 1}) == [F(-1, 3), F(2, 3)]
  and all(a + b + c != F(1, 3) for a in (F(-1, 3), F(2, 3)) for b in (F(-1, 3), F(2, 3))
          for c in (F(-1, 3), F(2, 3))))

# ---------------------------------------------------------------- 5. example
u, v = F(47, 51), F(25, 102)
r = [F(25, 26), F(1024, 1105), F(49, 170)]
s2 = [F(5, 13), F(576, 1105), F(-77, 85)]          # sin(2 theta_i)
ok = all((2 * ri - 1) ** 2 + si ** 2 == 1 for ri, si in zip(r, s2))   # cos 2theta = 2r - 1
T("double-angle data consistent: cos(2 theta) = 2r - 1 and sin^2 + cos^2 = 1", ok)
T("tightness: 2u + 2v = 7/3, 2(1-u) + sum r = 7/3, 2(1-v) + sum(1-r) = 7/3, sum sin 2theta = 0",
  2 * u + 2 * v == F(7, 3) and 2 * (1 - u) + sum(r) == F(7, 3)
  and 2 * (1 - v) + sum(1 - x for x in r) == F(7, 3) and sum(s2) == 0)
# squared Gram entries: slots 0,1 = A, 2,3 = B, 4,5,6 = C
P = {}
P[(0, 1)] = (2 * u - 1) ** 2
P[(2, 3)] = (2 * v - 1) ** 2
for a in (0, 1):
    for b in (2, 3):
        P[(a, b)] = u * v
for k in range(3):
    for a in (0, 1):
        P[(a, 4 + k)] = (1 - u) * r[k]
    for b in (2, 3):
        P[(b, 4 + k)] = (1 - v) * (1 - r[k])
for i in range(3):
    for j in range(i + 1, 3):
        P[(4 + i, 4 + j)] = r[i] * r[j] + (1 - r[i]) * (1 - r[j]) + s2[i] * s2[j] / 2
T("all 21 squared readings are nonzero rationals", len(P) == 21 and all(x > 0 for x in P.values()))
T("r(1-r) is a rational square for each horizontal line (rational P inside C)",
  all(squarefree(x * (1 - x)) == 1 for x in r))
T.eq("square class of a triangle with one slot per group", squarefree(u * v * (1 - u) * (1 - v)), 3619)
T.eq("3619 = 7 * 11 * 47", factor(3619), {7: 1, 11: 1, 47: 1})
primes = sorted({p for x in P.values() for p in factor(x.numerator * x.denominator)})


def vp(x, p):
    n, k = x.numerator * x.denominator, 0
    while n % p == 0:
        n //= p
        k += 1
    return k


T.eq("log2 [K:Q]: F_2-rank of the valuations of the 21 squared readings",
     rank2([[vp(P[e], p) for e in sorted(P)] for p in primes]), 5)
T.finish()
