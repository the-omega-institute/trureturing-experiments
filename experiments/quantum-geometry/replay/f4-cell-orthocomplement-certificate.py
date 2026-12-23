"""Orthocomplements and two-valued states on the linear subspaces of F_4^n (exact, standard library only).

F_4 = {0, 1, w, w^2} is coded 0, 1, 2, 3; addition is XOR, conj(x) = x^2 swaps 2 and 3.
A point is a 1-dimensional subspace, stored as its vector whose first non-zero entry is 1.

Part 1.  The 21 points and 21 lines of the plane of F_4^3.  Every bijection `pol` from points to lines
         with  p on pol(q)  <=>  q on pol(p)  is listed by exhaustive search.  Each has a point p on pol(p),
         so the lattice of all subspaces of F_4^3 has no orthocomplement.  For each of them the points
         off their own polar line, the triples of pairwise conjugate ones and the 0/1 assignments with
         exactly one 1 in every triple are counted.  The search is compared with the polarities defined
         by the invertible symmetric and Hermitian matrices.
Part 2.  The Hermitian form sum x_i conj(y_i) on F_4^3: the subspaces U with U ∩ U^perp = 0.
Part 3.  The form sum x_i y_i on F_4^3: the same.
Part 4.  n = 4, both forms: no assignment of 0/1 to the non-isotropic points has exactly one 1 in every
         orthogonal frame.  Forty explicit vectors over Z[w] in C^4 reduce mod 2 to the forty Hermitian
         points with the same orthogonality relation.
Part 5.  The affine maps x -> Ax + b of F_4^3: 4^12 = 4096^2 maps, their idempotents and images.

Run:  python3 f4-cell-orthocomplement-certificate.py          (about ten seconds)
The last line is `RESULT: as stated` and the exit status is 0 when every count below is reproduced."""
import itertools
import sys
import time

T0 = time.time()
MUL = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]
CONJ = [0, 1, 3, 2]
CHECKS = []


def check(name, got, want):
    ok = got == want
    CHECKS.append(ok)
    print(f"  [{'ok' if ok else 'FAIL'}] {name}: {got}" + ("" if ok else f"   expected {want}"))


def form(u, v, herm):
    s = 0
    for a, b in zip(u, v):
        s ^= MUL[a][CONJ[b] if herm else b]
    return s


def points(n):
    out = []
    for v in itertools.product(range(4), repeat=n):
        nz = [a for a in v if a]
        if nz and nz[0] == 1:
            out.append(v)
    return out


def frames(n, herm):
    """non-isotropic points and all sets of n pairwise orthogonal ones"""
    good = [p for p in points(n) if form(p, p, herm)]
    orth = [set(j for j, q in enumerate(good) if j != i and form(p, q, herm) == 0) for i, p in enumerate(good)]
    found = set()

    def extend(cur, cand):
        if len(cur) == n:
            found.add(tuple(cur))
            return
        for c in sorted(cand):
            if c > cur[-1]:
                extend(cur + [c], cand & orth[c])

    for i in range(len(good)):
        extend([i], orth[i])
    return good, orth, sorted(found)


def count_by_frames(npts, fr):
    """exact-cover count, branching on the first frame that has no 1 yet"""
    excluded = [0] * npts          # number of chosen points that share a frame with this point
    chosen = [False] * npts
    mates = [set() for _ in range(npts)]
    for f in fr:
        for p in f:
            mates[p].update(q for q in f if q != p)
    total = 0

    def rec(k):
        nonlocal total
        while k < len(fr) and any(chosen[p] for p in fr[k]):
            k += 1
        if k == len(fr):
            total += 1
            return
        for p in fr[k]:
            if excluded[p] == 0:
                chosen[p] = True
                for q in mates[p]:
                    excluded[q] += 1
                rec(k + 1)
                chosen[p] = False
                for q in mates[p]:
                    excluded[q] -= 1

    rec(0)
    return total


def count_by_points(npts, fr):
    """the same count by a different search: branch on a point being 0 or 1, with unit propagation"""
    of = [[] for _ in range(npts)]
    for k, f in enumerate(fr):
        for p in f:
            of[p].append(k)
    framed = [p for p in range(npts) if of[p]]
    total = 0

    def propagate(val):
        changed = True
        while changed:
            changed = False
            for f in fr:
                ones = [p for p in f if val[p] == 1]
                free = [p for p in f if val[p] is None]
                if len(ones) > 1 or (not ones and not free):
                    return False
                if ones and free:
                    for p in free:
                        val[p] = 0
                    changed = True
                elif not ones and len(free) == 1:
                    val[free[0]] = 1
                    changed = True
        return True

    def rec(val):
        nonlocal total
        if not propagate(val):
            return
        todo = [p for p in framed if val[p] is None]
        if not todo:
            total += 1
            return
        p = todo[0]
        for x in (1, 0):
            v2 = list(val)
            v2[p] = x
            rec(v2)

    rec([None] * npts)
    return total


# ---------------------------------------------------------------- Part 1
print("Part 1: polarities of the plane of F_4^3")
P3 = points(3)
L3 = points(3)                                   # a line is the zero set of sum l_i x_i
inc = [[1 if form(p, l, False) == 0 else 0 for l in L3] for p in P3]
check("points, lines, points per line", (len(P3), len(L3), sorted(set(sum(inc[p][l] for p in range(21)) for l in range(21)))),
      (21, 21, [5]))
pol_hist = {}
pol_collinear = {}
pol_frame = {}
pol_census = {}
pol_petersen = {}
E = [P3.index(e) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]


def all_polarities():
    pol = [None] * 21
    used = [False] * 21

    def rec(k):
        if k == 21:
            yield list(pol)
            return
        for l in range(21):
            if used[l]:
                continue
            if all(inc[k][pol[j]] == inc[j][l] for j in range(k)):
                pol[k] = l
                used[l] = True
                yield from rec(k + 1)
                used[l] = False
        pol[k] = None

    yield from rec(0)


n_pol = 0
found_pol = set()
for pol in all_polarities():
    n_pol += 1
    found_pol.add(tuple(pol))
    absolute = [p for p in range(21) if inc[p][pol[p]]]
    a = len(absolute)
    pol_hist[a] = pol_hist.get(a, 0) + 1
    if a == 5:
        on_one_line = any(all(inc[p][l] for p in absolute) for l in range(21))
        pol_collinear[on_one_line] = pol_collinear.get(on_one_line, 0) + 1
    if all(pol[E[i]] == E[i] for i in range(3)):         # pol(e_i) is the coordinate line x_i = 0
        pol_frame[a] = pol_frame.get(a, 0) + 1
    off = [p for p in range(21) if not inc[p][pol[p]]]
    tri = [(i, j, k) for i in range(len(off)) for j in range(i + 1, len(off)) for k in range(j + 1, len(off))
           if inc[off[i]][pol[off[j]]] and inc[off[i]][pol[off[k]]] and inc[off[j]][pol[off[k]]]]
    through = [sum(1 for t in tri if i in t) for i in range(len(off))]
    states = count_by_frames(len(off), tri) << through.count(0)
    key = (a, len(off), len(tri), tuple(sorted(set(through))), states)
    pol_census[key] = pol_census.get(key, 0) + 1
    if a == 5:                                           # triples as vertices, joined when they share a point
        adj = {k: set() for k in range(len(tri))}
        for i in range(len(off)):
            ks = [k for k, t in enumerate(tri) if i in t]
            if len(ks) == 2:
                adj[ks[0]].add(ks[1])
                adj[ks[1]].add(ks[0])
        ok = len(adj) == 10 and all(len(v) == 3 for v in adj.values()) \
            and all(not (adj[x] & adj[y]) for x in adj for y in adj[x]) \
            and all(len(adj[x] & adj[y]) == 1 for x in adj for y in adj if x != y and y not in adj[x])
        pol_petersen[ok] = pol_petersen.get(ok, 0) + 1
check("polarities, by number of points p on pol(p)", (n_pol, dict(sorted(pol_hist.items()))), (1288, {5: 1008, 9: 280}))
check("polarities without such a point", pol_hist.get(0, 0), 0)
check("the five points are collinear", pol_collinear, {True: 1008})
check("polarities with pol(e_i) = {x_i = 0}, by the same number", dict(sorted(pol_frame.items())), {5: 9, 9: 1})
check("census (points on own polar, points off it, conjugate triples, triples through a point, two-valued assignments): polarities",
      dict(sorted(pol_census.items())), {(5, 16, 10, (0, 2), 12): 1008, (9, 12, 4, (1,), 81): 280})
check("five such points: the ten triples form a 3-regular graph without triangle or 4-cycle and of diameter 2", pol_petersen, {True: 1008})



def det3(M):
    (a, b, c), (d, e, f), (g, h, i) = M
    m = lambda x, y: MUL[x][y]
    return m(a, m(e, i) ^ m(f, h)) ^ m(b, m(d, i) ^ m(f, g)) ^ m(c, m(d, h) ^ m(e, g))


def normalise(v):
    lead = next(x for x in v if x)
    inv = {1: 1, 2: 3, 3: 2}[lead]
    return tuple(MUL[inv][x] for x in v)


def polarity_of(M, herm):
    """p -> the line {x : sum_ij x_i M_ij p'_j = 0}, p' = conj(p) for a Hermitian matrix and p otherwise"""
    out = []
    for p in P3:
        q = tuple(CONJ[x] for x in p) if herm else p
        l = tuple(MUL[M[i][0]][q[0]] ^ MUL[M[i][1]][q[1]] ^ MUL[M[i][2]][q[2]] for i in range(3))
        out.append(L3.index(normalise(l)))
    return tuple(out)


sym = [((a, d, e), (d, b, f), (e, f, c)) for a, b, c, d, e, f in itertools.product(range(4), repeat=6)]
her = [((a, d, e), (CONJ[d], b, f), (CONJ[e], CONJ[f], c)) for a, b, c in itertools.product(range(2), repeat=3)
       for d, e, f in itertools.product(range(4), repeat=3)]
sym_inv = [M for M in sym if det3(M)]
her_inv = [M for M in her if det3(M)]
from_sym = set(polarity_of(M, False) for M in sym_inv)
from_her = set(polarity_of(M, True) for M in her_inv)
check("invertible symmetric and invertible Hermitian 3x3 matrices", (len(sym_inv), len(her_inv)), (3024, 280))
check("polarities they define (a symmetric matrix up to a scalar)", (len(from_sym), len(from_her), len(from_sym & from_her)), (1008, 280, 0))
check("these are exactly the polarities found by the search", from_sym | from_her == found_pol, True)

# ---------------------------------------------------------------- Parts 2 and 3
for herm, label, want in ((True, "Part 2: Hermitian form on F_4^3", dict(iso=9, good=12, nfr=4, per=[1], framed=12, states=81, elements=26)),
                          (False, "Part 3: form sum x_i y_i on F_4^3", dict(iso=5, good=16, nfr=10, per=[2], framed=15, states=12, elements=34))):
    print(label)
    good, orth, fr = frames(3, herm)
    per = {}
    for f in fr:
        for p in f:
            per[p] = per.get(p, 0) + 1
    check("isotropic points, non-isotropic points", (21 - len(good), len(good)), (want["iso"], want["good"]))
    check("orthogonal frames, points in a frame, frames through such a point", (len(fr), len(per), sorted(set(per.values()))),
          (want["nfr"], want["framed"], want["per"]))
    # the coordinate complement agrees with perp on the eight coordinate subspaces
    ok = True
    for mask in range(8):
        U = [v for v in itertools.product(range(4), repeat=3) if all(v[i] == 0 for i in range(3) if not mask >> i & 1)]
        Uperp = set(v for v in itertools.product(range(4), repeat=3) if all(form(u, v, herm) == 0 for u in U))
        comp = set(v for v in itertools.product(range(4), repeat=3) if all(v[i] == 0 for i in range(3) if mask >> i & 1))
        ok = ok and Uperp == comp
    check("perp of a coordinate subspace is the complementary coordinate subspace", ok, True)
    # the poset N of subspaces with U ∩ U^perp = 0: 0, the non-isotropic points p, their lines p^perp, the whole space
    G = len(good)
    vecs = list(itertools.product(range(4), repeat=3))
    span1 = [frozenset(tuple(MUL[c][a] for a in p) for c in range(4)) for p in good]
    perp1 = [frozenset(v for v in vecs if form(v, p, herm) == 0) for p in good]
    elems = [frozenset([(0, 0, 0)])] + span1 + perp1 + [frozenset(vecs)]
    check("elements of N (all distinct)", (len(elems), len(set(elems))), (want["elements"], want["elements"]))
    perp_of = {elems[0]: elems[-1], elems[-1]: elems[0]}
    for i in range(G):
        perp_of[span1[i]] = perp1[i]
        perp_of[perp1[i]] = span1[i]
    check("U ∩ U^perp = 0 and U + U^perp = F_4^3 for every U in N",
          all(len(U & perp_of[U]) == 1 and len(U) * len(perp_of[U]) == 64 for U in elems), True)

    def lub(a, b):
        ups = [c for c in elems if a <= c and b <= c]
        least = [c for c in ups if all(c <= d for d in ups)]
        return least[0] if least else None

    def glb(a, b):
        downs = [c for c in elems if c <= a and c <= b]
        greatest = [c for c in downs if all(d <= c for d in downs)]
        return greatest[0] if greatest else None

    is_lattice = all(lub(a, b) is not None and glb(a, b) is not None for a in elems for b in elems)
    check("N is a lattice under inclusion", is_lattice, True)
    if is_lattice:
        check("orthomodular law  a <= b  =>  b = a v (b ^ a^perp)",
              all(lub(a, glb(b, perp_of[a])) == b for a in elems for b in elems if a <= b), True)
    if herm:
        disjoint = all(not set(f) & set(g) for f in fr for g in fr if f != g)
        joins_top = all(lub(span1[p], span1[q]) == elems[-1] for f in fr for g in fr if f != g for p in f for q in g)
        check("the four frames are disjoint and atoms of different frames join to the whole space", (disjoint, joins_top), (True, True))
        check("the coordinate frame is one of the four", tuple(sorted(good.index(e) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1)))) in fr, True)
        explicit = [tuple(sorted(good.index((1, x, y)) for x in (1, 2, 3) for y in (1, 2, 3) if MUL[x][y] == t)) for t in (1, 2, 3)]
        check("the other three are {(1, a, b) : ab = t} for t = 1, w, w^2", all(f in fr for f in explicit), True)
    else:
        # frames as vertices, a point joins the two frames through it
        adj = {k: set() for k in range(len(fr))}
        for p in per:
            a, b = [k for k, f in enumerate(fr) if p in f]
            adj[a].add(b)
            adj[b].add(a)
        regular = sorted(set(len(v) for v in adj.values())) == [3]
        girth5 = all(not (adj[a] & adj[b]) for a in adj for b in adj[a]) and \
            all(len(adj[a] & adj[b]) <= 1 for a in adj for b in adj if a != b)
        diam2 = all(b in adj[a] or adj[a] & adj[b] for a in adj for b in adj if a != b)
        check("frame graph: 10 vertices, 3-regular, no triangle or 4-cycle, diameter 2 (the Petersen graph)",
              (len(adj), regular, girth5, diam2), (10, True, True, True))
        lone = [good[p] for p in range(G) if p not in per]
        check("the non-isotropic point in no frame", lone, [(1, 1, 1)])
    # two-valued states: brute force over the atoms, additivity on every orthogonal pair of atoms
    cnt = 0
    for bits in range(1 << G):
        if all(sum(bits >> p & 1 for p in f) == 1 for f in fr):
            cnt += 1
    check("two-valued states on N (brute force over all 0/1 values of the atoms)", cnt, want["states"])
    free = G - len(per)
    check("the same count by the two searches used in Part 4", (count_by_frames(G, fr) << free, count_by_points(G, fr) << free),
          (want["states"], want["states"]))

# ---------------------------------------------------------------- Part 4
print("Part 4: F_4^2 and F_4^4")
for herm, want in ((True, (2, 1, 2)), (False, (4, 2, 4))):
    good, orth, fr = frames(2, herm)
    check(f"n = 2, {'Hermitian' if herm else 'sum x_i y_i'}: non-isotropic points, frames, assignments with one 1 in every frame",
          (len(good), len(fr), count_by_frames(len(good), fr)), want)
for herm, want in ((True, dict(pts=85, good=40, nfr=40, per=[4])), (False, dict(pts=85, good=64, nfr=160, per=[10]))):
    good, orth, fr = frames(4, herm)
    per = {}
    for f in fr:
        for p in f:
            per[p] = per.get(p, 0) + 1
    name = "Hermitian" if herm else "sum x_i y_i"
    check(f"{name}: points, non-isotropic, frames, frames through a point", (len(points(4)), len(good), len(fr), sorted(set(per.values()))),
          (want["pts"], want["good"], want["nfr"], want["per"]))
    check(f"{name}: every non-isotropic point lies in a frame", len(per), len(good))
    check(f"{name}: 0/1 assignments with exactly one 1 in every frame (two searches)", (count_by_frames(len(good), fr), count_by_points(len(good), fr)), (0, 0))
    if herm:
        H4, H4orth = good, orth

# forty vectors over Z[w], w^2 = -1 - w; an element a + b w is the pair (a, b)
def zmul(x, y):
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def zconj(x):
    a, b = x
    return (a - b, -b)


def zdot(u, v):
    s = (0, 0)
    for x, y in zip(u, v):
        m = zmul(x, zconj(y))
        s = (s[0] + m[0], s[1] + m[1])
    return s


def zneg(x):
    return (-x[0], -x[1])


W = [(1, 0), (0, 1), (-1, -1)]                    # 1, w, w^2
ONE, ZERO = (1, 0), (0, 0)
rays = [tuple(ONE if i == j else ZERO for i in range(4)) for j in range(4)]
for a in range(3):
    for b in range(3):
        rays += [(ZERO, ONE, zneg(W[a]), W[b]), (ONE, ZERO, zneg(W[a]), zneg(W[b])),
                 (ONE, zneg(W[a]), ZERO, W[b]), (ONE, W[a], W[b], ZERO)]
red = [tuple((x[0] & 1) ^ (2 if x[1] & 1 else 0) for x in r) for r in rays]
check("the forty vectors reduce mod 2 to the forty non-isotropic Hermitian points, one each", sorted(red) == sorted(H4), True)
same = True
n_orth = 0
for i in range(40):
    for j in range(i + 1, 40):
        c_orth = zdot(rays[i], rays[j]) == (0, 0)
        f_orth = H4.index(red[j]) in H4orth[H4.index(red[i])]
        same = same and c_orth == f_orth
        n_orth += c_orth
check("orthogonal in C^4 exactly when orthogonal over F_4; orthogonal pairs", (same, n_orth), (True, 240))

# ---------------------------------------------------------------- Part 5
print("Part 5: affine maps of F_4^3")
V3 = list(itertools.product(range(4), repeat=3))


def apply(A, x):
    return tuple(MUL[A[3 * i]][x[0]] ^ MUL[A[3 * i + 1]][x[1]] ^ MUL[A[3 * i + 2]][x[2]] for i in range(3))


rank_hist = {}
n_aff_idem = 0
images = set()
diag_idem = 0
for A in itertools.product(range(4), repeat=9):
    cols = [apply(A, e) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
    if any(apply(A, c) != c for c in cols):       # A^2 = A  <=>  A fixes its columns
        continue
    img = frozenset(apply(A, x) for x in V3)
    r = {1: 0, 4: 1, 16: 2, 64: 3}[len(img)]
    rank_hist[r] = rank_hist.get(r, 0) + 1
    kernel = [x for x in V3 if apply(A, x) == (0, 0, 0)]
    is_diag = all(A[3 * i + j] == 0 for i in range(3) for j in range(3) if i != j)
    for b in kernel:                              # x -> Ax + b is idempotent  <=>  A^2 = A and Ab = 0
        n_aff_idem += 1
        images.add(frozenset(tuple(u ^ v for u, v in zip(y, b)) for y in img))
        diag_idem += is_diag
check("affine maps", 4 ** 12, 4096 ** 2)
check("idempotent matrices by rank", dict(sorted(rank_hist.items())), {0: 1, 1: 336, 2: 336, 3: 1})
check("idempotent affine maps", n_aff_idem, 6785)
size_hist = {}
for im in images:
    size_hist[len(im)] = size_hist.get(len(im), 0) + 1
check("their images, by size: all 485 non-empty affine subspaces", dict(sorted(size_hist.items())), {1: 64, 4: 336, 16: 84, 64: 1})
check("idempotents with a diagonal matrix (the 125 of the axis-wise monoid)", diag_idem, 125)

print(f"time {time.time() - T0:.0f} s")
if all(CHECKS):
    print("RESULT: as stated")
    sys.exit(0)
print("RESULT: MISMATCH")
sys.exit(1)
