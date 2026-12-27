"""Independent exact recomputation of the finite claims of Section 38.64.

Integers and fractions only; exhaustive enumeration wherever the claim is finite.
Run: python3 ch38-s64-num-audit.py [--control]
Exit code 2 when a recomputed value differs from the page value.
"""
import os
import sys
from fractions import Fraction
from itertools import combinations, product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ch38_s60_s64_num_audit_common as C  # noqa: E402

F = Fraction
OMEGA64 = frozenset(range(64))


def aff(S):
    """One-step F2-affine hull {x ^ y ^ z : x, y, z in S}."""
    S = list(S)
    D = {x ^ y for x in S for y in S}
    return frozenset(d ^ z for d in D for z in S)


def lit(var, positive):
    return (var, positive)


def implication_graph(clauses):
    """2-SAT clauses as pairs of literals (var, positive); edges not-u -> v, not-v -> u."""
    edges = []
    for u, v in clauses:
        edges.append(((u[0], not u[1]), v))
        edges.append(((v[0], not v[1]), u))
    return edges


def neq_clauses(i, j):
    """b_i != b_j as (b_i or b_j) and (not b_i or not b_j)."""
    return [(lit(i, True), lit(j, True)), (lit(i, False), lit(j, False))]


def sat2(w, clauses):
    return all(((C.bit(w, u[0]) == 1) == u[1]) or ((C.bit(w, v[0]) == 1) == v[1]) for u, v in clauses)


def chart(vars_, forbidden):
    return C.avoid(vars_, forbidden)


def main(control):
    A = C.Audit("Section 38.64 finite claims", control)

    # C01-C06 idempotents and flat images
    idem = C.idempotents()
    prof = [sum(1 for P in idem if C.rank(P) == r) for r in range(4)]
    A.check("38.64-C01 125 idempotents with rank profile [64, 48, 12, 1] (= 5^3)", (125, [64, 48, 12, 1], 125),
            (len(idem), prof, 5 ** 3))
    A.check("38.64-C02 Aff(im T_P) = im T_P for all 125 idempotents", 125,
            sum(1 for P in idem if aff(C.image(P)) == C.image(P)))
    images = {}
    for H in range(4096):
        images.setdefault(C.image(H), []).append(H)
    flat_all = all(aff(S) == S for S in images)
    A.check("38.64-C03 every one of the 4096 images is F2-affine (Aff(S) = S)", (True, 4096),
            (flat_all, sum(len(v) for S, v in images.items() if aff(S) == S)),
            "distinct images: %d" % len(images))
    img_set = set(images)
    inter_ok, empty_seen = True, False
    for S, T in combinations(list(images), 2):
        I = S & T
        if I:
            inter_ok &= I in img_set and aff(I) == I
        else:
            empty_seen = True
    A.check("38.64-C04 nonempty pairwise intersections of images stay flat; disjoint parallel slices occur",
            (True, True), (inter_ok, empty_seen))
    i1 = C.image(1066) & C.image(1130)
    i2 = C.image(1282) & C.image(1096)
    A.check("38.64-C05 im(1066) & im(1130) = im(1282) & im(1096) = {10,26,42,58}; 10^26^42 = 58; closed",
            (frozenset({10, 26, 42, 58}), frozenset({10, 26, 42, 58}), 58, True),
            (i1, i2, 10 ^ 26 ^ 42, aff(i1) == i1))
    A.check("38.64-C06 1066 = (16,42) rank 1 with 4-point image equal to im(1034); 1034 = (16,10) idempotent",
            ((16, 42), 1, 4, True, (16, 10), True),
            (C.split(1066), C.rank(1066), len(C.image(1066)), C.image(1066) == C.image(1034),
             C.split(1034), C.is_idempotent(1034)))
    A.check("38.64-C07 1130 = (17,42) rank 2, 16 points; 1282 = (20,2), 1096 = (17,8) idempotent planes; 1282*1096 = 1034",
            ((17, 42), 2, 16, (20, 2), (17, 8), True, True, 16, 16, 1034),
            (C.split(1130), C.rank(1130), len(C.image(1130)), C.split(1282), C.split(1096),
             C.is_idempotent(1282), C.is_idempotent(1096), len(C.image(1282)), len(C.image(1096)),
             C.star(1282, 1096)))
    A.check("38.64-C07b (English edition only) im(1130) is the flat of the idempotent 1096: both equal {x : x_1 = 2}",
            (True, True), (C.image(1130) == C.image(1096),
                           C.image(1096) == frozenset(x for x in range(64) if C.axes(x)[1] == 2)))
    dims = {r: len(C.image(next(P for P in idem if C.rank(P) == r))) for r in range(4)}
    A.check("38.64-C08 F4-rank 3,2,1,0 gives F2-dimension 6,4,2,0 and size 64,16,4,1",
            ([64, 16, 4, 1], [6, 4, 2, 0]),
            ([dims[r] for r in (3, 2, 1, 0)], [dims[r].bit_length() - 1 for r in (3, 2, 1, 0)]))

    # C09-C11 the Chair7 cavity and its one-step hull
    chair = C.avoid((0, 1, 2), [(1, 1, 1)])
    A.check("38.64-C09 |Chair7_(0,1,2)^(1,1,1)| = 56 (7/8)", (56, F(7, 8)), (len(chair), F(len(chair), 64)))
    hull_ok = all(((8 * h + 3) in chair) and (4 in chair) and (0 in chair) and ((8 * h + 3) ^ 4 ^ 0 == 8 * h + 7)
                  and (8 * h + 7) not in chair for h in range(8))
    A.check("38.64-C10 (8h+3) ^ 4 ^ 0 = 8h + 7 refills all 8 forbidden states; Aff(Chair7) = Omega64, mask 2^64 - 1",
            (True, 64, 2 ** 64 - 1), (hull_ok, len(aff(chair)), C.mask_of(aff(chair))))
    A.check("38.64-C11 low bits of 3, 4, 0, 7 are (1,1,0), (0,0,1), (0,0,0), (1,1,1); 3 ^ 4 ^ 0 = 7",
            ((1, 1, 0), (0, 0, 1), (0, 0, 0), (1, 1, 1), 7),
            tuple(C.pattern(x, (0, 1, 2)) for x in (3, 4, 0, 7)) + (3 ^ 4 ^ 0,))
    lift_ok = True
    for r in range(1, 4):
        for mask in range(2 ** (2 ** r)):
            allowed = [p for k, p in enumerate(product((0, 1), repeat=r)) if (mask >> k) & 1]
            lifted = sum(1 for w in range(64) if C.pattern(w, tuple(range(r))) in set(allowed))
            lift_ok &= lifted == len(allowed) * 2 ** (6 - r)
    A.check("38.64-C12 a subsystem on r bits lifts with factor 2^(6-r) (all subsets, r = 1..3)", True, lift_ok)

    # C13-C15 loop holonomy
    h1, _ = C.fold([2730, 1344, 4053, 2730])
    fix1 = frozenset(x for x in range(64) if C.act(h1, x) == x)
    A.check("38.64-C13 2730 * 4053 * 1344 * 2730 = 2730 = (42,42); Fix = {63} (1/64)",
            (2730, 2730, (42, 42), frozenset({63}), F(1, 64)),
            (h1, C.star(2730, C.star(4053, C.star(1344, 2730))), C.split(h1), fix1, F(len(fix1), 64)))
    h2, _ = C.fold([2730, 4053, 1386])
    fix2 = frozenset(x for x in range(64) if C.act(h2, x) == x)
    A.check("38.64-C14 1386 * 4053 * 2730 = 1386 = (21,42); Fix = empty (0/64)",
            (1386, (21, 42), frozenset(), F(0)), (h2, C.split(h2), fix2, F(len(fix2), 64)))
    fix_flat = all((not S) or aff(S) == S for S in
                   (frozenset(x for x in range(64) if C.act(H, x) == x) for H in range(4096)))
    A.check("38.64-C15 every fixed-point set Fix(H), H in M4096, is empty or F2-affine", True, fix_flat)

    # C16-C19 2-SAT
    two_clauses = [((i, si), (j, sj)) for i, j in combinations(range(6), 2) for si in (True, False) for sj in (True, False)]
    A.check("38.64-C16 every 2-clause on two distinct bits keeps 48/64 = 3/4; 12 signed literals",
            (True, 12), (all(sum(1 for w in range(64) if sat2(w, [c])) == 48 for c in two_clauses),
                         len([(v, s) for v in range(6) for s in (True, False)])))
    x, y, z = 0, 1, 2
    e_same = implication_graph([(lit(x, True), lit(y, True)), (lit(x, True), lit(z, True))])
    e_anti = implication_graph([(lit(x, True), lit(y, True)), (lit(x, False), lit(z, True))])
    outdeg = lambda edges: max(sum(1 for a, _ in edges if a == u) for u, _ in edges)
    A.check("38.64-C17 (x|y)&(x|z): not-x has out-degree 2; (x|y)&(not-x|z): maximum out-degree 1",
            (2, 1), (sum(1 for a, _ in e_same if a == (x, False)), outdeg(e_anti)))
    ring = neq_clauses(0, 1) + neq_clauses(1, 2) + neq_clauses(2, 3) + neq_clauses(3, 0)
    er = implication_graph(ring)
    lits4 = [(v, s) for v in range(4) for s in (True, False)]
    comps = C.sccs(lits4, er)
    b0_out = frozenset(b for a, b in er if a == (0, True))
    secs = frozenset(w for w in range(64) if sat2(w, ring))
    A.check("38.64-C18 even ring: b0 -> not-b1, not-b3; SCCs {b0,~b1,b2,~b3}, {~b0,b1,~b2,b3}; sections {5,10,21,26,37,42,53,58}",
            (frozenset({(1, False), (3, False)}),
             frozenset({frozenset({(0, True), (1, False), (2, True), (3, False)}),
                        frozenset({(0, False), (1, True), (2, False), (3, True)})}),
             frozenset({5, 10, 21, 26, 37, 42, 53, 58}), F(1, 8), 8),
            (b0_out, frozenset(comps), secs, F(len(secs), 64), 2 * 2 ** 2))
    odd = neq_clauses(0, 1) + neq_clauses(1, 2) + neq_clauses(2, 0)
    eo = implication_graph(odd)
    lits3 = [(v, s) for v in range(3) for s in (True, False)]
    comps_o = C.sccs(lits3, eo)
    path = [(0, True), (1, False), (2, True), (0, False), (1, True), (2, False), (0, True)]
    A.check("38.64-C19 odd ring: one SCC with all 6 literals, the printed cycle exists, 0 sections",
            (1, 6, True, 0), (len(comps_o), len(comps_o[0]), all((a, b) in eo for a, b in zip(path, path[1:])),
                              sum(1 for w in range(64) if sat2(w, odd))))

    # C20-C22 the Chair7 path
    T = [((0, 1, 2), (1, 1, 1)), ((1, 2, 3), (0, 1, 0)), ((2, 3, 4), (1, 0, 1)), ((3, 4, 5), (0, 0, 0))]
    enc = lambda p, q: p + 2 * q
    v1 = [0] * 4
    for b0, b1, b2 in product((0, 1), repeat=3):
        if (b0, b1, b2) != T[0][1]:
            v1[enc(b1, b2)] += 1
    v2 = [0] * 4
    for b1, b2, b3 in product((0, 1), repeat=3):
        if (b1, b2, b3) != T[1][1]:
            v2[enc(b2, b3)] += v1[enc(b1, b2)]
    v3 = [0] * 4
    for b2, b3, b4 in product((0, 1), repeat=3):
        if (b2, b3, b4) != T[2][1]:
            v3[enc(b3, b4)] += v2[enc(b2, b3)]
    final = sum(v3[enc(b3, b4)] for b3, b4, b5 in product((0, 1), repeat=3) if (b3, b4, b5) != T[3][1])
    brute = len(frozenset.intersection(*[C.avoid(v, [k]) for v, k in T]))
    A.check("38.64-C20 boundary vectors (2,2,2,1) -> (4,1,4,3) -> (5,7,4,7), total 41 = brute force",
            ([2, 2, 2, 1], [4, 1, 4, 3], [5, 7, 4, 7], 41, 41), (v1, v2, v3, final, brute))
    forb = [OMEGA64 - C.avoid(v, [k]) for v, k in T]
    pair_terms = [len(forb[a] & forb[b]) for a, b in combinations(range(4), 2)]
    triple_terms = [len(forb[a] & forb[b] & forb[c]) for a, b, c in combinations(range(4), 3)]
    quad = len(forb[0] & forb[1] & forb[2] & forb[3])
    ie = 64 - sum(len(f) for f in forb) + sum(pair_terms) - sum(triple_terms) + quad
    A.check("38.64-C21 inclusion-exclusion 64 - 4*8 + (0+2+1+4+2+0) - 0 = 41 = 64 - 32 + 9 (41/64)",
            ([8, 8, 8, 8], [0, 2, 1, 4, 2, 0], 0, 41, 41, F(41, 64)),
            ([len(f) for f in forb], pair_terms, sum(triple_terms) + quad, ie, 64 - 32 + 9, F(final, 64)))
    A.check("38.64-C22 last step 5*1 + 7*2 + 4*2 + 7*2", 41, 5 * 1 + 7 * 2 + 4 * 2 + 7 * 2)

    # C23-C28 the C4 cover on the equator
    U = [((1, 2, 3), [(0, 0, 0), (1, 1, 1)]), ((0, 2, 3), [(0, 1, 0), (1, 0, 1)]),
         ((0, 1, 3), [(1, 1, 0), (0, 0, 1)]), ((0, 1, 2), [(0, 1, 0), (1, 0, 1)])]
    S = [chart(v, f) for v, f in U]
    shared = [tuple(sorted(set(U[k][0]) & set(U[(k + 1) % 4][0]))) for k in range(4)]
    pair_i = [S[k] & S[(k + 1) % 4] for k in range(4)]
    proj_full = [len({C.pattern(w, shared[k]) for w in pair_i[k]}) for k in range(4)]
    loo = tuple(len(frozenset.intersection(*[S[j] for j in range(4) if j != k])) for k in range(4))
    A.check("38.64-C23 charts keep 48 each; overlaps (2,3),(0,3),(0,1),(1,2) keep 32; projections 4/4; 8 punctures",
            ([48] * 4, [(2, 3), (0, 3), (0, 1), (1, 2)], [32] * 4, [4] * 4, 8),
            ([len(s) for s in S], shared, [len(p) for p in pair_i], proj_full, sum(len(f) for _, f in U)))
    A.check("38.64-C24 leave-one-out sections (16,16,16,16) and full intersection empty (0/64)",
            ((16, 16, 16, 16), 0, F(0)), (loo, len(frozenset.intersection(*S)), F(len(frozenset.intersection(*S)), 64)))
    four = list(product((0, 1), repeat=4))

    def ok4(a, k):
        v, f = U[k]
        return tuple(a[i] for i in v) not in f

    single = [sum(1 for a in four if ok4(a, k)) for k in range(4)]
    adj = [sum(1 for a in four if ok4(a, k) and ok4(a, (k + 1) % 4)) for k in range(4)]
    tri = [sum(1 for a in four if all(ok4(a, j) for j in range(4) if j != k)) for k in range(4)]
    viol = [sum(1 for k in range(4) if not ok4(a, k)) for a in four]
    A.check("38.64-C25 4-bit counts: single 12, adjacent pair 8, three charts 4, all four 0; each assignment fails exactly one chart",
            ([12] * 4, [8] * 4, [4] * 4, 0, [1] * 16, [4, 4, 4, 4]),
            (single, adj, tri, sum(1 for a in four if all(ok4(a, k) for k in range(4))), viol,
             [sum(1 for a in four if not ok4(a, k)) for k in range(4)]))
    nonadj = [sum(1 for a in four if ok4(a, 0) and ok4(a, 2)), sum(1 for a in four if ok4(a, 1) and ok4(a, 3))]
    A.check("38.64-C25b ambient factor 2^2 = 4 from bits 4, 5 (12*4 = 48, 8*4 = 32, 4*4 = 16)", (48, 32, 16),
            (single[0] * 4, adj[0] * 4, tri[0] * 4), "non-adjacent pairs keep %s at the 4-bit level" % nonadj)
    def betti1(vs, es):
        vs = list(vs)
        parent = {v: v for v in vs}

        def find(v):
            while parent[v] != v:
                v = parent[v]
            return v

        comps = len(vs)
        for u, v in es:
            a, b = find(u), find(v)
            if a != b:
                parent[a] = b
                comps -= 1
        return len(es) - len(vs) + comps

    def primal(triads):
        return sorted({tuple(sorted(e)) for tr in triads for e in combinations(tr, 2)})

    def chart_meet(triads, k):
        return [(a, b) for a, b in combinations(range(len(triads)), 2) if len(set(triads[a]) & set(triads[b])) >= k]

    def readings(triads):
        nv = sorted({v for tr in triads for v in tr})
        out = []
        for name, vs, es in (("charts sharing a 2-bit collar", range(len(triads)), chart_meet(triads, 2)),
                             ("charts sharing any variable", range(len(triads)), chart_meet(triads, 1)),
                             ("primal variable graph", nv, primal(triads))):
            out.append("%s: b1 = %d, tw = %d" % (name, betti1(vs, es), C.treewidth(vs, es)))
        return "other readings -- " + "; ".join(out)

    cyc = [(0, 1), (1, 2), (2, 3), (3, 0)]
    A.check("38.64-C26 designated collar cycle C4 (page reading): b1 = 1, tw = 2", (1, 2),
            (betti1(range(4), cyc), C.treewidth(range(4), cyc)), readings([v for v, _ in U]))
    path_edges = [(0, 1), (1, 2), (2, 3)]
    A.check("38.64-C26b chart path T0-T1-T2-T3 (page reading, tree of charts): b1 = 0, tw = 1", (0, 1),
            (betti1(range(4), path_edges), C.treewidth(range(4), path_edges)), readings([v for v, _ in T]))
    supports = [frozenset(v) for v, _ in U]
    pairs_ne = sum(1 for a, b in combinations(supports, 2) if a & b)
    triples_ne = sum(1 for a, b, c in combinations(supports, 3) if a & b & c)
    quad_e = not (supports[0] & supports[1] & supports[2] & supports[3])
    # simplicial cochains of the nerve: vertices 4, edges 6, triangles 4 (boundary of a tetrahedron)
    verts = list(range(4))
    edges = list(combinations(verts, 2))
    tris = list(combinations(verts, 3))
    d0 = [[(1 if v == e[1] else -1 if v == e[0] else 0) for v in verts] for e in edges]
    d1 = [[0] * len(edges) for _ in tris]
    for ti, t in enumerate(tris):
        for k in range(3):
            face = t[:k] + t[k + 1:]
            d1[ti][edges.index(face)] = (-1) ** k
    r0, r1 = C.q_rank(d0), C.q_rank(d1)
    H0, H1, H2 = len(verts) - r0, len(edges) - r0 - r1, len(tris) - r1
    A.check("38.64-C27 nerve: 6 nonempty pairs, 4 nonempty triples, empty quadruple; H^0 = 1, H^1 = 0, H^2 = 1 (nonzero)",
            (6, 4, True, 1, 0, 1), (pairs_ne, triples_ne, quad_e, H0, H1, H2))

    # C28-C30 half-throat and the 11-clause lock
    U_half = U[:3] + [((0, 1, 2), [(1, 0, 1)])]
    S_half = [chart(v, f) for v, f in U_half]
    four_sol = [a for a in four if all(tuple(a[i] for i in v) not in f for v, f in U_half)]
    open_set = frozenset.intersection(*S_half)
    A.check("38.64-C28 half-open U3: 4-bit solutions (0,1,0,b3), 2 x 4 = 8 sections (8/64 = 1/8)",
            ([(0, 1, 0, 0), (0, 1, 0, 1)], 8, F(1, 8)), (four_sol, len(open_set), F(len(open_set), 64)))
    extra = [((1, 4, 5), (1, 1, 1)), ((1, 4, 5), (1, 0, 0)), ((1, 4, 5), (1, 1, 0)), ((1, 3, 5), (1, 0, 1))]
    clauses11 = [(v, k) for v, fs in U_half for k in fs] + extra
    locked = frozenset(w for w in range(64) if all(C.pattern(w, v) != k for v, k in clauses11))
    A.check("38.64-C29 11 Chair7 clauses lock the unique section {42} = (0,1,0,1,0,1), 1/64, mask 2^42",
            (11, frozenset({42}), (0, 1, 0, 1, 0, 1), F(1, 64), "0x0000040000000000"),
            (len(clauses11), locked, C.pattern(42, range(6)), F(len(locked), 64), C.hex64(C.mask_of(locked))))
    A.check("38.64-C29b on the half-open set the (1,4,5) clauses force (b4,b5) = (0,1) and the (1,3,5) clause forces b3 = 1",
            ({(0, 1)}, {1}),
            ({C.pattern(w, (4, 5)) for w in open_set if all(C.pattern(w, v) != k for v, k in extra[:3])},
             {C.bit(w, 3) for w in locked}))
    checks42 = sum(1 for v, k in clauses11 if C.pattern(42, v) != k)
    rejected = sum(1 for w in range(64) if w != 42 and any(C.pattern(w, v) == k for v, k in clauses11))
    A.check("38.64-C30 verifying 42 takes 11 three-bit lookups, 11/11 pass; every other state (63) fails one",
            (11, 63), (checks42, rejected))
    return A.report()


if __name__ == "__main__":
    C.selftest_f4()
    C.run(main)
