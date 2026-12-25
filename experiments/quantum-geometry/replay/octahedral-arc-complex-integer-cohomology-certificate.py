#!/usr/bin/env python3
"""Replay for the note "Integer cohomology of the octahedral arc complex".

Standard library only.  Every check prints one line starting with [ok] or
[FAIL].  When all checks pass the last line is "RESULT: as stated" and the
exit status is 0; otherwise the last line is "RESULT: FAILED" and the exit
status is 1.

Usage:
    python3 -B octahedral-arc-complex-integer-cohomology-certificate.py [--levels N]

N (default 5) is the deepest refinement level that is built and checked:
levels 1..N of the midpoint subdivision of O_wh and of O, and of the
arc-only refinement of O_wh.

Conventions (Section 38.59.2.2 of the book).
  Poles: +X, -X, +Y, -Y, +Z, -Z, indices 0..5.
  Arcs: the twelve quarter arcs on the great circles XY, YZ, XZ, numbered
    4 * plane + quadrant with plane 0 = XY, 1 = YZ, 2 = XZ and the quadrants
    of (first axis, second axis) in the order (+,+), (-,+), (-,-), (+,-).
    Bit i of a 12-bit code is arc i, so 2113 = 0x841 is the set of arcs 0, 6, 11.
  Orientation for integer coefficients (immaterial mod 2, fixed here): every
    arc runs from its pole on the first axis of its plane to its pole on the
    second axis (XY: x to y, YZ: y to z, XZ: x to z).  The eight faces are the
    octant triangles, oriented by the outward normal.
  O_wh is O with the two open faces (+,+,+) and (-,-,-) removed.
  Cochains are dicts {cell index: integer}; a coboundary matrix is a list of
  rows, one row per cell of the higher dimension, each row a dict.
"""

import heapq
import itertools
import sys
import time

T0 = time.time()
COUNT = [0]
FAILED = []


def check(ok, text):
    COUNT[0] += 1
    print(('[ok] ' if ok else '[FAIL] ') + text, flush=True)
    if not ok:
        FAILED.append(text)


# ---------------------------------------------------------------------------
# Integer and mod-2 linear algebra
# ---------------------------------------------------------------------------

def dense_diagonal(mat):
    """Diagonalise a dense integer matrix by unimodular row and column
    operations; return the absolute values of the non-zero diagonal entries."""
    a = [row[:] for row in mat]
    m = len(a)
    n = len(a[0]) if m else 0
    out = []
    t = 0
    while t < m and t < n:
        best = None
        for i in range(t, m):
            for j in range(t, n):
                if a[i][j] and (best is None or abs(a[i][j]) < best[0]):
                    best = (abs(a[i][j]), i, j)
        if best is None:
            break
        _, i, j = best
        a[t], a[i] = a[i], a[t]
        for row in a:
            row[t], row[j] = row[j], row[t]
        while True:
            p = a[t][t]
            clean = True
            for i in range(t + 1, m):
                if a[i][t]:
                    q = a[i][t] // p
                    for jj in range(t, n):
                        a[i][jj] -= q * a[t][jj]
                    clean = clean and not a[i][t]
            for j in range(t + 1, n):
                if a[t][j]:
                    q = a[t][j] // p
                    for ii in range(t, m):
                        a[ii][j] -= q * a[ii][t]
                    clean = clean and not a[t][j]
            if clean:
                break
            best = (abs(a[t][t]), t, t)
            for i in range(t + 1, m):
                if a[i][t] and abs(a[i][t]) < best[0]:
                    best = (abs(a[i][t]), i, t)
            for j in range(t + 1, n):
                if a[t][j] and abs(a[t][j]) < best[0]:
                    best = (abs(a[t][j]), t, j)
            _, i, j = best
            if i != t:
                a[t], a[i] = a[i], a[t]
            if j != t:
                for row in a:
                    row[t], row[j] = row[j], row[t]
        out.append(abs(a[t][t]))
        t += 1
    return out


def invariants(rows):
    """Rank and the list of diagonal entries > 1 of a unimodular
    diagonalisation of the integer matrix given by its rows (dicts).
    Pivots of absolute value 1 are eliminated first by row operations; such a
    pivot splits off a diagonal entry 1.  What is left is diagonalised by
    dense_diagonal.  The cokernel of the matrix is free of torsion exactly
    when the returned list is empty."""
    rows = [{c: v for c, v in r.items() if v} for r in rows]
    alive = {i for i, r in enumerate(rows) if r}
    cols = {}
    for i in alive:
        for c in rows[i]:
            cols.setdefault(c, set()).add(i)
    heap = [(len(rows[i]), i) for i in alive]
    heapq.heapify(heap)
    rank = 0
    while heap:
        length, i = heapq.heappop(heap)
        if i not in alive or len(rows[i]) != length:
            continue
        piv = rows[i]
        units = [c for c, v in piv.items() if v in (1, -1)]
        if not units:
            continue
        c = min(units, key=lambda cc: len(cols[cc]))
        v = piv[c]
        for j in list(cols[c]):
            if j == i:
                continue
            rj = rows[j]
            f = rj[c] * v
            for cc, vv in piv.items():
                nv = rj.get(cc, 0) - f * vv
                if nv:
                    if cc not in rj:
                        cols.setdefault(cc, set()).add(j)
                    rj[cc] = nv
                elif cc in rj:
                    del rj[cc]
                    cols[cc].discard(j)
            if rj:
                heapq.heappush(heap, (len(rj), j))
            else:
                alive.discard(j)
        for cc in piv:
            cols[cc].discard(i)
        alive.discard(i)
        rank += 1
    rest = [rows[i] for i in alive if rows[i]]
    big = []
    if rest:
        keys = sorted({c for r in rest for c in r})
        pos = {c: k for k, c in enumerate(keys)}
        dense = [[0] * len(keys) for _ in rest]
        for row, r in zip(dense, rest):
            for c, v in r.items():
                row[pos[c]] = v
        d = dense_diagonal(dense)
        rank += len(d)
        big = sorted(x for x in d if x > 1)
    return rank, big


def rank_mod2(vectors):
    basis = {}
    r = 0
    for v in vectors:
        while v:
            h = v.bit_length() - 1
            if h in basis:
                v ^= basis[h]
            else:
                basis[h] = v
                r += 1
                break
    return r


def to_mask(cochain):
    m = 0
    for c, v in cochain.items():
        if v % 2:
            m |= 1 << c
    return m


def apply(rows, cochain):
    """Matrix (list of row dicts) times a cochain (dict)."""
    out = {}
    for i, r in enumerate(rows):
        s = sum(v * cochain.get(c, 0) for c, v in r.items())
        if s:
            out[i] = s
    return out


def matmul(a_rows, b_rows):
    """(a b) for sparse matrices given by row dicts; a is m x p, b is p x n."""
    out = []
    for r in a_rows:
        acc = {}
        for k, v in r.items():
            for c, w in b_rows[k].items():
                acc[c] = acc.get(c, 0) + v * w
        out.append({c: v for c, v in acc.items() if v})
    return out


def same(a_rows, b_rows):
    return len(a_rows) == len(b_rows) and all(
        {c: v for c, v in r.items() if v} == {c: v for c, v in s.items() if v}
        for r, s in zip(a_rows, b_rows))


def transpose(rows, ncols):
    out = [dict() for _ in range(ncols)]
    for i, r in enumerate(rows):
        for c, v in r.items():
            out[c][i] = v
    return out


def pair(cochain, chain):
    return sum(v * chain.get(c, 0) for c, v in cochain.items())


# ---------------------------------------------------------------------------
# Complexes
# ---------------------------------------------------------------------------

def sides(face):
    """The directed boundary edges of a face given as a cyclic vertex sequence."""
    return [(face[i], face[(i + 1) % len(face)]) for i in range(len(face))]


def make_complex(nv, edges, faces):
    """edges: oriented pairs (tail, head); faces: cyclic vertex sequences, the
    order giving the orientation (triangles, or polygons for the arc-only
    refinement)."""
    edge_index = {frozenset(e): k for k, e in enumerate(edges)}
    d0 = [{t: -1, h: 1} for (t, h) in edges]
    d1 = []
    for face in faces:
        row = {}
        for (u, w) in sides(face):
            k = edge_index[frozenset((u, w))]
            row[k] = row.get(k, 0) + (1 if edges[k] == (u, w) else -1)
        d1.append({c: v for c, v in row.items() if v})
    return {'nv': nv, 'edges': edges, 'faces': faces, 'edge_index': edge_index,
            'face_index': {frozenset(f): k for k, f in enumerate(faces)},
            'd0': d0, 'd1': d1}


def cohomology(cx):
    nv, ne, nf = cx['nv'], len(cx['edges']), len(cx['faces'])
    r0, t0 = invariants(cx['d0'])
    r1, t1 = invariants(cx['d1'])
    return ((nv - r0, []), (ne - r1 - r0, t0), (nf - r1, t1)), (r0, r1)


def show(h):
    parts = []
    for rank, tors in h:
        s = ' + '.join(['Z'] * rank + ['Z/%d' % d for d in tors])
        parts.append(s if s else '0')
    return '(' + ', '.join(parts) + ')'


def subdivide(cx):
    """Midpoint subdivision: a new vertex on every edge, every triangle cut
    into four.  Halves of an edge keep its direction, sub-triangles keep the
    orientation of their triangle, the three inner edges run along the
    boundary of the middle sub-triangle.  Returns the finer complex, the
    subdivision chain maps (as lists, per coarse cell, of (fine cell, sign)),
    the vertex map theta (midpoint -> tail of its edge, old vertex fixed) and
    the carrier (coarse vertex set) of every fine edge and face."""
    nv, edges, faces = cx['nv'], cx['edges'], cx['faces']
    mid = {k: nv + k for k in range(len(edges))}
    new_edges, sd1, carrier1 = [], [], []
    for k, (t, h) in enumerate(edges):
        m = mid[k]
        sd1.append([(len(new_edges), 1), (len(new_edges) + 1, 1)])
        new_edges += [(t, m), (m, h)]
        carrier1 += [frozenset((t, h))] * 2
    new_faces, sd2, carrier2 = [], [], []
    for (a, b, c) in faces:
        ei = cx['edge_index']
        mab = mid[ei[frozenset((a, b))]]
        mbc = mid[ei[frozenset((b, c))]]
        mca = mid[ei[frozenset((c, a))]]
        new_edges += [(mab, mbc), (mbc, mca), (mca, mab)]
        carrier1 += [frozenset((a, b, c))] * 3
        kids = [(a, mab, mca), (mab, b, mbc), (mca, mbc, c), (mab, mbc, mca)]
        sd2.append([(len(new_faces) + q, 1) for q in range(4)])
        new_faces += kids
        carrier2 += [frozenset((a, b, c))] * 4
    theta = list(range(nv)) + [edges[k][0] for k in range(len(edges))]
    fine = make_complex(nv + len(edges), new_edges, new_faces)
    sd0 = [[(v, 1)] for v in range(nv)]
    return fine, (sd0, sd1, sd2), theta, (carrier1, carrier2)


def rho_matrices(sd):
    """The cochain maps rho = transpose of the subdivision chain maps, as row
    dicts: row = coarse cell, entries on the fine cells it is cut into."""
    return [[{c: s for c, s in lst} for lst in sdn] for sdn in sd]


def theta_matrices(coarse, fine, theta):
    """theta^*: C^n(coarse) -> C^n(fine); row = fine cell.  Returns the three
    matrices and a flag telling whether theta is simplicial."""
    simplicial = True
    m0 = [{theta[v]: 1} for v in range(fine['nv'])]
    m1 = []
    for (u, w) in fine['edges']:
        tu, tw = theta[u], theta[w]
        if tu == tw:
            m1.append({})
            continue
        k = coarse['edge_index'].get(frozenset((tu, tw)))
        if k is None:
            simplicial = False
            m1.append({})
            continue
        m1.append({k: 1 if coarse['edges'][k] == (tu, tw) else -1})
    m2 = []
    for (a, b, c) in fine['faces']:
        img = (theta[a], theta[b], theta[c])
        if len(set(img)) < 3:
            m2.append({})
            continue
        k = coarse['face_index'].get(frozenset(img))
        if k is None:
            simplicial = False
            m2.append({})
            continue
        f = coarse['faces'][k]
        rotations = {f, (f[1], f[2], f[0]), (f[2], f[0], f[1])}
        m2.append({k: 1 if img in rotations else -1})
    return (m0, m1, m2), simplicial


def boundary_cycles(cx):
    """Lengths of the cycles formed by the edges that lie in exactly one face,
    or None if those edges do not form disjoint cycles."""
    count = {}
    for face in cx['faces']:
        for e in sides(face):
            k = cx['edge_index'][frozenset(e)]
            count[k] = count.get(k, 0) + 1
    if any(v > 2 for v in count.values()):
        return None
    bd = [cx['edges'][k] for k, v in count.items() if v == 1]
    adj = {}
    for (u, w) in bd:
        adj.setdefault(u, []).append(w)
        adj.setdefault(w, []).append(u)
    if any(len(x) != 2 for x in adj.values()):
        return None
    seen, lengths = set(), []
    for s in adj:
        if s in seen:
            continue
        stack, size = [s], 0
        seen.add(s)
        while stack:
            u = stack.pop()
            size += 1
            for w in adj[u]:
                if w not in seen:
                    seen.add(w)
                    stack.append(w)
        lengths.append(size)
    return sorted(lengths)


def coherent(cx):
    """Every edge lies in at most two faces, and in opposite directions when
    it lies in two (the face orientations fit together)."""
    seen = {}
    for face in cx['faces']:
        for e in sides(face):
            if e in seen:
                return False
            seen[e] = True
    return True


def connected(cx):
    adj = {v: [] for v in range(cx['nv'])}
    for (u, w) in cx['edges']:
        adj[u].append(w)
        adj[w].append(u)
    seen, stack = {0}, [0]
    while stack:
        u = stack.pop()
        for w in adj[u]:
            if w not in seen:
                seen.add(w)
                stack.append(w)
    return len(seen) == cx['nv']


# ---------------------------------------------------------------------------
# Level 0: the octahedral arc complex of the book
# ---------------------------------------------------------------------------

POLE_NAMES = ('+X', '-X', '+Y', '-Y', '+Z', '-Z')
PLANES = ((0, 1), (1, 2), (0, 2))            # XY, YZ, XZ
QUADRANTS = ((1, 1), (-1, 1), (-1, -1), (1, -1))


def pole(axis, sign):
    return 2 * axis + (0 if sign > 0 else 1)


ARCS = [(pole(i, si), pole(j, sj)) for (i, j) in PLANES for (si, sj) in QUADRANTS]
OCTANTS = list(itertools.product((1, -1), repeat=3))


def octant_face(s):
    a, b, c = pole(0, s[0]), pole(1, s[1]), pole(2, s[2])
    return (a, b, c) if s[0] * s[1] * s[2] > 0 else (a, c, b)


REMOVED = ((1, 1, 1), (-1, -1, -1))
SPHERE = make_complex(6, list(ARCS), [octant_face(s) for s in OCTANTS])
WH = make_complex(6, list(ARCS), [octant_face(s) for s in OCTANTS if s not in REMOVED])

Z0 = {0: 1, 6: 1, 11: 1}                      # z = e_0 + e_6 + e_11
GAMMA0 = {0: 1, 1: -1, 2: 1, 3: -1}           # +X -> +Y -> -X -> -Y -> +X


def arc_name(k):
    t, h = ARCS[k]
    return '(%s,%s)' % (POLE_NAMES[t], POLE_NAMES[h])


def level_zero():
    print('== Level 0: the complexes O and O_wh of Section 38.59.2.2')
    names = [arc_name(k) for k in (0, 6, 11)]
    check(names == ['(+X,+Y)', '(-Y,-Z)', '(+X,-Z)'] and 2113 == 0x841 == (1 << 0) | (1 << 6) | (1 << 11),
          'arcs 0, 6, 11 are (+X,+Y), (-Y,-Z), (+X,-Z), and 2113 = 0x841 has exactly bits 0, 6, 11')
    # the XY/YZ/ZX numbering of Section 38.33: plane ZX has (first, second) = (z, x)
    alt_planes = ((0, 1), (1, 2), (2, 0))
    alt = {}
    for p, (i, j) in enumerate(alt_planes):
        for q, (si, sj) in enumerate(QUADRANTS):
            alt[frozenset((pole(i, si), pole(j, sj)))] = 4 * p + q
    code = sum(1 << alt[frozenset(ARCS[k])] for k in (0, 6, 11))
    check(code == 577 == 0x241, 'under the XY / YZ / ZX numbering the same three arcs give 577 = 0x241')
    nv, ne = 6, 12
    check((nv - ne + len(SPHERE['faces']), nv - ne + len(WH['faces'])) == (2, 0),
          'V - E + F is 6 - 12 + 8 = 2 for O and 6 - 12 + 6 = 0 for O_wh')
    check(coherent(SPHERE) and boundary_cycles(SPHERE) == [] and boundary_cycles(WH) == [3, 3]
          and connected(WH),
          'the outward orientations of the eight faces fit together; O has no boundary edge; the '
          'boundary edges of O_wh form two disjoint triangles; O_wh is connected')

    # the mod-2 counts printed in the book
    pots = range(64)
    d0m = [to_mask(apply(SPHERE['d0'], {v: 1 for v in range(6) if (x >> v) & 1})) for x in pots]
    ker0 = [x for x in pots if d0m[x] == 0]
    im0 = set(d0m)

    def curl(cx, mask):
        return to_mask(apply(cx['d1'], {k: 1 for k in range(12) if (mask >> k) & 1}))

    ker1 = [m for m in range(4096) if curl(SPHERE, m) == 0]
    ker1wh = [m for m in range(4096) if curl(WH, m) == 0]
    check(ker0 == [0, 63] and len(im0) == 32 and all(curl(SPHERE, m) == 0 for m in im0),
          'mod 2: ker d0 = {0, 63}, |im d0| = 32, and d1 d0 = 0 on all 64 potentials')
    check(len(ker1) == 32 and set(ker1) == im0,
          'mod 2 on O: |ker d1| = 32 = |im d0|, so |H^1(O; F2)| = 1')
    coset = {2113 ^ g for g in im0}
    check(len(ker1wh) == 64 and set(ker1wh) == im0 | coset and not (im0 & coset) and 2113 not in im0,
          'mod 2 on O_wh: |ker d1_wh| = 64 = im d0 disjoint union (2113 + im d0), and 2113 is not a gradient')
    circ = apply(SPHERE['d1'], {k: 1 for k in (0, 6, 11)})
    on_removed = [circ.get(OCTANTS.index(s), 0) % 2 for s in REMOVED]
    on_kept = [circ.get(OCTANTS.index(s), 0) % 2 for s in OCTANTS if s not in REMOVED]
    check(on_removed == [1, 1] and on_kept == [0] * 6,
          'mod 2: 2113 has curl 0 on the six kept faces and circulation 1 on each removed face')

    # integer cohomology
    check(all(not r for r in matmul(SPHERE['d1'], SPHERE['d0'])),
          'over Z: d1 d0 = 0 on O (hence also on O_wh)')
    hs, (r0, r1) = cohomology(SPHERE)
    check(show(hs) == '(Z, 0, Z)' and (r0, r1) == (5, 7),
          'H*(O; Z) = %s: rank d0 = 5, rank d1 = 7, every diagonal entry of both '
          'Smith forms is 1 (no torsion)' % show(hs))
    hw, (r0w, r1w) = cohomology(WH)
    check(show(hw) == '(Z, Z, 0)' and (r0w, r1w) == (5, 6),
          'H*(O_wh; Z) = %s: rank d0 = 5, rank d1_wh = 6, every diagonal entry is 1 (no torsion)'
          % show(hw))
    total = {}
    for k, row in enumerate(SPHERE['d1']):
        for c, v in row.items():
            total[c] = total.get(c, 0) + v
    check(all(v == 0 for v in total.values()),
          'the sum of the eight outward faces is a 2-cycle of O (it represents the generator '
          'dual to H^2(O; Z) = Z)')

    dz_wh = apply(WH['d1'], Z0)
    dz = apply(SPHERE['d1'], Z0)
    dz_named = {OCTANTS[k]: v for k, v in dz.items()}
    check(not dz_wh and dz_named == {(1, 1, 1): 1, (-1, -1, -1): -1},
          'z = e0 + e6 + e11 is an integer cocycle of O_wh; on O its coboundary is +1 on (+,+,+), '
          '-1 on (-,-,-) and 0 elsewhere, so z is not a cocycle of O')
    signs = [s for s in itertools.product((1, -1), repeat=3)
             if not apply(WH['d1'], {0: s[0], 6: s[1], 11: s[2]})]
    check(sorted(signs) == [(-1, -1, -1), (1, 1, 1)],
          'of the eight cochains +-e0 +-e6 +-e11 exactly z and -z are cocycles of O_wh')
    check(to_mask(Z0) == 2113, 'z reduces mod 2 to 2113')
    check(not apply(transpose(SPHERE['d0'], 6), GAMMA0) and pair(Z0, GAMMA0) == 1,
          'the XY equator +X -> +Y -> -X -> -Y -> +X is the 1-cycle e0 - e1 + e2 - e3, and <z, equator> = 1')
    north = [k for k, s in enumerate([s for s in OCTANTS if s not in REMOVED]) if s[2] > 0]
    region = {}
    for k in north:
        for c, v in WH['d1'][k].items():
            region[c] = region.get(c, 0) + v
    top = SPHERE['d1'][OCTANTS.index((1, 1, 1))]
    loop = {c: region.get(c, 0) + top.get(c, 0) for c in set(region) | set(top)}
    loop = {c: v for c, v in loop.items() if v}
    check(loop == GAMMA0 and pair(Z0, top) == 1,
          'the equator equals the boundary of (+,+,+) plus the boundary of the three other northern '
          'faces, so it is homologous in O_wh to the boundary of the removed face, where z takes 1')
    gens = [dict(r) for r in transpose(WH['d0'], 6)] + [dict(Z0)]
    rank_g, big_g = invariants(gens)
    check(rank_g == 6 == 12 - r1w and not big_g and all(not apply(WH['d1'], g) for g in gens),
          'the six gradients of the poles together with z span a saturated rank-6 lattice of '
          'cocycles, which is all of ker d1_wh: H^1(O_wh; Z) = Z [z]')
    grads2 = [to_mask(g) for g in transpose(WH['d0'], 6)]
    check(rank_mod2(grads2) == 5 and rank_mod2(grads2 + [2113]) == 6,
          'mod 2 reduction sends the generator [z] to [2113], the generator of H^1(O_wh; F2)')


# ---------------------------------------------------------------------------
# Refinement towers
# ---------------------------------------------------------------------------

def refine_arcs(cx):
    """Arc-only refinement: a new vertex on every edge, faces kept as single
    cells whose boundary now runs through the midpoints.  Returns the finer
    complex, the subdivision chain maps and the vertex map theta (midpoint ->
    tail of its edge)."""
    nv, edges = cx['nv'], cx['edges']
    mid = {k: nv + k for k in range(len(edges))}
    new_edges, sd1 = [], []
    for k, (t, h) in enumerate(edges):
        sd1.append([(len(new_edges), 1), (len(new_edges) + 1, 1)])
        new_edges += [(t, mid[k]), (mid[k], h)]
    new_faces = []
    for face in cx['faces']:
        seq = []
        for (u, w) in sides(face):
            seq += [u, mid[cx['edge_index'][frozenset((u, w))]]]
        new_faces.append(tuple(seq))
    sd0 = [[(v, 1)] for v in range(nv)]
    sd2 = [[(f, 1)] for f in range(len(cx['faces']))]
    theta = list(range(nv)) + [edges[k][0] for k in range(len(edges))]
    return make_complex(nv + len(edges), new_edges, new_faces), (sd0, sd1, sd2), theta


def theta_arc_matrices(coarse, fine, theta):
    """theta^* for the arc-only refinement: a half edge goes to its edge or to
    a point, a face to its own coarse face."""
    m0 = [{theta[v]: 1} for v in range(fine['nv'])]
    m1 = []
    for (u, w) in fine['edges']:
        tu, tw = theta[u], theta[w]
        if tu == tw:
            m1.append({})
        else:
            k = coarse['edge_index'][frozenset((tu, tw))]
            m1.append({k: 1 if coarse['edges'][k] == (tu, tw) else -1})
    m2 = [{f: 1} for f in range(len(fine['faces']))]
    return m0, m1, m2


def identity(n):
    return [{i: 1} for i in range(n)]


def cochain_map(a, b, f):
    """f (three matrices C^n(b) -> C^n(a)) commutes with the coboundaries."""
    return same(matmul(a['d0'], f[0]), matmul(f[1], b['d0'])) and \
        same(matmul(a['d1'], f[1]), matmul(f[2], b['d1']))


def local_lemma():
    print('== One triangle, every choice of theta')
    tri = make_complex(3, [(0, 1), (1, 2), (2, 0)], [(0, 1, 2)])
    fine, sd, _, _ = subdivide(tri)
    rho = rho_matrices(sd)
    ok_all = True
    for choice in itertools.product((0, 1), repeat=3):
        theta = [0, 1, 2] + [tri['edges'][k][choice[k]] for k in range(3)]
        th, simp = theta_matrices(tri, fine, theta)
        ok_all = ok_all and simp and cochain_map(fine, tri, th) and \
            all(same(matmul(rho[n], th[n]), identity(len(rho[n]))) for n in range(3))
    check(ok_all, 'for each of the 8 ways of sending the three midpoints to an endpoint of their '
                  'edge, theta is simplicial, theta^* is a cochain map and rho theta^* = identity in '
                  'degrees 0, 1, 2 (theta_# Sd = identity on chains)')
    check(cochain_map(tri, fine, rho),
          'on one triangle rho commutes with the coboundary in degrees 0 -> 1 and 1 -> 2')


def projective_plane_control():
    print('== Control: torsion is detected')
    tris = [(1, 2, 3), (1, 3, 4), (1, 4, 5), (1, 5, 6), (1, 6, 2),
            (2, 3, 5), (3, 4, 6), (4, 5, 2), (5, 6, 3), (6, 2, 4)]
    tris = [tuple(v - 1 for v in t) for t in tris]
    edges = sorted({tuple(sorted(e)) for t in tris for e in sides(t)})
    rp2 = make_complex(6, edges, tris)
    h, _ = cohomology(rp2)
    check(len(edges) == 15 and show(h) == '(Z, 0, Z/2)',
          'the same routine gives H* = %s for the six-vertex projective plane' % show(h))


def mod2_h1(cx):
    r0 = rank_mod2([to_mask(c) for c in transpose(cx['d0'], cx['nv'])])
    r1 = rank_mod2([to_mask(r) for r in cx['d1']])
    return len(cx['edges']) - r1 - r0


def tower(name, base, levels, punctured, arcs_only=False):
    kind = 'arc-only refinement' if arcs_only else 'midpoint subdivision'
    print('== %s tower of %s, levels 1..%d' % (kind, name, levels))
    cx = base
    z, gamma = dict(Z0), dict(GAMMA0)
    expected_h = '(Z, Z, 0)' if punctured else '(Z, 0, Z)'
    for k in range(1, levels + 1):
        nv, ne, nf = cx['nv'], len(cx['edges']), len(cx['faces'])
        if arcs_only:
            fine, sd, theta = refine_arcs(cx)
            th = theta_arc_matrices(cx, fine, theta)
            expected = (nv + ne, 2 * ne, nf)
            ok_theta = True
        else:
            fine, sd, theta, (car1, car2) = subdivide(cx)
            th, ok_theta = theta_matrices(cx, fine, theta)
            for (u, w), car in zip(fine['edges'], car1):
                ok_theta = ok_theta and theta[u] in car and theta[w] in car
            for face, car in zip(fine['faces'], car2):
                ok_theta = ok_theta and all(theta[x] in car for x in face)
            expected = (nv + ne, 2 * ne + 3 * nf, 4 * nf)
        tag = '%s %s X_%d' % (name, 'arcs' if arcs_only else 'mid', k)
        counts = (fine['nv'], len(fine['edges']), len(fine['faces']))
        chi = counts[0] - counts[1] + counts[2]
        bc = boundary_cycles(fine)
        side = 3 * 2 ** k
        bc_ok = (bc == [side, side]) if punctured else (bc == [])
        check(counts == expected and chi == (0 if punctured else 2) and coherent(fine)
              and connected(fine) and bc_ok and all(not r for r in matmul(fine['d1'], fine['d0'])),
              '%s: (V, E, F) = %s, V - E + F = %d, connected, coherently oriented, boundary %s, '
              'd1 d0 = 0' % (tag, counts, chi,
                             'two disjoint cycles of %d edges' % side if punctured else 'empty'))
        rho = rho_matrices(sd)
        check(cochain_map(cx, fine, rho),
              '%s: rho_%d (value at an old vertex, sum over the two halves of an edge, %s) '
              'commutes with the coboundary' % (tag, k, 'identity on faces' if arcs_only
                                                 else 'sum over the four sub-faces'))
        ok = ok_theta and cochain_map(fine, cx, th) and \
            all(same(matmul(rho[n], th[n]), identity(len(rho[n]))) for n in range(3))
        check(ok, '%s: theta_%d (midpoint to the tail of its edge) %s, theta^* is a cochain map '
                  'and rho_%d theta^* = identity, so rho_%d is onto in every degree'
                  % (tag, k, 'sends a half edge to its edge or to a point and a face to its face'
                     if arcs_only else 'is a simplicial approximation of the identity', k, k))
        h, (r0, r1) = cohomology(fine)
        check(show(h) == expected_h and mod2_h1(fine) == (1 if punctured else 0),
              '%s: H* = %s with no torsion (all diagonal entries 1), dim H^1(F2) = %d'
              % (tag, show(h), mod2_h1(fine)))
        if punctured:
            z_new = apply(th[1], z)
            gamma_new = {}
            for e, val in gamma.items():
                for c, sgn in sd[1][e]:
                    gamma_new[c] = gamma_new.get(c, 0) + sgn * val
            gamma_new = {c: v for c, v in gamma_new.items() if v}
            ok = not apply(fine['d1'], z_new) and apply(rho[1], z_new) == z and \
                not apply(transpose(fine['d0'], fine['nv']), gamma_new) and \
                pair(z_new, gamma_new) == 1
            check(ok, '%s: z_%d = theta^* z_%d is a cocycle, rho_%d z_%d = z_%d exactly, and '
                      '<z_%d, subdivided equator> = 1' % (tag, k, k - 1, k, k, k - 1, k))
            gens = [dict(r) for r in transpose(fine['d0'], fine['nv'])] + [z_new]
            rank_g, big_g = invariants(gens)
            grads2 = [to_mask(g) for g in gens[:-1]]
            ok = rank_g == fine['nv'] == len(fine['edges']) - r1 and not big_g and \
                rank_mod2(grads2 + [to_mask(z_new)]) == rank_mod2(grads2) + 1
            check(ok, '%s: the gradients and z_%d span all of ker d1 (saturated, rank %d), so [z_%d] '
                      'generates H^1(X_%d; Z) = Z and z_%d mod 2 generates H^1(X_%d; F2)'
                      % (tag, k, fine['nv'], k, k, k, k))
            z, gamma = z_new, gamma_new
        cx = fine


def main():
    levels = 5
    args = sys.argv[1:]
    if args:
        if len(args) != 2 or args[0] != '--levels' or not args[1].isdigit():
            print('usage: %s [--levels N]' % sys.argv[0])
            sys.exit(2)
        levels = int(args[1])
    level_zero()
    projective_plane_control()
    local_lemma()
    tower('O_wh', WH, levels, True)
    tower('O', SPHERE, levels, False)
    tower('O_wh', WH, levels, True, arcs_only=True)
    print('%d checks in %.1f s' % (COUNT[0], time.time() - T0))
    if FAILED:
        print('RESULT: FAILED')
        sys.exit(1)
    print('RESULT: as stated')


if __name__ == '__main__':
    main()
