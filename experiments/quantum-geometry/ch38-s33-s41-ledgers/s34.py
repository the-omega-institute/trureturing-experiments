#!/usr/bin/env python3
"""Replay of the finite exact computations in section 38.34 of
"Geometric Intuition for Quantum Computing" (hexadecimal Klein bottle,
vierbein counts and the 8 + 8 = 16 splittings).

Checked here: the cell counts, Euler characteristics, integer orientation
counts and integer / mod-2 second homology (own Smith normal form) of the
binary open cross, the octahedral sphere, the 4 x 4 torus and the 4 x 4 Klein
bottle; the throat monodromy split 8 + 8 on the 16 vertices and 512 + 3584 on
the 4096-vertex triple product; the vierbein rank-nullity 10 + 6 = 16, the
Dirac basis count 1 + 4 + 6 + 4 + 1 = 16 and the Pati-Salam / so(10) charge
multisets with exact fractions. The two Lean-anchored theorem boxes are not
replayed.

Run:
    python3 experiments/quantum-geometry/ch38-s33-s41-ledgers/s34.py
"""

import sys
from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations, product
from math import comb

SEC = "\u00a738.34"
N_CHECKS = 0
N_FAIL = 0


def check(label, got, expected):
    global N_CHECKS, N_FAIL
    N_CHECKS += 1
    if got == expected:
        print(f"ok   {SEC} {label}")
    else:
        N_FAIL += 1
        print(f"FAIL {SEC} {label}: got {got!r}, expected {expected!r}")


# ---------------------------------------------------------------------------
# Integer linear algebra: rank over Q, rank over GF(2), Smith normal form.
# ---------------------------------------------------------------------------

def rank_q(rows):
    """Rank over Q of a list of rows (ints or Fractions)."""
    m = [[Fr(x) for x in r] for r in rows]
    if not m:
        return 0
    rank = 0
    ncols = len(m[0])
    for c in range(ncols):
        piv = next((i for i in range(rank, len(m)) if m[i][c] != 0), None)
        if piv is None:
            continue
        m[rank], m[piv] = m[piv], m[rank]
        for i in range(len(m)):
            if i != rank and m[i][c] != 0:
                f = m[i][c] / m[rank][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[rank])]
        rank += 1
    return rank


def nullspace_q(rows, ncols):
    """Basis of {x : rows . x = 0} over Q."""
    m = [[Fr(x) for x in r] for r in rows]
    pivots = []
    rank = 0
    for c in range(ncols):
        piv = next((i for i in range(rank, len(m)) if m[i][c] != 0), None)
        if piv is None:
            continue
        m[rank], m[piv] = m[piv], m[rank]
        p = m[rank][c]
        m[rank] = [a / p for a in m[rank]]
        for i in range(len(m)):
            if i != rank and m[i][c] != 0:
                f = m[i][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[rank])]
        pivots.append(c)
        rank += 1
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for fc in free:
        x = [Fr(0)] * ncols
        x[fc] = Fr(1)
        for r, pc in enumerate(pivots):
            x[pc] = -m[r][fc]
        basis.append(x)
    return basis


def rank_gf2(rows):
    m = [[x % 2 for x in r] for r in rows]
    if not m:
        return 0
    rank = 0
    for c in range(len(m[0])):
        piv = next((i for i in range(rank, len(m)) if m[i][c]), None)
        if piv is None:
            continue
        m[rank], m[piv] = m[piv], m[rank]
        for i in range(len(m)):
            if i != rank and m[i][c]:
                m[i] = [a ^ b for a, b in zip(m[i], m[rank])]
        rank += 1
    return rank


def smith_diagonal(mat):
    """Nonzero invariant factors (positive, each dividing the next) of an
    integer matrix, computed by row and column operations over Z."""
    a = [list(r) for r in mat]
    nr = len(a)
    nc = len(a[0]) if nr else 0
    diag = []
    t = 0
    while t < min(nr, nc):
        entries = [(abs(a[i][j]), i, j) for i in range(t, nr)
                   for j in range(t, nc) if a[i][j] != 0]
        if not entries:
            break
        _, pi, pj = min(entries)
        a[t], a[pi] = a[pi], a[t]
        for r in a:
            r[t], r[pj] = r[pj], r[t]
        while True:
            changed = False
            for i in range(t + 1, nr):
                if a[i][t] != 0:
                    q = a[i][t] // a[t][t]
                    a[i] = [x - q * y for x, y in zip(a[i], a[t])]
                    if a[i][t] != 0:
                        a[t], a[i] = a[i], a[t]
                        changed = True
            for j in range(t + 1, nc):
                if a[t][j] != 0:
                    q = a[t][j] // a[t][t]
                    for r in a:
                        r[j] -= q * r[t]
                    if a[t][j] != 0:
                        for r in a:
                            r[t], r[j] = r[j], r[t]
                        changed = True
            if changed:
                continue
            # pivot must divide every remaining entry
            bad = None
            for i in range(t + 1, nr):
                for j in range(t + 1, nc):
                    if a[i][j] % a[t][t] != 0:
                        bad = i
                        break
                if bad is not None:
                    break
            if bad is None:
                break
            a[t] = [x + y for x, y in zip(a[t], a[bad])]
        diag.append(abs(a[t][t]))
        t += 1
    return diag


# ---------------------------------------------------------------------------
# A small cell complex: vertices, unoriented edges with a reference
# orientation, and 2-cells given as closed vertex loops.
# ---------------------------------------------------------------------------

class Complex2:
    def __init__(self, vertices, edges, faces):
        # edges: list of oriented pairs (a, b) = reference orientation
        # faces: list of vertex loops (v0, v1, ..., vk-1)
        self.vertices = list(vertices)
        self.edges = list(edges)
        self.faces = list(faces)
        self.vindex = {v: i for i, v in enumerate(self.vertices)}
        self.signed = {}
        for k, (a, b) in enumerate(self.edges):
            self.signed[(a, b)] = (k, 1)
            self.signed[(b, a)] = (k, -1)

    def face_boundary(self, loop):
        """Integer boundary of one face as a list of (edge index, sign)."""
        out = []
        for i in range(len(loop)):
            a, b = loop[i], loop[(i + 1) % len(loop)]
            out.append(self.signed[(a, b)])
        return out

    def d1(self):
        m = [[0] * len(self.edges) for _ in self.vertices]
        for k, (a, b) in enumerate(self.edges):
            m[self.vindex[b]][k] += 1
            m[self.vindex[a]][k] -= 1
        return m

    def d2(self):
        m = [[0] * len(self.faces) for _ in self.edges]
        for j, loop in enumerate(self.faces):
            for k, s in self.face_boundary(loop):
                m[k][j] += s
        return m

    def chain_boundary(self, eps):
        bd = [0] * len(self.edges)
        for s, loop in zip(eps, self.faces):
            for k, sg in self.face_boundary(loop):
                bd[k] += s * sg
        return bd


def matmul_int(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b)))
             for j in range(len(b[0]))] for i in range(len(a))]


def h2_rank_z(cx):
    """rank of H_2(X; Z) = number of faces minus rank of d2 (no 3-cells)."""
    return len(cx.faces) - len(smith_diagonal(cx.d2()))


def h2_dim_gf2(cx):
    return len(cx.faces) - rank_gf2(cx.d2())


def zero_boundary_sign_count(cx):
    """Number of eps in {+1,-1}^F with integer boundary of sum eps_f f = 0."""
    count = 0
    for eps in product((1, -1), repeat=len(cx.faces)):
        if all(c == 0 for c in cx.chain_boundary(eps)):
            count += 1
    return count


# ---------------------------------------------------------------------------
# Level 1: binary open cross X_2 (three orthogonal segments through 0).
# ---------------------------------------------------------------------------

def unit(i, s):
    return tuple(s if k == i else 0 for k in range(3))


ORIGIN = (0, 0, 0)
X2_ENDS = [unit(i, s) for i in range(3) for s in (1, -1)]
X2_VERTS = [ORIGIN] + X2_ENDS
X2_EDGES = [(ORIGIN, p) for p in X2_ENDS]  # c_i^pm = [0, pm e_i]

check("open cross X2 vertex count V = 1 + 6 = 7", len(X2_VERTS), 7)
check("open cross X2 half-axis edge count E = 6", len(X2_EDGES), 6)
check("open cross X2 Euler characteristic chi = V - E = 1",
      len(X2_VERTS) - len(X2_EDGES), 1)

x2 = Complex2(X2_VERTS, X2_EDGES, [])
d1_x2 = x2.d1()
nonzero_bd = all(any(row[k] != 0 for row in d1_x2) for k in range(6))
check("open cross X2 every half-axis has d1 c_i^pm != 0", nonzero_bd, True)
endpoint_coeff = [d1_x2[x2.vindex[p]][k] for k, (_, p) in enumerate(X2_EDGES)]
check("open cross X2 d1 c_i^pm = [pm e_i] - [0] (coefficient +1 at tip)",
      endpoint_coeff, [1] * 6)
deg = Counter()
for a, b in X2_EDGES:
    deg[a] += 1
    deg[b] += 1
check("open cross X2 has 6 bare endpoints of degree 1",
      sum(1 for p in X2_ENDS if deg[p] == 1), 6)
closed = sum(1 for eps in product((1, -1), repeat=6)
             if all(sum(e * d1_x2[r][k] for k, e in enumerate(eps)) == 0
                    for r in range(7)))
check("open cross X2 no signed sum of half-axes is a cycle", closed, 0)


def projection_along(axis):
    """Project the cross along coordinate axis `axis`: the segment on that
    axis collapses to one point, each other segment stays a line."""
    points = 0
    lines = 0
    for i in range(3):
        if i == axis:
            points += 1
        else:
            lines += 1
    # verify geometrically: both endpoints of axis i drop to the origin
    for i in range(3):
        img = [tuple(0 if k == axis else c for k, c in enumerate(unit(i, s)))
               for s in (1, -1)]
        if (i == axis) != (img[0] == img[1] == ORIGIN):
            return None
    return points, lines


for ax in range(3):
    pl = projection_along(ax)
    check(f"open cross X2 view along e_{ax + 1}: 1 point + 2 lines", pl, (1, 2))
    check(f"open cross X2 view along e_{ax + 1}: 2 + 1 = 3", sum(pl), 3)

# ---------------------------------------------------------------------------
# Level 2: octahedral sphere S_oct (three orthogonal great circles).
# Orientation convention: each octant triangle (sx e1, sy e2, sz e3) is
# ordered so that det of its corners is positive (outward normal).
# ---------------------------------------------------------------------------

OCT_V = [unit(i, s) for i in range(3) for s in (1, -1)]
OCT_E = sorted((a, b) for a, b in combinations(OCT_V, 2)
               if sum(x * y for x, y in zip(a, b)) == 0
               and a != tuple(-c for c in b))
OCT_F = []
for sx, sy, sz in product((1, -1), repeat=3):
    a, b, c = unit(0, sx), unit(1, sy), unit(2, sz)
    OCT_F.append((a, b, c) if sx * sy * sz > 0 else (a, c, b))
soct = Complex2(OCT_V, OCT_E, OCT_F)

check("sphere S_oct vertex count V = 6", len(OCT_V), 6)
check("sphere S_oct arc count E = 12", len(OCT_E), 12)
arcs_per_circle = Counter(
    next(k for k in range(3) if a[k] == 0 and b[k] == 0) for a, b in OCT_E)
check("sphere S_oct each of 3 great circles cut into 4 arcs (E = 4 x 3)",
      sorted(arcs_per_circle.values()), [4, 4, 4])
check("sphere S_oct octant face count F = 2^3 = 8", len(OCT_F), 8)
check("sphere S_oct Euler characteristic 6 - 12 + 8 = 2",
      len(OCT_V) - len(OCT_E) + len(OCT_F), 2)
use = {k: [] for k in range(len(OCT_E))}
for loop in OCT_F:
    for k, s in soct.face_boundary(loop):
        use[k].append(s)
check("sphere S_oct every arc shared by exactly 2 octants with opposite "
      "induced directions", all(sorted(v) == [-1, 1] for v in use.values()),
      True)
check("sphere S_oct boundary of C_S = sum of 8 outward faces is 0",
      soct.chain_boundary([1] * 8), [0] * 12)
check("sphere S_oct integer orientations (zero-boundary signs) = 2",
      zero_boundary_sign_count(soct), 2)
check("sphere S_oct d1 d2 = 0", matmul_int(soct.d1(), soct.d2()),
      [[0] * 8 for _ in range(6)])
check("sphere S_oct H_2(Z) has rank 1 (= Z)", h2_rank_z(soct), 1)

# ---------------------------------------------------------------------------
# Level 3: the 4 x 4 square torus T16 and Klein bottle K16.
# Squares f_{u,v} = [u,u+1] x [v,v+1], u, v in Z/4, (u+4, v) ~ (u, v).
# Torus seam:  (u, 4) ~ (u, 0).
# Klein seam:  (u, 4) ~ ((4 - u) mod 4, 0).
# Face orientation convention (from the book): corner loop
# (u,v) -> (u,v+1) -> (u+1,v+1) -> (u+1,v) -> (u,v).
# Edge generators: eH_{u,v} = (u,v) -> (u+1,v), eV_{u,v} = (u,v) -> (u,v+1),
# for u, v in 0..3, vertices taken after gluing.
# ---------------------------------------------------------------------------

N = 4


def glue_point(u, v, twist):
    u %= N
    if v == N:
        return (((N - u) % N, 0) if twist else (u, 0))
    return (u, v)


def square_complex(twist):
    verts = [(u, v) for u in range(N) for v in range(N)]
    eh = {(u, v): (glue_point(u, v, twist), glue_point(u + 1, v, twist))
          for u in range(N) for v in range(N)}
    ev = {(u, v): (glue_point(u, v, twist), glue_point(u, v + 1, twist))
          for u in range(N) for v in range(N)}
    names = [("H", u, v) for u in range(N) for v in range(N)] + \
            [("V", u, v) for u in range(N) for v in range(N)]
    edges = [eh[(u, v)] if t == "H" else ev[(u, v)] for t, u, v in names]
    faces = []
    for u in range(N):
        for v in range(N):
            faces.append((glue_point(u, v, twist), glue_point(u, v + 1, twist),
                          glue_point(u + 1, v + 1, twist),
                          glue_point(u + 1, v, twist)))
    return Complex2(verts, edges, faces), names


def edge_vector(cx, names, terms):
    """Integer vector on edge generators from {name: coefficient}."""
    vec = [0] * len(cx.edges)
    for name, c in terms.items():
        vec[names.index(name)] += c
    return vec


def analyse_square(twist, tag):
    cx, names = square_complex(twist)
    V, E, F = len(cx.vertices), len(cx.edges), len(cx.faces)
    check(f"{tag} (V, E, F) = (16, 32, 16)", (V, E, F), (16, 32, 16))
    check(f"{tag} Euler characteristic 16 - 32 + 16 = 0", V - E + F, 0)
    unoriented = [frozenset(e) for e in cx.edges]
    check(f"{tag} no self-loops", all(len(e) == 2 for e in unoriented), True)
    check(f"{tag} no multiple edges (32 distinct)", len(set(unoriented)), 32)
    check(f"{tag} 16 horizontal + 16 vertical edges",
          Counter(n[0] for n in names), Counter({"H": 16, "V": 16}))
    degree = Counter()
    for e in unoriented:
        for p in e:
            degree[p] += 1
    check(f"{tag} 1-skeleton is 4-regular", set(degree.values()), {4})
    check(f"{tag} every square has 4 distinct corners",
          all(len(set(f)) == 4 for f in cx.faces), True)
    inc = Counter()
    for loop in cx.faces:
        for k, _ in cx.face_boundary(loop):
            inc[k] += 1
    check(f"{tag} every edge lies on exactly 2 squares",
          [inc[k] for k in range(E)], [2] * E)
    check(f"{tag} d1 d2 = 0", matmul_int(cx.d1(), cx.d2()),
          [[0] * F for _ in range(V)])
    return cx, names


T16, T_NAMES = analyse_square(False, "torus T16")
K16, K_NAMES = analyse_square(True, "Klein K16")


# Book's face boundary formula
#   d f_{u,v} = eV_{u,v} + eH_{u,v+1} - eV_{u+1,v} - eH_{u,v},
# where for v = 3 the top edge eH_{u,4} is read as stated in the book:
#   torus:  eH_{u,4} = + eH_{u,0}
#   Klein:  eH_{u,4} = - eH_{(3-u) mod 4, 0}

def book_face_terms(u, v, twist):
    t = Counter()
    t[("V", u, v)] += 1
    t[("V", (u + 1) % N, v)] -= 1
    t[("H", u, v)] -= 1
    if v + 1 < N:
        t[("H", u, v + 1)] += 1
    elif twist:
        t[("H", (3 - u) % N, 0)] -= 1
    else:
        t[("H", u, 0)] += 1
    return t


for twist, cx, names, tag in ((False, T16, T_NAMES, "torus T16"),
                              (True, K16, K_NAMES, "Klein K16")):
    ok_all = True
    for idx, (u, v) in enumerate((u, v) for u in range(N) for v in range(N)):
        got = [0] * len(cx.edges)
        for k, s in cx.face_boundary(cx.faces[idx]):
            got[k] += s
        if got != edge_vector(cx, names, book_face_terms(u, v, twist)):
            ok_all = False
    check(f"{tag} face boundary = eV_uv + eH_u,v+1 - eV_u+1,v - eH_uv "
          "(with stated seam rule)", ok_all, True)

# Seam identification of the top edge (u,4) -> (u+1,4) in K16.
for u in range(N):
    top = (glue_point(u, N, True), glue_point(u + 1, N, True))
    k, s = K16.signed[top]
    check(f"Klein K16 top edge (u,4)->(u+1,4) at u={u} is -eH_(3-u)mod4,0",
          (K_NAMES[k], s), (("H", (3 - u) % N, 0), -1))
    check(f"Klein K16 top edge at u={u} maps to ((4-u)%4,0)->((3-u)%4,0)",
          top, (((4 - u) % 4, 0), ((3 - u) % 4, 0)))

# Seam row corners stated in the book.
for u in range(N):
    stated = ((u, 3), ((4 - u) % 4, 0), ((3 - u) % 4, 0), ((u + 1) % 4, 3))
    check(f"Klein K16 seam square u={u} corners match the stated quadruple",
          K16.faces[u * N + 3], stated)

# Fundamental chains.
check("torus T16 boundary of uniform chain sum f_uv is 0",
      T16.chain_boundary([1] * 16), [0] * 32)
for eps00 in (1, -1):
    seam_terms = {("H", u, 0): -2 * eps00 for u in range(N)}
    check(f"Klein K16 boundary of eps00 * sum f_uv = -2 eps00 sum eH_u,0 "
          f"(eps00={eps00:+d}) [eq. 38.34.1]",
          K16.chain_boundary([eps00] * 16),
          edge_vector(K16, K_NAMES, seam_terms))
    check(f"Klein K16 that boundary is 0 mod 2 (eps00={eps00:+d})",
          [c % 2 for c in K16.chain_boundary([eps00] * 16)], [0] * 32)


def enumerate_signs(cx, names):
    """One pass over all 2^16 sign assignments; returns
    (#zero integer boundary, #zero mod 2 boundary,
     list of assignments cancelling all vertical and inner horizontal edges)."""
    nonseam = [k for k, n in enumerate(names)
               if n[0] == "V" or (n[0] == "H" and n[2] in (1, 2, 3))]
    fb = [cx.face_boundary(loop) for loop in cx.faces]
    zero_z = 0
    zero_2 = 0
    inner_ok = []
    for eps in product((1, -1), repeat=len(cx.faces)):
        bd = [0] * len(cx.edges)
        for s, terms in zip(eps, fb):
            for k, sg in terms:
                bd[k] += s * sg
        if all(c == 0 for c in bd):
            zero_z += 1
        if all(c % 2 == 0 for c in bd):
            zero_2 += 1
        if all(bd[k] == 0 for k in nonseam):
            inner_ok.append(eps)
    return zero_z, zero_2, inner_ok, len(nonseam)


tz, t2, _, _ = enumerate_signs(T16, T_NAMES)
check("torus T16 integer orientations among 2^16 = 65536 assignments = 2",
      tz, 2)
kz, k2, k_inner, n_nonseam = enumerate_signs(K16, K_NAMES)
check("Klein K16 2^16 = 65536 sign assignments", 2 ** 16, 65536)
check("Klein K16 non-seam edges: 12 inner horizontal + 16 vertical = 28",
      n_nonseam, 28)
check("Klein K16 assignments cancelling the 28 non-seam edges = 2",
      len(k_inner), 2)
check("Klein K16 those 2 assignments are the constants +1 and -1",
      sorted(tuple(e) for e in k_inner),
      [tuple([-1] * 16), tuple([1] * 16)])
seam_vals = sorted({K16.chain_boundary(e)[K_NAMES.index(("H", u, 0))]
                    for e in k_inner for u in range(N)})
check("Klein K16 seam flux of those assignments is -2 eps00 in {-2, +2}",
      seam_vals, [-2, 2])
check("Klein K16 integer orientations among 65536 assignments = 0", kz, 0)
check("Klein K16 every assignment is closed mod 2 (incidence 2 per edge)",
      k2, 65536)

# Homology via Smith normal form.
check("torus T16 H_2(Z) has rank 1 (= Z)", h2_rank_z(T16), 1)
check("Klein K16 H_2(Z) = 0", h2_rank_z(K16), 0)
check("Klein K16 H_2(Z/2) has dimension 1 (= Z/2)", h2_dim_gf2(K16), 1)

# Open faces under the reflection: face index u -> (3 - u) mod 4.
check("Klein K16 reflection u -> (3-u) mod 4 fixes no open square column",
      [u for u in range(N) if (3 - u) % N == u], [])

# ---------------------------------------------------------------------------
# Throat monodromy on V(K16) = (Z/4)^2: M(u, v) = ((4 - u) mod 4, v).
# ---------------------------------------------------------------------------

V16 = [(u, v) for u in range(N) for v in range(N)]


def monodromy(p):
    return ((4 - p[0]) % 4, p[1])


def min_period(p, f):
    q = f(p)
    n = 1
    while q != p:
        q = f(q)
        n += 1
    return n


periods = Counter(min_period(p, monodromy) for p in V16)
bos = [p for p in V16 if min_period(p, monodromy) == 1]
fer = [p for p in V16 if min_period(p, monodromy) == 2]
check("monodromy fixed vertices (360 deg spine) count = 8", len(bos), 8)
check("monodromy fixed vertices are {0,2} x Z4",
      sorted(bos), sorted(product((0, 2), range(4))))
check("monodromy period-2 vertices (720 deg wall) count = 8", len(fer), 8)
check("monodromy period-2 vertices are {1,3} x Z4",
      sorted(fer), sorted(product((1, 3), range(4))))
check("monodromy minimal periods are only 1 and 2", set(periods), {1, 2})
check("monodromy M^2 = id on all 16 vertices",
      all(monodromy(monodromy(p)) == p for p in V16), True)
pairs = {frozenset((p, monodromy(p))) for p in fer}
check("monodromy wall forms 4 swap pairs (1,v) <-> (3,v)",
      sorted(tuple(sorted(s)) for s in pairs),
      sorted(((1, v), (3, v)) for v in range(4)))
check("2u = 0 mod 4 exactly for u in {0, 2}",
      [u for u in range(4) if (2 * u) % 4 == 0], [0, 2])
check("torus T16 untwisted monodromy u -> u fixes all 16 vertices",
      sum(1 for p in V16 if (p[0] % 4, p[1]) == p), 16)

# ---------------------------------------------------------------------------
# Triple product K16^3: vertices, cells, Euler characteristic, monodromy.
# ---------------------------------------------------------------------------

cells = [len(K16.vertices), len(K16.edges), len(K16.faces)]
dims = Counter()
for a, b, c in product(range(3), repeat=3):
    dims[a + b + c] += cells[a] * cells[b] * cells[c]
check("triple K^3 vertex lattice 16^3 = 4096", dims[0], 4096)
check("triple K^3 top (6-dim) cells 16^3 = 4096", dims[6], 4096)
check("triple K^3 total cells (16+32+16)^3 = 64^3 = 262144",
      sum(dims.values()), 262144)
check("triple K^3 64^3 = 262144", 64 ** 3, 262144)
check("triple K^3 Euler characteristic = 0",
      sum((-1) ** k * n for k, n in dims.items()), 0)
check("triple K^3 chi(K16)^3 = 0^3 = 0",
      (cells[0] - cells[1] + cells[2]) ** 3, 0)

fix3 = 0
for t in product(V16, repeat=3):
    if all(monodromy(p) == p for p in t):
        fix3 += 1
check("triple monodromy fixed core 8^3 = 512", fix3, 512)
check("triple monodromy states with a flipping axis = 4096 - 512 = 3584",
      16 ** 3 - fix3, 3584)
check("512 = 64 + 448", 64 + 448, 512)
check("3584 = 448 + 3136", 448 + 3136, 3584)
sq = [8 * 8, 8 * 56, 56 * 8, 56 * 56]
check("(8 + 56)^2 blocks = (64, 448, 448, 3136)", sq, [64, 448, 448, 3136])
check("(8 + 56)^2 = 4096", (8 + 56) ** 2, 4096)
check("64 + 448 + 448 + 3136 = 4096", sum(sq), 4096)
check("(8 + 8)^3 = 4096", (8 + 8) ** 3, 4096)
check("hex AAA parses to 2730", int("AAA", 16), 2730)
check("42 x 65 = 2730", 42 * 65, 2730)
check("1/8 + 7/8 = 1", Fr(1, 8) + Fr(7, 8), 1)

# ---------------------------------------------------------------------------
# Vierbein: pi(e) = e eta e^T, D pi_e(H) = H eta e^T + e eta H^T.
# Rank and nullity are computed at fixed sample frames e (a sample, not a
# proof for all e), for both signatures diag(1,-1,-1,-1) and diag(-1,1,1,1).
# ---------------------------------------------------------------------------

def mat_mul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b)))
             for j in range(len(b[0]))] for i in range(len(a))]


def transpose(a):
    return [list(r) for r in zip(*a)]


def mat_add(a, b):
    return [[x + y for x, y in zip(r, s)] for r, s in zip(a, b)]


def mat_scale(c, a):
    return [[c * x for x in r] for r in a]


def mat_inv(a):
    n = len(a)
    m = [[Fr(x) for x in r] + [Fr(int(i == j)) for j in range(n)]
         for i, r in enumerate(a)]
    for c in range(n):
        piv = next(i for i in range(c, n) if m[i][c] != 0)
        m[c], m[piv] = m[piv], m[c]
        p = m[c][c]
        m[c] = [x / p for x in m[c]]
        for i in range(n):
            if i != c and m[i][c] != 0:
                f = m[i][c]
                m[i] = [x - f * y for x, y in zip(m[i], m[c])]
    return [r[n:] for r in m]


def unit_matrix(i, j):
    return [[Fr(int((r, c) == (i, j))) for c in range(4)] for r in range(4)]


def dpi(e, eta, h):
    return mat_add(mat_mul(mat_mul(h, eta), transpose(e)),
                   mat_mul(mat_mul(e, eta), transpose(h)))


def flatten(a):
    return [x for r in a for x in r]


def linear_map_matrix(f):
    """16 x 16 matrix (rows = outputs) of a linear map on 4 x 4 matrices."""
    cols = [flatten(f(unit_matrix(i, j))) for i in range(4) for j in range(4)]
    return transpose(cols)


def diag(*xs):
    return [[Fr(xs[i]) if i == j else Fr(0) for j in range(4)] for i in range(4)]


ETAS = {"(+,-,-,-)": diag(1, -1, -1, -1), "(-,+,+,+)": diag(-1, 1, 1, 1)}
FRAMES = {
    "e=I": diag(1, 1, 1, 1),
    "e=sample A": [[Fr(x) for x in r] for r in
                   [[2, 1, 0, 3], [1, -1, 2, 0], [0, 4, 1, 1], [5, 0, -2, 1]]],
    "e=sample B": [[Fr(x) for x in r] for r in
                   [[1, 2, 0, 0], [0, 1, 3, 0], [0, 0, 1, 4], [5, 0, 0, 1]]],
}
SYM_BASIS = [mat_add(unit_matrix(i, j), unit_matrix(j, i)) if i != j
             else unit_matrix(i, i) for i in range(4) for j in range(i, 4)]

check("dim Sym_4 = 4 x 5 / 2 = 10 (count of i <= j)", len(SYM_BASIS), 10)
check("4 x 5 / 2 = 10 = C(5,2)", (4 * 5 // 2, comb(5, 2)), (10, 10))
check("4 x 3 / 2 = 6 = C(4,2)", (4 * 3 // 2, comb(4, 2)), (6, 6))
check("vierbein 4 x 4 = 16 = 10 + 6", 4 * 4, comb(5, 2) + comb(4, 2))
check("ADM 1 lapse + 3 shift + 6 spatial = 10",
      1 + 3 + sum(1 for i in range(3) for j in range(i, 3)), 10)

for ename, eta in ETAS.items():
    eta_inv = mat_inv(eta)
    so = nullspace_q(linear_map_matrix(
        lambda a, eta=eta: mat_add(mat_mul(a, eta),
                                   mat_mul(eta, transpose(a)))), 16)
    check(f"so(1,3) {ename}: dim {{A : A eta + eta A^T = 0}} = 6", len(so), 6)
    for fname, e in FRAMES.items():
        assert rank_q(e) == 4, "sample frame must be invertible"
        jac = linear_map_matrix(lambda h, e=e, eta=eta: dpi(e, eta, h))
        r = rank_q(jac)
        check(f"vierbein {ename} {fname}: rank D pi_e = 10", r, 10)
        check(f"vierbein {ename} {fname}: nullity D pi_e = 6", 16 - r, 6)
        einvt = mat_inv(transpose(e))
        right_inv_ok = True
        for s in SYM_BASIS:
            h = mat_scale(Fr(1, 2), mat_mul(mat_mul(s, einvt), eta_inv))
            if dpi(e, eta, h) != s:
                right_inv_ok = False
        check(f"vierbein {ename} {fname}: H = S (e^T)^-1 eta^-1 / 2 gives "
              "D pi_e(H) = S on a basis of Sym_4", right_inv_ok, True)
        kernel_ok = True
        for vec in so:
            a = [vec[4 * i:4 * i + 4] for i in range(4)]
            if any(x != 0 for x in flatten(dpi(e, eta, mat_mul(e, a)))):
                kernel_ok = False
        ea_rank = rank_q([flatten(mat_mul(e, [v[4 * i:4 * i + 4]
                                              for i in range(4)])) for v in so])
        check(f"vierbein {ename} {fname}: e A lies in ker D pi_e for A in "
              "so(1,3)", kernel_ok, True)
        check(f"vierbein {ename} {fname}: e . so(1,3) has dim 6 = nullity",
              ea_rank, 16 - r)

check("first-order spin connection components 4 x dim so(1,3) = 24",
      4 * sum(1 for a, b in combinations(range(4), 2)), 24)

# ---------------------------------------------------------------------------
# Dirac algebra Cl(1,3) in the Weyl basis, exact Gaussian rationals.
# Convention: gamma^0 = [[0, I], [I, 0]], gamma^k = [[0, s_k], [-s_k, 0]],
# eta = diag(1,-1,-1,-1), gamma5 = i g0 g1 g2 g3, sigma^{mn} = (i/2)[g_m, g_n].
# Complex numbers are pairs (re, im) of Fractions.
# ---------------------------------------------------------------------------

def c(re, im=0):
    return (Fr(re), Fr(im))


def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cm_mul(a, b):
    n = len(a)
    out = []
    for i in range(n):
        row = []
        for j in range(n):
            s = c(0)
            for k in range(n):
                s = cadd(s, cmul(a[i][k], b[k][j]))
            row.append(s)
        out.append(row)
    return out


def cm_add(a, b):
    return [[cadd(x, y) for x, y in zip(r, s)] for r, s in zip(a, b)]


def cm_scale(z, a):
    return [[cmul(z, x) for x in r] for r in a]


def block(a, b, cc, d):
    return [ra + rb for ra, rb in zip(a, b)] + [rc + rd for rc, rd in zip(cc, d)]


I2 = [[c(1), c(0)], [c(0), c(1)]]
Z2 = [[c(0), c(0)], [c(0), c(0)]]
PAULI = [[[c(0), c(1)], [c(1), c(0)]],
         [[c(0), c(0, -1)], [c(0, 1), c(0)]],
         [[c(1), c(0)], [c(0), c(-1)]]]
I4 = [[c(int(i == j)) for j in range(4)] for i in range(4)]
GAMMA = [block(Z2, I2, I2, Z2)] + \
        [block(Z2, s, cm_scale(c(-1), s), Z2) for s in PAULI]
ETA_D = [1, -1, -1, -1]

anti_ok = True
for m in range(4):
    for n in range(4):
        lhs = cm_add(cm_mul(GAMMA[m], GAMMA[n]), cm_mul(GAMMA[n], GAMMA[m]))
        rhs = cm_scale(c(2 * ETA_D[m] if m == n else 0), I4)
        if lhs != rhs:
            anti_ok = False
check("Dirac Weyl basis {g_m, g_n} = 2 eta_mn I_4", anti_ok, True)
G5 = cm_scale(c(0, 1), cm_mul(cm_mul(GAMMA[0], GAMMA[1]),
                              cm_mul(GAMMA[2], GAMMA[3])))
check("Dirac gamma5^2 = I_4", cm_mul(G5, G5), I4)

grade = {0: [I4], 1: list(GAMMA), 2: [], 3: [], 4: [G5]}
for m, n in combinations(range(4), 2):
    comm = cm_add(cm_mul(GAMMA[m], GAMMA[n]),
                  cm_scale(c(-1), cm_mul(GAMMA[n], GAMMA[m])))
    grade[2].append(cm_scale(c(0, Fr(1, 2)), comm))
for m in range(4):
    grade[3].append(cm_mul(GAMMA[m], G5))
CLIFFORD16 = [g for r in range(5) for g in grade[r]]
counts = [len(grade[r]) for r in range(5)]
check("Dirac grade counts 1 + 4 + 6 + 4 + 1",
      counts, [comb(4, r) for r in range(5)])
check("Dirac basis size 16", len(CLIFFORD16), 16)
check("Dirac even part 1 + 6 + 1 = 8", counts[0] + counts[2] + counts[4], 8)
check("Dirac odd part 4 + 4 = 8", counts[1] + counts[3], 8)
check("sum_r C(4,r) = 16", sum(comb(4, r) for r in range(5)), 16)


def real_rows(mats):
    """Complex rank r of mats equals (real rank of {v, i v}) / 2."""
    rows = []
    for mtx in mats:
        for z in (c(1), c(0, 1)):
            w = cm_scale(z, mtx)
            rows.append([x[0] for x in flatten(w)] + [x[1] for x in flatten(w)])
    return rows


check("Dirac 16 basis matrices are C-linearly independent (rank 16)",
      rank_q(real_rows(CLIFFORD16)) // 2, 16)
check("dim_C M_4(C) = 4 x 4 = 16", len(flatten(I4)), 16)

# ---------------------------------------------------------------------------
# Pati-Salam (4,2,1)_L + (4bar,1,2)_L versus so(10) even-occupation weights.
# PS convention: colour c in Fin 4 (c = 3 is lepton), B-L = 1/3 for quarks,
# -1 for the lepton; the right branch is the charge conjugate (opposite B-L).
# Y = T3R + (B-L)/2, Q = T3L + Y.
# so(10) convention: occupation n in {0,1}^5 with even sum, spinor weight
# s_i = 1/2 - n_i; T3L = (s4+s5)/2, T3R = (s4-s5)/2, B-L = -(2/3)(s1+s2+s3).
# ---------------------------------------------------------------------------

def ps_states():
    out = []
    for colour in range(4):
        bl = Fr(1, 3) if colour < 3 else Fr(-1)
        for t in (Fr(1, 2), Fr(-1, 2)):
            out.append(("L", t, Fr(0), bl))
            out.append(("R", Fr(0), t, -bl))
    res = []
    for side, t3l, t3r, bl in out:
        y = t3r + bl / 2
        res.append((side, (t3l, t3r, bl, y, t3l + y)))
    return res


PS = ps_states()
check("Pati-Salam |Fin4 x Fin2| = 8", len(list(product(range(4), range(2)))), 8)
check("Pati-Salam (4,2,1) + (4bar,1,2) dims 4*2*1 + 4*1*2 = 16",
      4 * 2 * 1 + 4 * 1 * 2, 16)
check("Pati-Salam PSState count 8 + 8 = 16", Counter(s for s, _ in PS),
      Counter({"L": 8, "R": 8}))
check("Pati-Salam T3L != 0 iff T3R = 0 on all 16 states",
      all((q[0] != 0) == (q[1] == 0) for _, q in PS), True)
check("Pati-Salam left Q multiset {2/3 x3, -1/3 x3, 0, -1}",
      Counter(q[4] for s, q in PS if s == "L"),
      Counter({Fr(2, 3): 3, Fr(-1, 3): 3, Fr(0): 1, Fr(-1): 1}))
check("Pati-Salam right (conjugate) Q multiset {-2/3 x3, 1/3 x3, 0, 1}",
      Counter(q[4] for s, q in PS if s == "R"),
      Counter({Fr(-2, 3): 3, Fr(1, 3): 3, Fr(0): 1, Fr(1): 1}))
check("Pati-Salam right branch B-L multiset is the negated left one",
      Counter(-q[2] for s, q in PS if s == "R"),
      Counter(q[2] for s, q in PS if s == "L"))
check("Pati-Salam total electric charge over 16 states = 0",
      sum(q[4] for _, q in PS), 0)
nu_c = [q for s, q in PS if s == "R" and q[2] == 1 and q[4] == 0]
check("Pati-Salam right branch contains one neutral nu_R^c (Y = 0)",
      [(q[3], q[4]) for q in nu_c], [(Fr(0), Fr(0))])

even_occ = [n for n in product((0, 1), repeat=5) if sum(n) % 2 == 0]
check("so(10) even-occupation weights in {0,1}^5: 16 of 32",
      (len(even_occ), 2 ** 5), (16, 32))


def so10_charges(n):
    s = [Fr(1, 2) - x for x in n]
    t3l = (s[3] + s[4]) / 2
    t3r = (s[3] - s[4]) / 2
    bl = Fr(-2, 3) * (s[0] + s[1] + s[2])
    y = t3r + bl / 2
    return (t3l, t3r, bl, y, t3l + y)


check("so(10) even weights and PSState have equal 5-charge multisets "
      "(a charge-preserving bijection exists)",
      Counter(so10_charges(n) for n in even_occ), Counter(q for _, q in PS))
check("so(10) 5-charge classes: 4 colour triplets + 4 singlets",
      sorted(Counter(so10_charges(n) for n in even_occ).values()),
      [1, 1, 1, 1, 3, 3, 3, 3])

# ---------------------------------------------------------------------------

print(f"{N_CHECKS} checks, {N_FAIL} failures")
sys.exit(1 if N_FAIL else 0)
