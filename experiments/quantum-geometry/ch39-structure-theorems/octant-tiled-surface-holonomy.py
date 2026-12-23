#!/usr/bin/env python3
"""Finite checks for the holonomy of surfaces tiled by octants of the sphere.

Holonomy groups are found by carrying signed frames across the sides of the
tiles until nothing new is reached.  Minimal covers are built tile by tile, and
their vertices, Euler characteristic, degree and symmetries are counted.  The
predicted groups are built separately from the formulas.  The six-valent
surfaces are also found by an exhaustive search over all ways of glueing.
All arithmetic is exact.
The statements and proofs are in octant-tiled-surface-holonomy.md.

Run: python3 experiments/quantum-geometry/ch39-structure-theorems/octant-tiled-surface-holonomy.py
"""
import itertools
import random
import sys
from collections import Counter, deque
from math import gcd, lcm

CHECKS = 0
FAILURES = 0


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


class Tally:
    """Collects many cases of several claims; one line is printed per claim."""

    def __init__(self):
        self.cases, self.bad = Counter(), {}

    def __call__(self, claim, good, info=""):
        self.cases[claim] += 1
        if not good and len(self.bad.setdefault(claim, [])) < 3:
            self.bad[claim].append(info)

    def report(self, prefix):
        for claim, n in self.cases.items():
            check("%s: %s (%d cases)" % (prefix, claim, n), self.bad.get(claim, []), [])


# --------------------------------------------------------------------------
# Signed frames and the group W of the 48 signed permutation matrices
#
# A frame is a triple of nonzero integers in {+-1,+-2,+-3} with distinct
# absolute values, the signed axes of the corners 0, 1, 2.  An element g of W is
# stored as the triple of the images of e1, e2, e3.
# --------------------------------------------------------------------------

S3 = list(itertools.permutations(range(3)))
W = [tuple(s * (i + 1) for s, i in zip(e, p)) for p in S3 for e in itertools.product((1, -1), repeat=3)]
ID = (1, 2, 3)
MINUS = (-1, -2, -3)


def psign(p):
    return 1 if p in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1


def act(g, lam):
    return tuple(g[abs(x) - 1] if x > 0 else -g[abs(x) - 1] for x in lam)


def inverse(g):
    r = [0, 0, 0]
    for i, x in enumerate(g):
        r[abs(x) - 1] = i + 1 if x > 0 else -(i + 1)
    return tuple(r)


def signs(g):
    return 1 if g[0] * g[1] * g[2] > 0 else -1


def perm(g):
    return tuple(abs(x) - 1 for x in g)


def det(g):
    return signs(g) * psign(perm(g))


def closure(gens):
    G, queue = {ID}, [ID]
    for g in queue:
        for h in gens:
            k = act(g, h)
            if k not in G:
                G.add(k)
                queue.append(k)
    return G


def colour_group(gens):
    G, queue = {(0, 1, 2)}, [(0, 1, 2)]
    for g in queue:
        for h in gens:
            k = tuple(g[h[i]] for i in range(3))
            if k not in G:
                G.add(k)
                queue.append(k)
    return G


def group_over(M, rule):
    """all g in W with permutation part in M and rule(product of signs, sign of the permutation)"""
    return {g for g in W if perm(g) in M and rule(signs(g), psign(perm(g)))}


def product_one(s, _):
    return s == 1


def everything(_s, _p):
    return True


def rotation(s, p):
    return s * p == 1


V4 = group_over({(0, 1, 2)}, product_one)


# --------------------------------------------------------------------------
# Tiled surfaces
#
# A surface is a dictionary {(f, i): (g, m)}.  The side of the face f opposite
# its corner i is glued to the face g, and m sends the corners of f to those of
# g; m[i] is the corner of g opposite the glued side.
# --------------------------------------------------------------------------

def cross(S, f, lam, i):
    g, m = S[(f, i)]
    r = [0, 0, 0]
    for j in range(3):
        r[m[j]] = -lam[j] if j == i else lam[j]
    return g, tuple(r)


def surface(pairs):
    """from a list of ((f,i),(g,j),flip): end corners in increasing or, with flip, reversed order"""
    S = {}
    for (f, i), (g, j), flip in pairs:
        a = [c for c in range(3) if c != i]
        b = [c for c in range(3) if c != j][::-1 if flip else 1]
        m, k = [0] * 3, [0] * 3
        m[i], m[a[0]], m[a[1]] = j, b[0], b[1]
        k[j], k[b[0]], k[b[1]] = i, a[0], a[1]
        S[(f, i)], S[(g, j)] = (g, tuple(m)), (f, tuple(k))
    return S


def faces(S):
    return len(S) // 3


def well_glued(S):
    for (f, i), (g, m) in S.items():
        h, k = S[(g, m[i])]
        if h != f or (g, m[i]) == (f, i) or any(k[m[j]] != j for j in range(3)):
            return False
    return True


def cover(S, f0, lam0):
    """the (face, frame) pairs reachable from (f0, lam0): the tiles of the minimal cover"""
    seen, queue = {(f0, lam0)}, [(f0, lam0)]
    for f, lam in queue:
        for i in range(3):
            y = cross(S, f, lam, i)
            if y not in seen:
                seen.add(y)
                queue.append(y)
    return seen


def holonomy(S, f0, lam0=ID):
    C = cover(S, f0, lam0)
    back = inverse(lam0)
    return {act(lam, back) for f, lam in C if f == f0}, C


def corner_loop(S, f, lam, c):
    """frame carried once around the corner c of f, and the degree of that vertex"""
    a, b = [j for j in range(3) if j != c]
    x, d = (f, c, b), 0
    while True:
        m = S[(x[0], x[2])][1]
        g, lam = cross(S, x[0], lam, x[2])
        d += 1
        c2 = m[x[1]]
        x = (g, c2, 3 - c2 - m[x[2]])
        if x == (f, c, b):
            return lam, d


def vertices(S):
    """sorted list of the degrees of the vertices"""
    out, seen = [], set()
    for f in {f for f, _ in S}:
        for c in range(3):
            if (f, c) in seen:
                continue
            a, b = [j for j in range(3) if j != c]
            x, d = (f, c, b), 0
            while True:
                g, m = S[(x[0], x[2])]
                seen.add((x[0], x[1]))
                d += 1
                c2 = m[x[1]]
                x = (g, c2, 3 - c2 - m[x[2]])
                if x == (f, c, b):
                    break
            out.append(d)
    return sorted(out)


def orientable(S):
    f0 = next(iter(S))[0]
    o, queue = {f0: 1}, [f0]
    for f in queue:
        for i in range(3):
            g, m = S[(f, i)]
            v = -o[f] * psign(m)
            if g not in o:
                o[g] = v
                queue.append(g)
            elif o[g] != v:
                return False
    return len(o) == faces(S)


def cover_data(S, hol, C):
    """(all claims of Theorem 2(d) that can be counted hold, genus, degree)"""
    T = {((f, lam), i): (cross(S, f, lam, i), S[(f, i)][1]) for f, lam in C for i in range(3)}
    F, H = faces(S), len(hol)
    over = vertices(T)
    good = len(C) == F * H and orientable(T)
    good &= over == sorted(x for d in vertices(S) for x in [lcm(d, 4)] * (H * gcd(d, 4) // 4))
    octants = Counter(tuple(sorted(lam, key=abs)) for _, lam in C)
    good &= len(octants) == 8 and set(octants.values()) == {F * H // 8} and F * H % 8 == 0
    chi = len(over) - 3 * len(C) // 2 + len(C)
    good &= 4 * chi == H * (sum(gcd(d, 4) for d in vertices(S)) - 2 * F)
    return good, 1 - chi // 2, F * H // 8


def square_model(p, q, klein, shift):
    """p x q squares with diagonals of slope +1 and (0,y)~(p,y);
    torus (x,0)~(x+shift,q), Klein bottle (x,0)~(shift-x,q)"""
    sides = {}
    for i, j, t in itertools.product(range(p), range(q), "LU"):
        v = [(i, j), (i + 1, j), (i + 1, j + 1)] if t == "L" else [(i, j), (i + 1, j + 1), (i, j + 1)]
        for k in range(3):
            ka, kb = [m for m in range(3) if m != k]
            a, b = v[ka], v[kb]
            if a[0] == b[0]:                                 # vertical side
                lo = min(a[1], b[1])
                key, ends = ("V", a[0] % p, lo), {ka: a[1] - lo, kb: b[1] - lo}
            elif a[1] == b[1]:                               # horizontal side
                y, xa, xb = a[1], a[0], b[0]
                if y == 0:
                    y = q
                    xa, xb = (shift - xa, shift - xb) if klein else (xa + shift, xb + shift)
                lo = min(xa, xb)
                key, ends = ("H", lo % p, y), {ka: xa - lo, kb: xb - lo}
            else:
                key, ends = ("D", i, j), {ka: a[0] - i, kb: b[0] - i}
            sides.setdefault(key, []).append(((t, i, j), k, ends))
    S = {}
    for two in sides.values():
        assert len(two) == 2
        for (f, k, e), (g, l, d) in (two, two[::-1]):
            m = [0, 0, 0]
            m[k] = l
            for c, val in e.items():
                m[c] = next(n for n, w in d.items() if w == val)
            S[(f, k)] = (g, tuple(m))
    return S


# --------------------------------------------------------------------------
# Quotients of the triangular tiling; a + b*omega is the pair (a, b)
# --------------------------------------------------------------------------

def add(z, w):
    return z[0] + w[0], z[1] + w[1]


def bar(z):
    return z[0] - z[1], -z[1]


def times_omega(z):
    return -z[1], z[0] - z[1]


def chi(z):
    return (z[0] + z[1]) % 3


def plane_quotient(p, s, q, glide=None):
    """quotient by <p, s + q omega> and, if given, by z -> e*bar(z) + b with glide=(e, b)"""
    def reduce(z):
        k = z[1] // q
        m = (z[0] - k * s) // p
        return -(k * s + m * p), -k * q

    def canonical(t):
        cands = [t]
        if glide:
            e, b = glide
            cands.append(tuple(add((e * bar(z)[0], e * bar(z)[1]), b) for z in t))
        best = None
        for u in cands:
            tr = reduce(min(u))
            u = tuple(add(z, tr) for z in u)
            key = tuple(sorted(u))
            if best is None or key < best[0]:
                best = key, tuple(key.index(z) for z in u)
        return best
    start = canonical(((0, 0), (1, 0), (1, 1)))[0]
    S, seen, queue = {}, {start}, [start]
    for f in queue:
        for i in range(3):
            j, k = [m for m in range(3) if m != i]
            t = list(f)
            t[i] = (f[j][0] + f[k][0] - f[i][0], f[j][1] + f[k][1] - f[i][1])
            g, order = canonical(tuple(t))
            S[(f, i)] = g, order
            if g not in seen:
                seen.add(g)
                queue.append(g)
    return S, start


def torus(p, q, s=0):
    return plane_quotient(p, s, q)


def bottle_one(p, q, c=0):
    return plane_quotient(p, q, 2 * q, (-1, (c, q)))


def bottle_two(p, q):
    b = (p // 2, 0) if p % 2 == 0 else ((p + 1) // 2, 1)     # b = p/2 or (p + sqrt(-3))/2
    assert 2 * b[0] - b[1] == p
    return plane_quotient(p, q, 2 * q, (1, b))


def canonical_code(S):
    """equal codes if and only if the tiled surfaces are isomorphic"""
    best = None
    for f in {f for f, _ in S}:
        for p in S3:
            num, order, lab, code = {f: 0}, [f], {f: p}, []
            for g in order:
                P = lab[g]
                for i in range(3):
                    h, m = S[(g, P[i])]
                    if h not in num:
                        num[h] = len(order)
                        order.append(h)
                        lab[h] = tuple(m[P[c]] for c in range(3))
                    code.append((num[h], tuple(lab[h].index(m[P[c]]) for c in range(3))))
            if best is None or code < best:
                best = code
    return tuple(best)


def six_valent(F):
    """codes of all connected glueings of F triangles in which every vertex has degree 6

    Triangles are attached one at a time to the first free side.  For every free
    side end the other end of its fan of corners and the size of the fan are kept."""
    S, other, size, found = {}, {}, {}, set()

    def new_face(f):
        for c in range(3):
            a, b = [i for i in range(3) if i != c]
            other[f, a, c], other[f, b, c] = (f, b, c), (f, a, c)
            size[f, a, c] = size[f, b, c] = 1

    def join(x, y, log):
        ox, oy = other[x], other[y]
        if ox == y:
            return size[x] == 6
        n = size[x] + size[y]
        if n > 6:
            return False
        for z in (ox, oy):
            log.append((z, other[z], size[z]))
        other[ox], other[oy] = oy, ox
        size[ox] = size[oy] = n
        return True

    def extend(n):
        side = next(((f, i) for f in range(n) for i in range(3) if (f, i) not in S), None)
        if side is None:
            if n == F:
                found.add(canonical_code(S))
            return
        f, i = side
        cs = [c for c in range(3) if c != i]
        options = [(g, j, ds) for g in range(f, n) for j in range(3) if (g, j) != side and (g, j) not in S
                   for ds in ([c for c in range(3) if c != j], [c for c in range(3) if c != j][::-1])]
        if n < F:
            options.append((n, i, cs))
        for g, j, ds in options:
            if g == n:
                new_face(g)
            m, k = [0] * 3, [0] * 3
            m[i], m[cs[0]], m[cs[1]] = j, ds[0], ds[1]
            k[j], k[ds[0]], k[ds[1]] = i, cs[0], cs[1]
            S[(f, i)], S[(g, j)] = (g, tuple(m)), (f, tuple(k))
            log = []
            if all([join((f, i, a), (g, j, b), log) for a, b in zip(cs, ds)]):
                extend(n + (g == n))
            for z, o, w in reversed(log):
                other[z], size[z] = o, w
            del S[(f, i)], S[(g, j)]
    new_face(0)
    extend(1)
    return found


# --------------------------------------------------------------------------
# Isomorphisms of covers that commute with the development
# --------------------------------------------------------------------------

def development_maps(S, C, base, S2, C2):
    """all maps of tiled surfaces C -> C2 with the same development, as dictionaries"""
    def neighbours(T, x):
        axes = [abs(v) for v in x[1]]
        return tuple(cross(T, x[0], x[1], axes.index(a)) for a in ID)

    def octant(x):
        return tuple(sorted(x[1], key=abs))
    n1 = {x: neighbours(S, x) for x in C}
    n2 = {x: neighbours(S2, x) for x in C2}
    maps = []
    for y in C2:
        if octant(y) != octant(base):
            continue
        phi, queue, good = {base: y}, deque([base]), True
        while queue and good:
            u = queue.popleft()
            for v, w in zip(n1[u], n2[phi[u]]):
                if v not in phi:
                    phi[v] = w
                    queue.append(v)
                elif phi[v] != w:
                    good = False
                    break
        if good:
            maps.append(phi)
    return maps


def orders(base, autos):
    out = Counter()
    for phi in autos:
        x, n = phi[base], 1
        while x != base:
            x, n = phi[x], n + 1
        out[n] += 1
    return out


def orders_abelian(a, b):
    return Counter(lcm(a // gcd(a, x), b // gcd(b, y)) for x in range(a) for y in range(b))


# --------------------------------------------------------------------------
# The checks
# --------------------------------------------------------------------------

def check_group():
    check("W has 48 elements, 24 with product of signs +1, V4 has 4",
          (len(set(W)), sum(signs(g) == 1 for g in W), len(V4)), (48, 24, 4))
    check("product of signs, |g| and det are homomorphisms on W", all(
        signs(act(g, h)) == signs(g) * signs(h) and det(act(g, h)) == det(g) * det(h)
        and perm(act(g, h)) == tuple(perm(g)[i] for i in perm(h)) for g in W for h in W), True)


def check_theorem1():
    t = {False: Tally(), True: Tally()}
    for p, q, klein in itertools.product(range(1, 8), range(1, 8), (False, True)):
        for c in range(p if p <= 4 and q <= 4 else 1):
            S, tally, info = square_model(p, q, klein, c), t[klein], (p, q, c)
            hol, C = holonomy(S, ("L", 0, 0))
            tally("2pq faces, pq vertices of degree 6, %s"
                  % ("not orientable" if klein else "orientable"),
                  well_glued(S) and faces(S) == 2 * p * q and vertices(S) == [6] * (p * q)
                  and orientable(S) != klein, info)
            shift = tuple((k + p) % 3 for k in range(3))
            other = tuple((c + q - k if klein else k + q + c) % 3 for k in range(3))
            tally("Hol = V4 x| M as a set of matrices",
                  hol == group_over(colour_group([shift, other]), product_one), info)
            size = (8 if p % 3 == 0 else 24) if klein else (4 if p % 3 == 0 and (q + c) % 3 == 0 else 12)
            tally("order of Hol is %s" % ("8 if 3|p, else 24" if klein else "4 if 3|p and 3|q+s, else 12"),
                  len(hol) == size, info)
            tally("cover: sheets, vertices, genus and degree 1+pq|Hol|/4, pq|Hol|/4",
                  cover_data(S, hol, C) == (True, 1 + p * q * size // 4, p * q * size // 4), info)
    t[False].report("Theorem 1, tori T_(p,q;s)")
    t[True].report("Theorem 1, bottles K_(p,q;c)")
    for name, args, want in (("T_(1,1)", (1, 1, False, 0), (12, 3, 4)), ("K_(1,1)", (1, 1, True, 0), (24, 6, 7)),
                             ("T_(2,2)", (2, 2, False, 0), (12, 12, 13)), ("K_(2,2)", (2, 2, True, 0), (24, 24, 25)),
                             ("T_(3,3)", (3, 3, False, 0), (4, 9, 10)), ("K_(3,3)", (3, 3, True, 0), (8, 18, 19))):
        S = square_model(*args)
        hol, C = holonomy(S, ("L", 0, 0))
        good, genus, degree = cover_data(S, hol, C)
        check("%s: |Hol|, degree and genus of the cover = %d, %d, %d" % ((name,) + want),
              (good, len(hol), degree, genus), (True,) + want)


def check_classification():
    tally = Tally()
    for p, q in itertools.product(range(1, 5), repeat=2):
        for c in range(p):
            K = canonical_code(square_model(p, q, True, c))
            tally("T_(p,q;s) is the quotient by <z+p, z+s+q omega>",
                  canonical_code(square_model(p, q, False, c)) == canonical_code(torus(p, q, c)[0]), (p, q, c))
            tally("K_(p,q;c) is the quotient by <z+p, -bar z+c+q omega>",
                  K == canonical_code(bottle_one(p, q, c)[0]), (p, q, c))
            tally("K_(p,q;c) = K_(p,q;0)", K == canonical_code(square_model(p, q, True, 0)), (p, q, c))
    tally.report("Theorem 3(a)")
    for v, want in enumerate((3, 5, 6, 9, 6, 11, 7, 13, 10, 12), 1):
        div = [(p, v // p) for p in range(1, v + 1) if v % p == 0]
        T = {canonical_code(torus(p, q, s)[0]) for p, q in div for s in range(p)}
        K = {canonical_code(bottle_one(p, q)[0]) for p, q in div}
        K2 = {canonical_code(bottle_two(p, q)[0]) for p, q in div}
        found = six_valent(2 * v)
        check("Theorem 3(a): number of vertices %d: %d six-valent surfaces, %d tori, %d bottles K, %d bottles K'"
              % (v, want, len(T), len(K), len(K2)),
              (found == T | K | K2, len(found), len(T) + len(K) + len(K2), len(K), len(K2)),
              (True, want, want, len(div), len(div)))


def lattice_data(basis):
    """for L with this basis: L in J?, basis of I = L cap J, [Z[omega]:I], invariants of J/I, I an ideal?"""
    in_j = all(chi(z) == 0 for z in basis)
    u, v = basis
    if not in_j:
        if chi(u) == 0:
            u, v = v, u
        k = next(t for t in range(3) if chi((v[0] + t * u[0], v[1] + t * u[1])) == 0)
        u, v = (3 * u[0], 3 * u[1]), (v[0] + k * u[0], v[1] + k * u[1])
    index = abs(u[0] * v[1] - u[1] * v[0])
    # a + b omega = -b (1 - omega) + (a+b)/3 * 3 in the basis 1 - omega, 3 of J
    m = [(-z[1], (z[0] + z[1]) // 3) for z in (u, v)]
    d = gcd(*m[0], *m[1])
    n = abs(m[0][0] * m[1][1] - m[0][1] * m[1][0])

    def inside(z):
        return (z[0] * v[1] - z[1] * v[0]) % index == 0 and (u[0] * z[1] - u[1] * z[0]) % index == 0
    return in_j, index, (d, n // d), inside(times_omega(u)) and inside(times_omega(v))


def colour_frame(start):
    """frame of the start tile given by the colours, product of signs +1 on up and -1 on down tiles"""
    lam = [chi(z) + 1 for z in start]
    if (start[1][0] - start[0][0], start[1][1] - start[0][1]) != (1, 0):
        lam[0] = -lam[0]
    return tuple(lam)


def check_theorems_3_4():
    t3, t4 = Tally(), Tally()
    for p, q in itertools.product(range(1, 6), repeat=2):
        todo = [("T", torus(p, q, s), [(p, 0), (s, q)], s) for s in range(p)]
        todo += [("K", bottle_one(p, q), [(p, 0), (q, 2 * q)], 0), ("K'", bottle_two(p, q), [(p, 0), (q, 2 * q)], 0)]
        covers = {}
        for kind, (S, start), basis, s in todo:
            info = (kind, p, q, s)
            in_j, index, invariants, ideal = lattice_data(basis)
            lam0 = colour_frame(start)
            hol, C = holonomy(S, start, lam0)
            cyc = colour_group([] if in_j else [(1, 2, 0)])
            if kind == "T":
                t3("T_(p,q;s), Hol = V4 or A4 as a set", hol == group_over(cyc, product_one), info)
            elif kind == "K'":
                t3("K'_(p,q), Hol = {+-1}^3 or A4 x C2 as a set", hol == group_over(cyc, everything), info)
            else:
                flip = tuple((q - k) % 3 for k in range(3))
                M = colour_group([flip] if in_j else [flip, (1, 2, 0)])
                t3("K_(p,q), Hol = V4 x| C2 or V4 x| S3 as a set", hol == group_over(M, product_one), info)
            t3("|Hol| = 4 [Lambda:L] [L:L cap J]",
               len(hol) == 4 * (1 if kind == "T" else 2) * (1 if in_j else 3), info)
            t4("cover has degree [Z[omega]:I] and genus 1+[Z[omega]:I]",
               cover_data(S, hol, C) == (True, index + 1, index), info)
            if p * q > 9:
                continue
            base = (start, lam0)
            autos = development_maps(S, C, base, S, C)
            covers[kind, s] = S, C, base
            if ideal:
                t4("I an ideal: development regular", len(autos) == index, info)
            else:
                t4("I not an ideal: covering group of the development is J/I",
                   3 * len(autos) == index and orders(base, autos) == orders_abelian(*invariants), info)
            if kind != "T":
                pp = p // 3 if p % 3 == 0 else p
                t4("bottles: I is no ideal and J/I = C_gcd(p',q) x C_2lcm(p',q)",
                   not ideal and invariants == (gcd(pp, q), 2 * lcm(pp, q)), info)
            elif s == 0:
                t4("T_(p,q): J/I = C_p x C_q, or C_gcd/3 x C_lcm if 3|p and 3|q",
                   orders_abelian(*invariants) == (orders_abelian(gcd(p, q) // 3, lcm(p, q)) if in_j
                                                   else orders_abelian(p, q)), info)
                t4("T_(p,q): I is an ideal iff p=q, or p=3q with 3 not | q, or q=3p with 3 not | p",
                   ideal == (p == q or p == 3 * q and q % 3 > 0 or q == 3 * p and p % 3 > 0), info)
        if covers:
            S, C, base = covers["K", 0]
            t4("K_(p,q) and K'_(p,q) have the same cover with the same development",
               len(C) == len(covers["K'", 0][1]) and
               len(development_maps(S, C, base, *covers["K'", 0][:2])) == len(C) // 24, (p, q))
    t3.report("Theorem 3(b)")
    t4.report("Theorem 4")
    # the curve of genus 4
    S, start = torus(1, 1)
    hol, C = holonomy(S, start, ID)
    base = (start, ID)
    autos = development_maps(S, C, base, S, C)
    check("Theorem 4: Y has 24 tiles, 6 vertices of degree 12, genus 4 and 3 covering transformations",
          (len(C), cover_data(S, hol, C), len(autos)), (24, (True, 4, 3), 3))
    check("Theorem 4: the development of Y keeps the orientation of the plane",
          {(f == ((0, 0), (1, 0), (1, 1)), det(lam)) for f, lam in C}, {(True, 1), (False, -1)})
    hit = Counter()
    for x in C:
        for u in x[1]:
            y = x
            for _ in range(4):                               # counterclockwise about the axis u
                f, lam = y
                c = lam.index(u)
                a, b = [k for k in range(3) if k != c]
                if det((u, lam[a], lam[b])) != 1:
                    a, b = b, a
                y = cross(S, f, lam, a)
            hit[tuple(i for i, phi in enumerate(autos) if phi[x] == y)] += 1
    check("Theorem 4: all 72 loops of four corners give one nontrivial element of C3",
          (sorted(hit.values()), [len(k) for k in hit], autos[next(iter(hit))[0]][base] != base), ([72], [1], True))


def theorem2(S, tally, info, rows):
    """all claims of Theorem 2 that can be tested on one surface with a face called 0"""
    hol, C = holonomy(S, 0)
    fs = {f for f, _ in S}
    M = {perm(g) for g in hol}
    tally("glueing is an involution on sides without fixed side", well_glued(S), info)
    tally("orientable iff Hol in SO(3)", orientable(S) == all(det(g) == 1 for g in hol), info)
    for c in range(3):
        lam, d = corner_loop(S, 0, ID, c)
        a, b = (c + 1) % 3, (c + 2) % 3
        turn = [0, 0, 0]
        turn[c], turn[a], turn[b] = c + 1, b + 1, -(a + 1)
        power = ID
        for _ in range(d % 4):
            power = act(tuple(turn), power)
        tally("loop around a corner of degree d is a rotation by d quarter turns", lam in (power, inverse(power)),
              info)
    if any(sum(corner_loop(S, f, ID, c)[1] % 4 == 2 for c in range(3)) >= 2 for f in fs):
        tally("two corners of one face with degree 2 mod 4 give V4 in Hol", V4 <= hol, info)
    # all values (rho, w) by carrying unsigned frames and orientations, and the parity of the length
    pairs, start = set(), (0, (0, 1, 2), 1, 1)
    seen, queue = {start}, [start]
    for f, r, o, e in queue:
        if f == 0:
            pairs.add((r, o, e))
        for i in range(3):
            g, m = S[(f, i)]
            r2 = [0] * 3
            for j in range(3):
                r2[m[j]] = r[j]
            y = (g, tuple(r2), -o * psign(m), -e)
            if y not in seen:
                seen.add(y)
                queue.append(y)
    tally("(-1)^length = w sgn(rho)", all(e == o * psign(r) for r, o, e in pairs), info)
    tally("(|g|, product of signs) runs through (rho, w sgn(rho))",
          {(perm(g), signs(g)) for g in hol} == {(r, e) for r, _, e in pairs}, info)
    if V4 <= hol:
        if all(o == 1 for _, o, _ in pairs):
            row, want = 1, group_over(M, rotation)
        elif all(o == psign(r) for r, o, _ in pairs):
            row, want = 2, group_over(M, product_one)
        else:
            row, want = 3, group_over(M, everything)
        tally("V4 in Hol: Hol is given by the table", hol == want, info)
        rows[row, len(M)] += 1
    tally("cover: sheets, vertices, Euler characteristic, degree", cover_data(S, hol, C)[0], info)
    return hol


def connected_part(S):
    comp = {f for f, _ in cover(S, 0, ID)}
    return {k: v for k, v in S.items() if k[0] in comp}


def check_theorem2():
    tally, rows, count = Tally(), Counter(), 0
    sides = [(f, i) for f in range(2) for i in range(3)]

    def pairings(rest):
        if not rest:
            yield []
        for k in range(1, len(rest)):
            for tail in pairings(rest[1:k] + rest[k + 1:]):
                yield [(rest[0], rest[k])] + tail
    for pairing in pairings(sides):
        for flips in itertools.product((0, 1), repeat=3):
            S = surface([(a, b, x) for (a, b), x in zip(pairing, flips)])
            if len(connected_part(S)) == 6:
                count += 1
                theorem2(S, tally, (pairing, flips), rows)
    tally.report("Theorem 2, all %d connected glueings of two triangles" % count)
    tally, rows, rng = Tally(), Counter(), random.Random(20261223)
    for number in range(800):
        F = 2 * rng.randint(1, 6)
        if rng.random() < 0.5:                               # glueings that keep the three colours
            pairs = []
            for i in range(3):
                fs = list(range(F))
                rng.shuffle(fs)
                pairs += [((a, i), (b, i), 0) for a, b in zip(fs[::2], fs[1::2])]
        else:
            sides = [(f, i) for f in range(F) for i in range(3)]
            rng.shuffle(sides)
            pairs = [(a, b, rng.randint(0, 1)) for a, b in zip(sides[::2], sides[1::2])]
        theorem2(connected_part(surface(pairs)), tally, number, rows)
    tally.report("Theorem 2, 800 pseudo-random surfaces with 2 to 12 tiles")
    check("Theorem 2: all 10 possible pairs (row of the table, |M|) occur in the sample",
          sorted(rows), [(1, 1), (1, 2), (1, 3), (1, 6), (2, 2), (2, 6), (3, 1), (3, 2), (3, 3), (3, 6)])


PAIR_A = [((1, 2), (3, 1), 1), ((0, 2), (1, 1), 1), ((3, 2), (0, 1), 0),
          ((1, 0), (0, 0), 1), ((2, 0), (2, 2), 0), ((2, 1), (3, 0), 0)]
PAIR_B = [((0, 1), (2, 0), 1), ((0, 0), (3, 2), 1), ((1, 0), (3, 1), 1),
          ((1, 2), (2, 1), 1), ((3, 0), (1, 1), 0), ((0, 2), (2, 2), 1)]


def check_examples():
    for name, pairs, order in (("A", PAIR_A, 48), ("B", PAIR_B, 24)):
        S, tally = surface(pairs), Tally()
        hol = theorem2(S, tally, name, Counter())
        check("surface %s: 4 tiles, one vertex, not orientable, V4 in Hol, M=S3, |Hol|=%d" % (name, order),
              (faces(S), vertices(S), orientable(S), V4 <= hol, len({perm(g) for g in hol}), len(hol), tally.bad),
              (4, [12], False, True, 6, order, {}))
    S, start = bottle_two(3, 1)
    hol, _ = holonomy(S, start, ID)
    check("K'_(3,1): 3 vertices of degree 6, no colour monodromy, Hol = {+-1}^3",
          (vertices(S), hol == group_over({(0, 1, 2)}, everything)), ([6, 6, 6], True))
    hol, _ = holonomy(square_model(1, 1, True, 0), ("L", 0, 0))
    check("K_(1,1): Hol contains reflections and det(g) = sgn|g| on Hol",
          (min(det(g) for g in hol), all(det(g) == psign(perm(g)) for g in hol)), (-1, True))
    S, start = bottle_two(1, 1)
    hol, _ = holonomy(S, start, ID)
    check("K'_(1,1): one vertex of degree 6, |Hol| = 24 and -1 in Hol, so Hol is not S4",
          (vertices(S), len(hol), MINUS in hol), ([6], 24, True))


# --------------------------------------------------------------------------
# Every subgroup of W is a holonomy group
# --------------------------------------------------------------------------

OCTANTS = [tuple(s * a for s, a in zip(e, ID)) for e in itertools.product((1, -1), repeat=3)]
EDGES = [frozenset((s * a, t * b)) for a, b in ((1, 2), (1, 3), (2, 3)) for s in (1, -1) for t in (1, -1)]


def negate(o, i):
    return tuple(-x if j == i else x for j, x in enumerate(o))


def stays_connected(cut):
    """is the cube graph of the eight octants connected without the edges in cut?"""
    seen, queue = {OCTANTS[0]}, [OCTANTS[0]]
    for o in queue:
        for i in range(3):
            n = negate(o, i)
            if frozenset(o[j] for j in range(3) if j != i) not in cut and n not in seen:
                seen.add(n)
                queue.append(n)
    return len(seen) == 8


def image(h, edge):
    return frozenset(act(h, tuple(edge)))


def build(gens):
    """the surface of the proof of Theorem 5 for nontrivial generators"""
    S = {((kind, n, o), i): ((kind, n, negate(o, i)), (0, 1, 2)) for kind in "CO"
         for n in range(max(1, len(gens))) for o in OCTANTS for i in range(3)}
    if not gens:
        return {k: v for k, v in S.items() if k[0][0] == "C"}

    def reglue(A, edge, B, h):
        """side `edge` of each octant a on A to side h(edge) of h(a') on B, a' across the edge"""
        for a in OCTANTS:
            if edge <= set(a):
                i = next(j for j in range(3) if a[j] not in edge)
                im = act(h, negate(a, i))
                t = tuple(sorted(im, key=abs))
                m = tuple(t.index(x) for x in im)
                S[(A + (a,), i)] = (B + (t,), m)
                S[(B + (t,), m[i])] = (A + (a,), tuple(m.index(j) for j in range(3)))
    al, be = frozenset((1, 2)), frozenset((-1, -2))
    for n in range(len(gens) - 1):
        reglue(("C", n), al if n % 2 == 0 else be, ("C", n + 1), ID)
    for n, h in enumerate(gens):
        e = next(e for e in EDGES if image(h, e) != e)
        he = image(h, e)
        c = next(x for x in EDGES if x not in (al, be, e, he) and stays_connected({e, he, x}))
        reglue(("C", n), c, ("O", n), ID)
        reglue(("O", n), e, ("O", n), h)
    return S


def check_theorem5():
    subs, queue = {frozenset([ID])}, [frozenset([ID])]
    for H in queue:
        for g in W:
            if g not in H:
                K = frozenset(closure(list(H) + [g]))
                if K not in subs:
                    subs.add(K)
                    queue.append(K)
    classes = {min(tuple(sorted(act(act(g, h), inverse(g)) for h in H)) for g in W) for H in subs}
    check("W has 98 subgroups in 33 conjugacy classes", (len(subs), len(classes)), (98, 33))
    cuts = [set(c) for c in itertools.combinations(EDGES, 3) if not stays_connected(set(c))]
    stars = [{frozenset(p) for p in itertools.combinations(o, 2)} for o in OCTANTS]
    check("three removed edges disconnect the cube graph only for the 8 vertex stars",
          (len(cuts), all(c in stars for c in cuts)), (8, True))
    check("two removed edges never disconnect the cube graph",
          all(stays_connected(set(c)) for c in itertools.combinations(EDGES, 2)), True)
    tally = Tally()
    for H in sorted(subs, key=lambda H: (len(H), sorted(H))):
        gens, G = [], {ID}
        for g in sorted(H):
            if g not in G:
                gens.append(g)
                G = closure(gens)
        S = build(gens)
        hol, C = holonomy(S, ("C", 0, ID))
        tally("the constructed surface is connected and glued side to side",
              well_glued(S) and len({f for f, _ in C}) == faces(S), (len(H), gens))
        tally("its holonomy group is the given subgroup", hol == set(H), (len(H), gens))
        tally("orientable iff the subgroup lies in SO(3)", orientable(S) == all(det(g) == 1 for g in H),
              (len(H), gens))
        tally("cover: sheets, vertices, Euler characteristic, degree", cover_data(S, hol, C)[0], (len(H), gens))
    tally.report("Theorem 5, all subgroups")


def main():
    check_group()
    check_theorem1()
    check_theorem2()
    check_examples()
    check_classification()
    check_theorems_3_4()
    check_theorem5()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
