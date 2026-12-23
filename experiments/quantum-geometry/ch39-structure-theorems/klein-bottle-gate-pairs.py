#!/usr/bin/env python3
"""Finite checks for marked Klein-bottle gate pairs and commuting pairs.

Counts of pairs, lifts and conjugacy classes are obtained by enumerating all
pairs (A, B) in the groups themselves and closing them under conjugation by
generators.  The formulas are evaluated separately from the conjugacy classes
and centralizers of the finite group H and its quotient K = H/Z.  All
arithmetic is exact.
The statements and proofs are in klein-bottle-gate-pairs.md.

Run: python3 experiments/quantum-geometry/ch39-structure-theorems/klein-bottle-gate-pairs.py
"""
import itertools
import sys
from collections import Counter
from fractions import Fraction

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


# --------------------------------------------------------------------------
# Finite groups as multiplication tables; the identity has index 0
# --------------------------------------------------------------------------

class Group:
    def __init__(self, name, table, gens):
        self.name, self.M, self.n, self.gens = name, table, len(table), gens
        self.inv = [row.index(0) for row in table]
        n, M = self.n, table
        self.center = [z for z in range(n) if all(M[z][g] == M[g][z] for g in gens)]
        self.label = self.class_labels(range(n), range(n))
        self.reps = sorted(set(self.label.values()))
        self.k = len(self.reps)

    def conj(self, g, a):                                    # g a g^-1
        return self.M[self.M[g][a]][self.inv[g]]

    def comm(self, g, h):                                    # g h g^-1 h^-1
        return self.M[self.M[g][h]][self.inv[self.M[h][g]]]

    def class_labels(self, elements, by):
        """smallest element of the class of a under conjugation by the subgroup `by`"""
        by, lab = list(by), {}
        for a in elements:
            if a not in lab:
                cl = {self.conj(g, a) for g in by}
                m = min(cl)
                for b in cl:
                    lab[b] = m
        return lab

    def centralizer(self, a):
        return [g for g in range(self.n) if self.M[g][a] == self.M[a][g]]

    def closure(self, gens):
        seen, todo = {0}, [0]
        while todo:
            a = todo.pop()
            for g in gens:
                b = self.M[a][g]
                if b not in seen:
                    seen.add(b)
                    todo.append(b)
        return seen

    def order(self, a):
        n, x = 1, a
        while x:
            x, n = self.M[x][a], n + 1
        return n

    def quotient(self, Z):
        """quotient by the normal subgroup Z, with the projection as a list"""
        rep = [min(self.M[a][z] for z in Z) for a in range(self.n)]
        els = sorted(set(rep))
        pos = {a: i for i, a in enumerate(els)}
        pr = [pos[r] for r in rep]
        T = [[pr[self.M[a][b]] for b in els] for a in els]
        gens = sorted({pr[g] for g in self.gens} - {0}) or [0]
        return Group(self.name + "/Z", T, gens), pr


def generate(name, gens, mul, one):
    els, pos, i = [one], {one: 0}, 0
    while i < len(els):
        for g in gens:
            c = mul(els[i], g)
            if c not in pos:
                pos[c] = len(els)
                els.append(c)
        i += 1
    G = Group(name, [[pos[mul(a, b)] for b in els] for a in els], [pos[g] for g in gens])
    G.pos = pos
    return G


def quaternions(name, gens, d, scale):
    """Unit quaternions with coordinates (a + b sqrt d)/scale, a and b integers."""
    signs = [[(0, 1), (1, 1), (2, 1), (3, 1)], [(1, 1), (0, -1), (3, 1), (2, -1)],
             [(2, 1), (3, -1), (0, -1), (1, 1)], [(3, 1), (2, 1), (1, -1), (0, -1)]]

    def mul(p, q):
        out = [0] * 8
        for i in range(4):
            a, b = p[2 * i], p[2 * i + 1]
            if a or b:
                for j in range(4):
                    c, e = q[2 * j], q[2 * j + 1]
                    k, s = signs[i][j]
                    out[2 * k] += s * (a * c + d * b * e)
                    out[2 * k + 1] += s * (a * e + b * c)
        assert all(x % scale == 0 for x in out)
        return tuple(x // scale for x in out)
    return generate(name, gens, mul, (scale, 0, 0, 0, 0, 0, 0, 0))


def twisted(name, n, e, c):
    """a^k b^f with a^n = 1, b a b^-1 = a^e, b^2 = a^c"""
    def mul(x, y):
        return ((x[0] + y[0] * (e if x[1] else 1) + (c if x[1] and y[1] else 0)) % n, (x[1] + y[1]) % 2)
    return generate(name, [(1 % n, 0), (0, 1)], mul, (0, 0))


def dicyclic(n):
    return twisted("Dic%d" % n, 2 * n, -1, n)


def dihedral(n):
    return twisted("D%d" % n, n, -1, 0)


def cyclic(n):
    return generate("C%d" % n, [1 % n], lambda a, b: (a + b) % n, 0)


def direct(A, B):
    gens = [(g, 0) for g in A.gens] + [(0, g) for g in B.gens]
    return generate(A.name + "xC%d" % B.n, gens,
                    lambda x, y: (A.M[x[0]][y[0]], B.M[x[1]][y[1]]), (0, 0))


def heisenberg(p):
    return generate("Heis%d" % p, [(1, 0, 0), (0, 1, 0)],
                    lambda x, y: ((x[0] + y[0]) % p, (x[1] + y[1]) % p,
                                  (x[2] + y[2] + x[0] * y[1]) % p), (0, 0, 0))


def alternating4():
    return generate("A4", [(1, 2, 0, 3), (1, 0, 3, 2)],
                    lambda a, b: tuple(a[b[i]] for i in range(4)), (0, 1, 2, 3))


I_, OMEGA = (0, 0, 2, 0, 0, 0, 0, 0), (1, 0, 1, 0, 1, 0, 1, 0)
T24 = quaternions("2T", [I_, OMEGA], 2, 2)
O48 = quaternions("2O", [OMEGA, (0, 1, 0, 1, 0, 0, 0, 0)], 2, 2)
I120 = quaternions("2I", [(2, 0, 2, 0, 2, 0, 2, 0), (1, 1, -1, 1, 2, 0, 0, 0)], 5, 4)


# --------------------------------------------------------------------------
# Orbits
# --------------------------------------------------------------------------

def orbits(points, moves):
    """root of each point under the equivalence generated by the maps in moves"""
    parent = {p: p for p in points}

    def find(p):
        while parent[p] != p:
            parent[p] = parent[parent[p]]
            p = parent[p]
        return p
    for f in moves:
        for p in points:
            a, b = find(p), find(f(p))
            if a != b:
                parent[a] = b
    return {p: find(p) for p in points}


def number(orb):
    return len(set(orb.values()))


# --------------------------------------------------------------------------
# Marked pairs in ((H x H)/diag Z) : C2 by enumeration of all (A, B)
# --------------------------------------------------------------------------

class Pairs:
    """All A = [x,y]swap, B = [u,v] with A B A^-1 = B^-1, and their classes.

    [x,y] is stored as the smallest number x n + y in its coset of diag Z."""

    def __init__(self, H, Z):
        n, M, inv = H.n, H.M, H.inv
        self.n = n
        cos = [min(M[t][x] * n + M[t][y] for t in Z) for x in range(n) for y in range(n)]
        base = [i for i, c in enumerate(cos) if c == i]
        info = [(b, b // n, b % n, cos[inv[b // n] * n + inv[b % n]]) for b in base]
        pts = []
        for a in base:
            x, y = divmod(a, n)
            left = [M[M[x][v]][inv[x]] * n for v in range(n)]
            right = [M[M[y][u]][inv[y]] for u in range(n)]
            pts += [(a, b) for b, u, v, bi in info if cos[left[v] + right[u]] == bi]
        self.points = pts

        def move(g, h):                                      # conjugation by [g,h]
            gi, hi = inv[g], inv[h]

            def f(p):
                x, y = divmod(p[0], n)
                u, v = divmod(p[1], n)
                return (cos[M[M[g][x]][hi] * n + M[M[h][y]][gi]],
                        cos[M[M[g][u]][gi] * n + M[M[h][v]][hi]])
            return f

        def swap(p):
            x, y = divmod(p[0], n)
            u, v = divmod(p[1], n)
            return cos[y * n + x], cos[v * n + u]
        moves = [move(g, 0) for g in H.gens] + [move(0, g) for g in H.gens]
        self.even = orbits(pts, moves)
        self.full = orbits(pts, moves + [swap])


# --------------------------------------------------------------------------
# The formulas, from classes and centralizers
# --------------------------------------------------------------------------

def k_and_r(G, elements):
    lab = G.class_labels(elements, elements)
    return len(set(lab.values())), len({m for a, m in lab.items() if lab[G.inv[a]] == m})


def projective_formula(K):
    ks = [k_and_r(K, K.centralizer(g)) for g in K.reps]
    return sum(k for k, _ in ks), Fraction(sum(k + r for k, r in ks), 2)


def signed_formula(H, Z):
    """|Z:Z^2| N and (1/2) sum over s in Z/Z^2 of N + |Fix j_s|"""
    M = H.M
    Z2, T2 = sorted({M[t][t] for t in Z}), [t for t in Z if M[t][t] == 0]
    a = [min(M[h][t] for t in Z2) for h in range(H.n)]
    b = [min(M[u][t] for t in T2) for u in range(H.n)]
    pts = sorted({(a[h], b[u]) for h in range(H.n) for u in H.centralizer(h)})
    orb = orbits(pts, [lambda p, g=g: (a[H.conj(g, p[0])], b[H.conj(g, p[1])]) for g in H.gens])
    roots = sorted(set(orb.values()))
    N, total = len(roots), 0
    for s in sorted({min(M[t][q] for q in Z2) for t in Z}):
        total += N + sum(orb[(h, b[M[s][H.inv[u]]])] == orb[(h, u)] for h, u in roots)
    return len(Z) // len(Z2) * N, Fraction(total, 2)


def signed_formula_exponent_two(H, Z):
    kk = rr = 0
    for h in H.reps:
        C = H.centralizer(h)
        low = {a: min(H.M[a][z] for z in Z) for a in C}
        lab = {}
        for a in set(low.values()):
            lab[a] = min(low[H.conj(c, a)] for c in C)
        kk += len(set(lab.values()))
        rr += len({m for a, m in lab.items() if lab[low[H.inv[a]]] == m})
    return len(Z) * kk, Fraction(len(Z) * (kk + rr), 2)


def fixed_classes(H, t):
    return sum(H.label[H.M[t][c]] == c for c in H.reps)


# --------------------------------------------------------------------------
# One pair (H, Z): everything except the closed formulas
# --------------------------------------------------------------------------

def study(H, Z):
    zz, name = len(Z), "%s, |Z|=%d" % (H.name, len(Z))
    K, pr = H.quotient(Z)
    P, S = Pairs(K, [0]), Pairs(H, Z)
    nK, nH = K.n, H.n
    R, F = projective_formula(K)
    projective = (len(P.points), number(P.even), number(P.full))
    check("%s: %d projective pairs in %d even and %d full classes = |K|^2 k(K), R(K), sum of (k+r)/2"
          % ((name,) + projective), projective, (nK ** 2 * K.k, R, F))

    # the class of (P, Q) = (xy, u) separates the even classes exactly
    canon = {}

    def canonical(p, q):
        if (p, q) not in canon:
            orbit = {(K.conj(g, p), K.conj(g, q)) for g in range(nK)}
            m = min(orbit)
            for o in orbit:
                canon[o] = m
        return canon[(p, q)]
    data = {(a, b): (K.M[a // nK][a % nK], b // nK) for a, b in P.points}
    joint = {(P.even[p], canonical(*data[p])) for p in P.points}
    commuting = {canonical(p, q) for p in range(nK) for q in K.centralizer(p)}
    check(name + ": (P,Q) induces a bijection from even classes to Hom(Z^2,K)/K",
          (len(joint), {c for _, c in joint}), (projective[1], commuting))

    # obstruction [h,u] and lifts
    lift = [0] * nK
    for a in reversed(range(nH)):
        lift[pr[a]] = a
    kappa = {pt: H.comm(lift[data[pt][0]], lift[data[pt][1]]) for pt in P.points}
    dist = Counter(kappa.values())
    image, lifts = {}, Counter()
    for a, b in S.points:
        q = (pr[a // nH] * nK + pr[a % nH], pr[b // nH] * nK + pr[b % nH])
        image[(a, b)] = q
        lifts[q] += 1
    check("%s: pairs with [h,u]=t number (%s) for t in Z, and %d or 0 lifts according to [h,u]=1"
          % (name, ",".join(str(dist[t]) for t in Z), zz ** 2),
          ([zz * dist[t] for t in Z], all(lifts[q] == (zz ** 2 if kappa[q] == 0 else 0) for q in P.points)),
          ([nK ** 2 * fixed_classes(H, t) for t in Z], True))
    signed = (len(S.points), number(S.even), number(S.full))
    got, want = [signed], [(Fraction(nH ** 2 * H.k, zz),) + signed_formula(H, Z)]
    note = "general formula"
    if all(H.M[t][t] == 0 for t in Z):
        got.append(signed[1:])
        want.append(signed_formula_exponent_two(H, Z))
        note += " and exponent-2 formula"
    if zz % 2:
        total = 0
        for u in H.reps:
            C = H.centralizer(u)
            low = {a: min(H.M[a][z] for z in Z) for a in C}
            total += len({min(low[H.conj(c, a)] for c in C) for a in set(low.values())})
        got.append(signed[1])
        want.append(total)
        note += " and odd-|Z| formula"
    check("%s: %d signed pairs in %d even and %d full classes = %s" % ((name,) + signed + (note,)), got, want)
    if zz != 2:
        return None

    # fibres of signed classes over projective classes
    z, fibres, good = Z[1], {}, []
    for tag, proj, sign in (("even", P.even, S.even), ("full", P.full, S.full)):
        over = {}
        for s, q in image.items():
            over.setdefault(proj[q], set()).add(sign[s])
        sizes = Counter()
        for q in set(proj.values()):
            h, u = lift[data[q][0]], lift[data[q][1]]
            if kappa[q]:
                want = 0
            else:
                allowed = {pr[u]} if tag == "even" else {pr[u], pr[H.inv[u]]}
                merged = any(H.conj(g, h) == H.M[z][h] and pr[H.conj(g, u)] in allowed for g in range(nH))
                want = 2 if merged else 4
            size = len(over.get(q, ()))
            good.append(size == want)
            sizes[size] += 1
        fibres[tag] = (sizes[0], sizes[2], sizes[4])
    check("%s: fibres of size 0,2,4 occur %d,%d,%d times (even) and %d,%d,%d times (full) as the criterion says"
          % ((name,) + fibres["even"] + fibres["full"]),
          (all(good), sum(fibres["even"]), sum(fibres["full"])), (True,) + projective[1:])
    beta = fibres["even"][0]
    check("%s: balance beta=%d, and 4R-6beta=%d even signed classes" % (name, beta, 4 * R - 6 * beta),
          (fibres["even"][1], signed[1]), (beta, 4 * R - 6 * beta))
    blocked = len(P.points) - len(lifts)
    commutator = any(H.comm(a, b) == z for a in range(nH) for b in range(nH))
    check("%s: %d blocked pairs = |K|^2 f/2, none iff k(H)=2k(K) iff z is not a commutator; k(K)=%d"
          % (name, blocked, K.k),
          (2 * blocked, blocked == 0, H.k == 2 * K.k, len(P.points) == nH ** 2),
          (nK ** 2 * (2 * K.k - H.k), not commutator, not commutator, K.k == 4))
    return (len(P.points), len(lifts), blocked, signed[0]) + projective[1:] + signed[1:], fibres


# --------------------------------------------------------------------------
# Closed formulas in terms of rotation axes
# --------------------------------------------------------------------------

def axes_of(H, z):
    """classes of axes (order m, reversible) of H/{1,z} for H in SU(2), read off centralizers"""
    circles, out = {}, []
    for h in range(H.n):
        if h not in (0, z):
            circles[frozenset(H.centralizer(h))] = h
    todo = set(circles)
    while todo:
        T = todo.pop()
        orbit = {frozenset(H.conj(g, a) for a in T) for g in range(H.n)}
        todo -= orbit
        c = next(a for a in T if H.order(a) == len(T))
        out.append((len(T) // 2, any(H.conj(g, c) == H.inv[c] for g in range(H.n))))
    return sorted(out)


def axis_formulas(order, axes):
    def r(m):
        return 1 if m % 2 else 2
    kK = 1 + sum(m // 2 if rev else m - 1 for m, rev in axes)
    rK = 1 + sum(m // 2 if rev else (m + 1) % 2 for m, rev in axes)
    kH = 2 + sum((m - 1) * (1 if rev else 2) for m, rev in axes)
    f = sum(rev and m % 2 == 0 for m, rev in axes)
    assert f == 2 * kK - kH
    pe = kK + sum(m * (m - 1) if not rev else m * (m - 1) // 2 if m % 2 else (m * m - m + 6) // 2
                  for m, rev in axes)
    pf = kK + rK + sum((m - 1) * (m + r(m)) if not rev else (m * m - 1) // 2 if m % 2
                       else (m * m + 2 * m + 8) // 2 for m, rev in axes)
    se = 4 * kK + 2 * sum(m * (m - 1) * (1 if rev else 2) for m, rev in axes)
    sf = 2 * (kK + rK) + sum((m - 1) * (m + r(m)) * (1 if rev else 2) for m, rev in axes)
    assert pf % 2 == 0
    return (order ** 2 * kK, order ** 2 * kH // 2, order ** 2 * f // 2, 2 * order ** 2 * kH,
            pe, pf // 2, se, sf)


def table_row(kind, n):
    if kind == "cyclic":
        r = 1 if n % 2 else 2
        return (n ** 3, n ** 3, 0, 4 * n ** 3, n * n, n * (n + r) // 2, 4 * n * n, 2 * n * (n + r))
    if n % 2:
        return (2 * n * n * (n + 3), 2 * n * n * (n + 3), 0, 8 * n * n * (n + 3), (n * n + 7) // 2,
                (n * n + 2 * n + 13) // 4, 2 * (n * n + 7), n * n + 2 * n + 13)
    return (2 * n * n * (n + 6), 2 * n * n * (n + 3), 6 * n * n, 8 * n * n * (n + 3), (n * n + 28) // 2,
            (n * n + 4 * n + 52) // 4, 2 * (n * n + 10), n * n + 3 * n + 18)


POLYHEDRAL = {"2T": (576, 504, 72, 2016, 14, 11, 44, 32),
              "2O": (2880, 2304, 576, 9216, 21, 19, 60, 50),
              "2I": (18000, 16200, 1800, 64800, 22, 17, 76, 56)}


def involution(H):
    inv = [a for a in range(1, H.n) if H.M[a][a] == 0]
    assert len(inv) == 1
    return inv[0]


def contains_q8(H):
    four = [a for a in range(H.n) if H.order(a) == 4]
    return any(H.M[a][b] != H.M[b][a] and len(H.closure([a, b])) == 8 for a in four for b in four)


def check_su2():
    check("orders of 2T, 2O, 2I built from quaternions", (T24.n, O48.n, I120.n), (24, 48, 120))
    groups = [(T24, POLYHEDRAL["2T"])]
    groups += [(cyclic(2 * n), table_row("cyclic", n)) for n in range(1, 8)]
    groups += [(dicyclic(n), table_row("dicyclic", n)) for n in range(2, 10)]
    groups += [(O48, POLYHEDRAL["2O"]), (I120, POLYHEDRAL["2I"])]
    for H, row in groups:
        z = involution(H)
        got, fibres = study(H, [0, z])
        axes = axes_of(H, z)
        text = " ".join("%d%s" % (m, "r" if rev else "n") for m, rev in axes) or "none"
        check("%s in SU(2), axes %s: enumeration = table row %s = rotation-axis formulas; blocked iff Q8 in H"
              % (H.name, text, row), (got, axis_formulas(H.n // 2, axes), got[2] > 0), (row, row, contains_q8(H)))
        if H is T24:
            check("2T: fibres (2,2,10) and (2,2,7)", (fibres["even"], fibres["full"]),
                  ((2, 2, 10), (2, 2, 7)))
        if H.name == "Dic4":
            check("Dic4: full classes with fibre 0 and fibre 2 are 6 and 7", fibres["full"][:2], (6, 7))
    good = all(axis_formulas(n, [(n, False)]) == table_row("cyclic", n) and
               axis_formulas(2 * n, [(n, True), (2, False)] if n % 2 else [(n, True), (2, True), (2, True)])
               == table_row("dicyclic", n) for n in range(2, 200))
    check("closed table rows = rotation-axis formulas for C_2n and Dic_n, 2<=n<200", good, True)
    bad = []
    for n in range(10, 31):
        for H, kind in ((cyclic(2 * n), "cyclic"), (dicyclic(n), "dicyclic")):
            z = involution(H)
            K, _ = H.quotient([0, z])
            row = table_row(kind, n)
            got = (K.n ** 2 * K.k, K.n ** 2 * H.k // 2) + projective_formula(K) + signed_formula(H, [0, z])
            if got != row[:2] + row[4:]:
                bad.append(H.name)
    check("table rows = classes and centralizers for C_2n and Dic_n, 10<=n<=30", bad, [])


def check_other_central():
    C2 = cyclic(2)
    Q8 = dicyclic(2)
    for H in (dihedral(4), dihedral(6), twisted("SD16", 8, 3, 0), twisted("M16", 8, 5, 0),
              direct(cyclic(4), C2), direct(Q8, C2), direct(dihedral(4), C2), direct(dihedral(5), C2)):
        for i, z in enumerate(t for t in H.center if t and H.M[t][t] == 0):
            G = Group(H.name + " (z no. %d)" % (i + 1), H.M, H.gens)
            study(G, [0, z])
    cases = []
    for H in (dihedral(4), heisenberg(3), twisted("M16", 8, 5, 0), direct(Q8, C2), direct(dicyclic(3), cyclic(3)),
              direct(Q8, cyclic(4))):
        cases.append((H, H.center if H.name != "D4" else [0]))
    for n, step in ((8, 2), (8, 1), (9, 3), (12, 2)):
        H = cyclic(n)
        cases.append((H, sorted(H.closure([H.pos[step]]))))
    QC = direct(Q8, cyclic(4))
    d = next(c for c in QC.center if QC.M[c][c] == 0 and c and c not in
             (QC.pos[(involution(Q8), 0)], QC.pos[(0, 2)]))
    PC, _ = QC.quotient([0, d])
    PC.name = "Q8oC4"
    cases.append((PC, PC.center))
    for H, Z in cases:
        study(H, [0] + [t for t in Z if t])
    M16 = twisted("M16", 8, 5, 0)
    K, _ = M16.quotient(M16.center)
    check("M16 with |Z|=4: k(K)=4 but 64 projective pairs and |G_Z|=128",
          (len(M16.center), K.k, len(Pairs(K, [0]).points), 2 * M16.n ** 2 // 4), (4, 4, 64, 128))


# --------------------------------------------------------------------------
# Alternating forms on Z^3
# --------------------------------------------------------------------------

def check_forms():
    for H in (T24, O48, I120, dicyclic(4), dihedral(4)):
        z = next(t for t in H.center if t and H.M[t][t] == 0)
        K, pr = H.quotient([0, z])
        lift = [pr.index(i) for i in range(K.n)]
        form = [[H.comm(lift[a], lift[b]) == z if K.M[a][b] == K.M[b][a] else None for b in range(K.n)]
                for a in range(K.n)]
        cent = [set(K.centralizer(a)) for a in range(K.n)]
        count = Counter((form[p][q], form[p][g], form[q][g]) for p in range(K.n) for q in cent[p]
                        for g in cent[p] & cent[q])
        nonzero = [count[f] for f in itertools.product((False, True), repeat=3) if any(f)]
        check("%s: each of the 7 nonzero commutator forms comes from %d commuting triples of K"
              % (H.name, nonzero[0]), nonzero, [nonzero[0]] * 7)


# --------------------------------------------------------------------------
# All closed nonorientable surfaces N_k
# --------------------------------------------------------------------------

def degree_list(count, squares, order):
    """the multiset of `count` divisors of `order` whose squares sum to `squares`, if unique"""
    divisors = [d for d in range(1, order + 1) if order % d == 0 and d * d <= squares]
    found = [c for c in itertools.combinations_with_replacement(divisors, count)
             if sum(d * d for d in c) == squares]
    assert len(found) == 1, found
    return found[0]


def check_surfaces():
    for H, kmax in ((T24, 3), (dicyclic(2), 4), (dicyclic(3), 3), (dihedral(4), 4),
                    (twisted("SD16", 8, 3, 0), 3), (heisenberg(3), 3)):
        Z = [0] + [t for t in H.center if t]
        zz, n = len(Z), H.n
        K, _ = H.quotient(Z)
        # irreducible characters with trivial and with one nontrivial central character (|Z| prime)
        f = fixed_classes(H, Z[1])
        k0, k1 = Fraction(H.k + (zz - 1) * f, zz), Fraction(H.k - f, zz)
        trivial = degree_list(int(k0), n // zz, n)
        other = degree_list(int(k1), n // zz, n)
        step = Counter((H.M[x][y], H.M[y][x]) for x in range(n) for y in range(n))
        stepK = Counter((K.M[x][y], K.M[y][x]) for x in range(K.n) for y in range(K.n))
        cur, curK, bad, line = Counter({(0, 0): 1}), Counter({(0, 0): 1}), [], []
        for k in range(1, kmax + 1):
            for G, table in ((H, 0), (K, 1)):
                old, new = (cur, curK)[table], Counter()
                for (a, b), m in old.items():
                    for (c, d), w in (step, stepK)[table].items():
                        new[(G.M[a][c], G.M[b][d])] += m * w
                if table:
                    curK = new
                else:
                    cur = new
            s0 = sum(Fraction(d) ** (4 - 2 * k) for d in trivial)
            s1 = sum(Fraction(d) ** (4 - 2 * k) for d in other)
            counts = {}
            for p in Z:
                for q in Z:
                    want = n ** (2 * k - 2) * (s0 + s1 * (zz - 1 if p == q else -1))
                    if cur[(p, q)] != want:
                        bad.append((k, p, q))
                    t = H.M[p][H.inv[q]]
                    counts[t] = counts.get(t, 0) + Fraction(cur[(p, q)], zz ** (2 * k))
            if sum(counts.values()) != curK[(0, 0)]:
                bad.append(("total", k))
            line.append("%d=%d+%d" % (curK[(0, 0)], counts[0], curK[(0, 0)] - counts[0]))
        check("%s, |Z|=%d, N_k for k=1..%d: character formula; total=liftable+blocked: %s"
              % (H.name, zz, kmax, ", ".join(line)), bad, [])
    # lifts, one homomorphism at a time
    for H, kmax in ((cyclic(4), 3), (dicyclic(2), 3), (dihedral(4), 2), (dicyclic(3), 2), (T24, 2),
                    (heisenberg(3), 2)):
        Z = [0] + [t for t in H.center if t] if H.name != "C4" else [0, 2]
        zz, bad, homs = len(Z), 0, 0
        K, pr = H.quotient(Z)
        lift = [pr.index(i) for i in range(K.n)]
        for k in range(1, kmax + 1):
            for w in itertools.product(range(K.n), repeat=2 * k):
                p = q = 0
                for i in range(k):
                    p, q = K.M[p][K.M[w[2 * i]][w[2 * i + 1]]], K.M[q][K.M[w[2 * i + 1]][w[2 * i]]]
                if p or q:
                    continue
                homs += 1
                p = q = 0
                for i in range(k):
                    x, y = lift[w[2 * i]], lift[w[2 * i + 1]]
                    p, q = H.M[p][H.M[x][y]], H.M[q][H.M[y][x]]
                tau = H.M[p][H.inv[q]]
                wreath = quotient_lifts = 0
                for ts in itertools.product(Z, repeat=2 * k):
                    s = 0
                    for t in ts:
                        s = H.M[s][t]
                    wreath += H.M[s][p] == 0 and H.M[s][q] == 0
                    quotient_lifts += H.M[s][p] == H.M[s][q]
                want = (zz ** (2 * k - 1), zz ** (2 * k)) if tau == 0 else (0, 0)
                bad += (wreath, quotient_lifts) != want
        check("%s, N_k for k<=%d: all %d homomorphisms lift to H wr C2 and to G_Z iff tau=1, in |Z|^k ways to G_Z"
              % (H.name, kmax, homs), bad, 0)


# --------------------------------------------------------------------------
# The Shapiro bijection by exhaustive enumeration
# --------------------------------------------------------------------------

def inverse_perm(s):
    out = [0] * len(s)
    for i, v in enumerate(s):
        out[v] = i
    return tuple(out)


class Shapiro:
    """All homomorphisms pi -> K wr Sym(X) over theta, from generators and relators of pi."""

    def __init__(self, K, gens, relators):
        self.K, self.gens, d, r = K, gens, len(gens[0]), len(gens)
        self.d, self.ginv = d, [inverse_perm(g) for g in gens]
        tr, queue = {0: []}, [0]
        for x in queue:
            for g in range(r):
                for e, y in ((1, gens[g][x]), (-1, self.ginv[g][x])):
                    if y not in tr:
                        tr[y] = [(g, e)] + tr[x]
                        queue.append(y)
        self.tr = tr
        self.schreier = [self.invert(tr[gens[g][x]]) + [(g, 1)] + tr[x] for x in range(d) for g in range(r)]
        self.sols = []
        for flat in itertools.product(range(K.n), repeat=d * r):
            F = tuple(flat[d * g:d * g + d] for g in range(r))
            if all(self.cocycle(F, w, x) == 0 for w in relators for x in range(d)):
                self.sols.append(F)
        self.rho = {F: tuple(self.cocycle(F, w, 0) for w in self.schreier) for F in self.sols}

    @staticmethod
    def invert(w):
        return [(g, -e) for g, e in reversed(w)]

    def cocycle(self, F, word, x):
        """c(word, x), the first letter of the word acting last"""
        M, inv, val = self.K.M, self.K.inv, 0
        for g, e in reversed(word):
            if e == 1:
                y = self.gens[g][x]
                val = M[F[g][y]][val]
            else:
                y = self.ginv[g][x]
                val = M[inv[F[g][x]]][val]
            x = y
        return val

    def canonical(self, t):
        return min(tuple(self.K.conj(g, v) for v in t) for g in range(self.K.n))

    def moves(self):
        K = self.K

        def f(F, x, a):                                      # conjugation by a in the factor x
            out = []
            for g, row in enumerate(F):
                row, y = list(row), self.gens[g][x]
                row[x] = K.M[a][row[x]]
                row[y] = K.M[row[y]][K.inv[a]]
                out.append(tuple(row))
            return tuple(out)
        return [lambda F, x=x, a=a: f(F, x, a) for x in range(self.d) for a in K.gens]

    def symmetries(self, Gamma):
        """moves F -> (1,s) F (1,s)^-1 for s in Gamma commuting with theta"""
        good = [s for s in Gamma if all(s[g[x]] == g[s[x]] for g in self.gens for x in range(self.d))]
        return good, [lambda F, si=inverse_perm(s): tuple(tuple(row[si[x]] for x in range(self.d)) for row in F)
                      for s in good]


def shapiro_check(name, K, gens, relators, expected, deck=None):
    A = Shapiro(K, gens, relators)
    d = A.d
    homS = set(A.rho.values())
    classes = {A.canonical(t) for t in homS}
    orb = orbits(A.sols, A.moves())
    sizes = Counter(orb.values())
    joint = {(orb[F], A.canonical(A.rho[F])) for F in A.sols}
    good = set(Counter(A.rho.values()).values()) == {K.n ** (d - 1)}
    good &= len(joint) == len(sizes) == len(classes)
    for F in A.sols:                                         # stabilizer in K^X = centralizer of rho(S)
        C = sum(all(K.M[g][v] == K.M[v][g] for v in A.rho[F]) for g in range(K.n))
        good &= sizes[orb[F]] * C == K.n ** d
    sym, act = A.symmetries(list(itertools.permutations(range(d))))
    for s, f in zip(sym, act):                               # [rho] -> [rho o conjugation by n^-1]
        n = A.tr[inverse_perm(s)[0]]
        words = [A.invert(n) + w + n for w in A.schreier]
        good &= all(A.canonical(A.rho[f(F)]) == A.canonical(tuple(A.cocycle(F, w, 0) for w in words))
                    for F in A.sols)
    got = [len(A.sols), len(homS), len(classes), len(sym), number(orbits(A.sols, A.moves() + act))]
    if deck:
        zd, actd = A.symmetries(deck)
        got += [len(zd), number(orbits(A.sols, A.moves() + actd))]
    check("Shapiro, %s: homs, |Hom(S,K)|, K^X-classes, |C(theta)|, full classes%s = %s"
          % (name, ", |Z(D)|, classes under K wr D" if deck else "", expected), (good, tuple(got)), (True, expected))


def check_shapiro():
    S3, C2, C3, Q8 = dihedral(3), cyclic(2), cyclic(3), dicyclic(2)
    klein = [[(0, 1), (1, 1), (0, -1), (1, 1)]]
    two = [(1, 0), (0, 1)]
    points3 = [(0, 2, 1), (1, 2, 0)]
    s3rel = [[(0, 1)] * 2, [(1, 1)] * 3, [(0, 1), (1, 1)] * 2]
    shapiro_check("Klein group, S=Z^2, K=S3", S3, two, klein, (108, 18, 8, 2, 7))
    shapiro_check("Klein group, S=Z^2, K=Q8", Q8, two, klein, (320, 40, 22, 2, 19))
    shapiro_check("Klein group, S of index 3 not normal, K=S3", S3, points3, klein, (648, 18, 6, 1, 6))
    shapiro_check("S3 on 3 points, S=C2 not normal, K=S3", S3, points3, s3rel, (144, 4, 2, 1, 2))
    shapiro_check("D4 on 4 points, S=C2 not normal, K=C2", C2, [(1, 2, 3, 0), (0, 3, 2, 1)],
                  [[(0, 1)] * 4, [(1, 1)] * 2, [(0, 1), (1, 1)] * 2], (16, 2, 2, 2, 2))
    shapiro_check("A4 on 4 points, S=C3 not normal, K=C3", C3, [(1, 2, 0, 3), (1, 0, 3, 2)],
                  [[(0, 1)] * 3, [(1, 1)] * 2, [(0, 1), (1, 1)] * 3], (81, 3, 3, 1, 3))
    left = [tuple(S3.M[g][x] for x in range(6)) for g in range(6)]
    gens = [left[g] for g in S3.gens]
    shapiro_check("free group on two letters, D=S3, K=C2", C2, gens, [], (4096, 128, 128, 6, 32, 1, 128),
                  deck=left)
    a, b = next((a, b) for a in range(6) for b in range(6) if S3.order(a) == 2 and S3.order(b) == 3)
    shapiro_check("S4 with S=V4, D=S3, K=C2", C2, [left[a], left[b]],
                  [[(0, 1)] * 2, [(1, 1)] * 3, [(0, 1), (1, 1)] * 4], (128, 4, 4, 6, 2, 1, 4), deck=left)
    # lifting along H -> K = H/Z
    for name, H, gens, rel in (("Klein group, Q8 -> V4", Q8, two, klein),
                               ("Klein group, D4 -> V4", dihedral(4), two, klein),
                               ("S3 on 3 points, C4 -> C2", cyclic(4), points3, s3rel)):
        z = next(t for t in H.center if t and H.M[t][t] == 0)
        K, pr = H.quotient([0, z])
        up, down = Shapiro(H, gens, rel), Shapiro(K, gens, rel)
        lifted = {tuple(tuple(pr[v] for v in row) for row in F) for F in up.sols}
        rho = {tuple(pr[v] for v in t) for t in up.rho.values()}
        check("Shapiro, %s: phi lifts iff rho_phi lifts (%d of %d lift)" % (name, len(lifted), len(down.sols)),
              lifted, {F for F in down.sols if down.rho[F] in rho})


# --------------------------------------------------------------------------
# Groups with four conjugacy classes
# --------------------------------------------------------------------------

def check_four_classes():
    four = [cyclic(4), direct(cyclic(2), cyclic(2)), dihedral(5), alternating4()]
    check("C4, V4, D5 and A4 have four classes", [G.k for G in four], [4] * 4)
    found = {(a, b, c, d) for d in (3, 4) for c in range(d, 13) for b in range(c, 13) for a in range(b, 200)
             if Fraction(1, a) + Fraction(1, b) + Fraction(1, c) + Fraction(1, d) == 1}
    check("class equations of length 4 with all centralizers of order >=3", sorted(found),
          [(4, 4, 4, 4), (6, 4, 4, 3), (6, 6, 3, 3), (12, 4, 3, 3)])
    check("k(D_m)=(m+3)/2 for odd 3<=m<=41", [dihedral(m).k for m in range(3, 42, 2)],
          [(m + 3) // 2 for m in range(3, 42, 2)])


def main():
    check_su2()
    check_other_central()
    check_forms()
    check_surfaces()
    check_shapiro()
    check_four_classes()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
