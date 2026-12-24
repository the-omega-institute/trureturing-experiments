#!/usr/bin/env python3
"""Finite checks for the note equivariant-fountains-over-finite-fields.md.

Section 39.18.1 of "Geometric Intuition for Quantum Computing" defines a
reversible map F_4096 on pairs of 6-bit words, eq. (39.18.2).  The note
identifies it with a fountain Phi_A on F_4^3 x F_4^3, classifies the fountains
that commute with a group of symmetries, and proves that no fountain with three
beats inside and three outside on every fibre commutes with the cyclic exchange
of the three axes.  This program recomputes the finite statements of the note
and tests the general theorems on small fields.

Sections
  A  the field F_4 in the book's offset encoding and the book's maps
  B  eq. (39.18.2) literally, the step function of the section's interactive page, Phi_A
  C  Theorem 1: crossing sets, cycles, counts
  D  Lemma 2 and Theorem 3 for linear and non-linear symmetry groups
  E  Theorem 4, Corollaries 5 and 6: the gcd law for linear groups
  F  Theorem 7: the cyclic axis exchange on F_4^3, all 2^23 invariant sets
  G  Proposition 8: reversal by the Klein flip
  H  Proposition 9: an explicit fountain that commutes with all axis permutations

Only the Python standard library is used.  No files are read, random choices
use fixed seeds, all arithmetic is exact.  One line is printed per check, the
last line gives the totals, and the exit status is 1 if a check fails.
"""

import itertools
import math
import random
import sys
from collections import Counter

CHECKS = 0
FAILURES = 0


def check(claim, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + claim)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (claim, got, expected))


def check_all(claim, mismatches, cases):
    """mismatches: list of (case, got, expected); passes when it is empty."""
    global CHECKS, FAILURES
    CHECKS += 1
    if not mismatches:
        print("ok   %s (%d cases)" % (claim, cases))
    else:
        FAILURES += 1
        case, got, exp = mismatches[0]
        print("FAIL %s: got %r, expected %r, case %s (%d of %d cases wrong)"
              % (claim, got, exp, case, len(mismatches), cases))


# ---------------------------------------------------------------- fields

class Field:
    """F_q with q = p^k, element a <-> polynomial sum_i digit_i(a) x^i
    (digits in base p) modulo a monic polynomial of degree k."""

    def __init__(self, p, k, modulus):
        q = p ** k
        self.p, self.k, self.q = p, k, q

        def poly(a):
            return [(a // p ** i) % p for i in range(k)]

        def num(c):
            return sum((c[i] % p) * p ** i for i in range(k))

        self.add = [[num([x + y for x, y in zip(poly(a), poly(b))])
                     for b in range(q)] for a in range(q)]
        mul = [[0] * q for _ in range(q)]
        for a in range(q):
            pa = poly(a)
            for b in range(q):
                pb = poly(b)
                pr = [0] * (2 * k - 1)
                for i in range(k):
                    for j in range(k):
                        pr[i + j] += pa[i] * pb[j]
                for d in range(2 * k - 2, k - 1, -1):
                    c = pr[d] % p
                    if c:
                        for i in range(k + 1):
                            pr[d - k + i] -= c * modulus[i]
                mul[a][b] = num(pr[:k])
        self.mul = mul
        self.inv = [0] * q
        for a in range(1, q):
            self.inv[a] = next(b for b in range(1, q) if mul[a][b] == 1)
        self.gen = next(g for g in range(1, q) if self.order(g) == q - 1)

    def order(self, a):
        x, n = a, 1
        while x != 1:
            x = self.mul[x][a]
            n += 1
            if n > self.q:
                return 0
        return n

    def axioms_hold(self):
        q, ad, mu = self.q, self.add, self.mul
        els = range(q)
        for a in els:
            if sorted(mu[a][b] for b in range(1, q)) != (list(range(1, q)) if a else [0] * (q - 1)):
                return False
            for b in els:
                if ad[a][b] != ad[b][a] or mu[a][b] != mu[b][a]:
                    return False
                for c in els:
                    if ad[ad[a][b]][c] != ad[a][ad[b][c]]:
                        return False
                    if mu[mu[a][b]][c] != mu[a][mu[b][c]]:
                        return False
                    if mu[a][ad[b][c]] != ad[mu[a][b]][mu[a][c]]:
                        return False
        return True


FIELD_DATA = {
    2: (2, 1, [0, 1]), 3: (3, 1, [0, 1]), 5: (5, 1, [0, 1]), 7: (7, 1, [0, 1]),
    11: (11, 1, [0, 1]), 13: (13, 1, [0, 1]),
    4: (2, 2, [1, 1, 1]), 8: (2, 3, [1, 1, 0, 1]), 16: (2, 4, [1, 1, 0, 0, 1]),
    9: (3, 2, [1, 0, 1]), 25: (5, 2, [2, 0, 1]), 27: (3, 3, [1, 2, 0, 1]),
}
FIELDS = {q: Field(*d) for q, d in FIELD_DATA.items()}


class Space:
    """V = F_q^n; vector v <-> integer sum_i v_i q^i."""

    def __init__(self, F, n):
        q = F.q
        self.F, self.n, self.q = F, n, q
        self.size = q ** n
        self.coords = [tuple((v // q ** i) % q for i in range(n)) for v in range(self.size)]
        self.smul = [[self.vec(tuple(F.mul[c][a] for a in self.coords[v]))
                      for v in range(self.size)] for c in range(q)]
        self.gamma = F.gen
        self.fib = [0] * self.size
        for v in range(1, self.size):
            self.fib[v] = min(self.smul[c][v] for c in range(1, q))
        self.fibres = {}
        for v in range(1, self.size):
            self.fibres.setdefault(self.fib[v], []).append(v)
        self.nfib = len(self.fibres)
        self.nonzero = list(range(1, self.size))

    def vec(self, c):
        q = self.q
        return sum(a * q ** i for i, a in enumerate(c))

    def image(self, M):
        """Image list of the linear map with matrix M (rows), (Mv)_i = sum_j M_ij v_j."""
        F, n = self.F, self.n
        out = []
        for c in self.coords:
            w = []
            for i in range(n):
                s = 0
                for j in range(n):
                    s = F.add[s][F.mul[M[i][j]][c[j]]]
                w.append(s)
            out.append(self.vec(tuple(w)))
        return out


def mat_mul(F, X, Y):
    n = len(X)
    out = []
    for i in range(n):
        row = []
        for j in range(n):
            s = 0
            for k in range(n):
                s = F.add[s][F.mul[X[i][k]][Y[k][j]]]
            row.append(s)
        out.append(tuple(row))
    return tuple(out)


def identity(n):
    return tuple(tuple(1 if i == j else 0 for j in range(n)) for i in range(n))


def group_elements(F, gens, cap):
    """All products of the generators (a finite group), or None if more than cap."""
    n = len(gens[0])
    seen = {identity(n)}
    frontier = [identity(n)]
    while frontier:
        new = []
        for X in frontier:
            for g in gens:
                Y = mat_mul(F, g, X)
                if Y not in seen:
                    seen.add(Y)
                    new.append(Y)
                    if len(seen) > cap:
                        return None
        frontier = new
    return list(seen)


def perm_matrix(sigma):
    """(P v)_i = v_{sigma(i)}."""
    n = len(sigma)
    return tuple(tuple(1 if j == sigma[i] else 0 for j in range(n)) for i in range(n))


def is_prime(m):
    return m >= 2 and all(m % d for d in range(2, int(m ** 0.5) + 1))


def rad(m):
    return math.prod(p for p in range(2, m + 1) if m % p == 0 and is_prime(p))


# ---------------------------------------------------------------- fountains

def phi(S, A, a, b):
    """Phi_A on the state (a, b) = (outer, inner)."""
    sm = S.smul[S.gamma]
    if a == 0 and b == 0:
        return 0, 0
    if a and b:
        return sm[a], sm[b]
    if a == 0:
        return (sm[b], 0) if b in A else (0, sm[b])
    return (0, sm[a]) if a in A else (sm[a], 0)


def phi_perm(S, A):
    N = S.size
    out = [0] * (N * N)
    for a in range(N):
        for b in range(N):
            x, y = phi(S, A, a, b)
            out[a * N + b] = x * N + y
    return out


def cycle_lengths(perm, states=None):
    seen = set()
    out = []
    for s in (range(len(perm)) if states is None else states):
        if s in seen:
            continue
        t, L = s, 0
        while t not in seen:
            seen.add(t)
            t = perm[t]
            L += 1
        out.append(L)
    return out


def orbits_under(gen_imgs, elements, size):
    """Orbits of the group generated by permutations (image lists)."""
    vid = [-1] * size
    orbs = []
    for v in elements:
        if vid[v] >= 0:
            continue
        k = len(orbs)
        orb = [v]
        vid[v] = k
        i = 0
        while i < len(orb):
            x = orb[i]
            i += 1
            for g in gen_imgs:
                y = g[x]
                if vid[y] < 0:
                    vid[y] = k
                    orb.append(y)
        orbs.append(orb)
    return orbs, vid


# ---------------------------------------------------------------- A. F_4 and the book's maps

F4 = FIELDS[4]
S4 = Space(F4, 3)


def qdig(w):
    return [w & 3, (w >> 2) & 3, w >> 4]          # (q_x, q_y, q_z)


def pack(d):
    return d[0] + 4 * d[1] + 16 * d[2]


def vec_of_word(w):
    """Offsets delta_i = q_i xor 2, as a vector of F_4^3 (index delta_x + 4 delta_y + 16 delta_z)."""
    return w ^ 42


def word_of_vec(v):
    return v ^ 42


ROT_DELTA = [0, 2, 3, 1]                           # the book: delta 0->0, 1->2, 2->3, 3->1


def R_text(w):
    return pack([ROT_DELTA[q ^ 2] ^ 2 for q in qdig(w)])


def R_viz(w):                                      # rotOmega42 of the section's interactive page
    return pack([[1, 3, 2, 0][q] for q in qdig(w)])


def flip_viz(w):                                   # kleinFlip64 of the section's interactive page (flip4)
    return pack([[3, 1, 2, 0][q] for q in qdig(w)])


def C_text(w):
    qx, qy, qz = qdig(w)
    return pack([qz, qx, qy])                      # (q_x,q_y,q_z) -> (q_z,q_x,q_y)


def ell42(w):
    qx, qy, qz = qdig(w)
    for d in (qz ^ 2, qy ^ 2, qx ^ 2):
        if d:
            return d
    return 0


def section_A():
    check("all twelve tables F_2,...,F_27 satisfy the field axioms",
          [q for q, F in FIELDS.items() if not F.axioms_hold()], [])
    check("F_4 in the offset encoding: addition is XOR of digits",
          all(F4.add[a][b] == a ^ b for a in range(4) for b in range(4)), True)
    check("F_4: omega = 2, omega^2 = 3 = omega + 1, and omega generates F_4^*",
          (F4.mul[2][2], F4.add[2][1], F4.gen), (3, 3, 2))
    check("the book's rotation of offsets 0->0, 1->2, 2->3, 3->1 is multiplication by omega",
          ROT_DELTA, [F4.mul[2][d] for d in range(4)])
    check("on all 64 words the rotation of the text equals the rotation rotOmega42 of the section's interactive page",
          [R_text(w) for w in range(64)], [R_viz(w) for w in range(64)])
    check("R_omega on words is multiplication by omega on offset vectors",
          [vec_of_word(R_text(w)) for w in range(64)],
          [S4.smul[2][vec_of_word(w)] for w in range(64)])
    check("the Klein flip flip4 (digits 0<->3) is x -> omega x^2 on each offset",
          [flip_viz(w) ^ 42 for w in range(64)],
          [S4.vec(tuple(F4.mul[2][F4.mul[a][a]] for a in S4.coords[w ^ 42])) for w in range(64)])
    check("C_XYZ on words is the coordinate permutation (u_x,u_y,u_z) -> (u_z,u_x,u_y) of offset vectors",
          [S4.coords[vec_of_word(C_text(w))] for w in range(64)],
          [(c[2], c[0], c[1]) for c in (S4.coords[vec_of_word(w)] for w in range(64))])
    check("the word 42 is the zero vector; Fix(R_omega) = {42}, Fix(C_XYZ) = {0, 21, 42, 63}",
          (vec_of_word(42), [w for w in range(64) if R_text(w) == w],
           [w for w in range(64) if C_text(w) == w]), (0, [42], [0, 21, 42, 63]))


# ---------------------------------------------------------------- B. the book's fountain

def F_text(h):
    """Eq. (39.18.2) as printed; h = 64 w_out + w_in."""
    wo, wi = divmod(h, 64)
    if wo == 42 and wi == 42:
        return h
    if wo != 42 and wi != 42:
        return 64 * R_text(wo) + R_text(wi)
    if wo == 42:
        u = wi
        return 64 * R_text(u) + 42 if ell42(u) == 3 else 64 * 42 + R_text(u)
    u = wo
    return 64 * 42 + R_text(u) if ell42(u) == 3 else 64 * R_text(u) + 42


def F_viz(h):
    """fountainStepPair of the section's interactive page."""
    outer, inner = h >> 6, h & 63

    def lead(w):
        x, y, z = qdig(w ^ 42)
        return z or y or x
    nxt = [R_viz(outer), R_viz(inner)]
    active = inner if outer == 42 else (outer if inner == 42 else 42)
    if lead(active) == 3:
        nxt.reverse()
    return 64 * nxt[0] + nxt[1]


def first_value_set(c):
    """A_c: nonzero vectors whose first nonzero coordinate in the order z, y, x is c."""
    out = set()
    for v in S4.nonzero:
        x, y, z = S4.coords[v]
        if (z or y or x) == c:
            out.add(v)
    return frozenset(out)


A_PAGE = first_value_set(3)                         # first nonzero offset omega^2


def page_perm(A):
    """Phi_A on the 4096 states h = 64 w_out + w_in."""
    out = [0] * 4096
    for h in range(4096):
        wo, wi = divmod(h, 64)
        a, b = phi(S4, A, vec_of_word(wo), vec_of_word(wi))
        out[h] = 64 * word_of_vec(a) + word_of_vec(b)
    return out


def section_B():
    P = [F_text(h) for h in range(4096)]
    check("eq. (39.18.2) is a bijection of the 4096 states", sorted(P), list(range(4096)))
    check("census: 1 fixed state, 21 cycles of length 6, 1323 cycles of length 3",
          sorted(Counter(cycle_lengths(P)).items()), [(1, 1), (3, 1323), (6, 21)])
    p6 = list(range(4096))
    for _ in range(6):
        p6 = [P[x] for x in p6]
    check("F_4096^6 = id and (42,42) = 2730 is fixed", (p6 == list(range(4096)), P[2730]), (True, 2730))
    trajectories = ([2731, 2728, 2729, 2794, 2602, 2666, 2731],
                    [2746, 2698, 2714, 3754, 682, 1706, 2746])
    check("the printed +X and +Z trajectories",
          [[P[s] for s in t[:-1]] for t in trajectories], [t[1:] for t in trajectories])
    check("eq. (39.18.2) equals the step function fountainStepPair of the section's interactive page on all 4096 states",
          P, [F_viz(h) for h in range(4096)])
    check("eq. (39.18.2) equals Phi_A for A = {first nonzero offset in the order z,y,x is omega^2}",
          P, page_perm(A_PAGE))
    check("this A is {w : ell42(w) = 3} and has 21 elements",
          (sorted(word_of_vec(v) for v in A_PAGE), len(A_PAGE)),
          (sorted(w for w in range(64) if w != 42 and ell42(w) == 3), 21))
    check("this A meets each of the 21 fibres exactly once (single-crossing)",
          (S4.nfib, sorted(Counter(sum(1 for v in f if v in A_PAGE) for f in S4.fibres.values()).items())),
          (21, [(1, 21)]))
    check("ray heads {w : ell42(w) = 1} = {43, ..., 63}",
          sorted(w for w in range(64) if w != 42 and ell42(w) == 1), list(range(43, 64)))
    check("A_c = c A_1 for c = 1, omega, omega^2",
          [first_value_set(c) for c in (1, 2, 3)],
          [frozenset(S4.smul[c][v] for v in first_value_set(1)) for c in (1, 2, 3)])


# ---------------------------------------------------------------- C. Theorem 1

def section_C(rng):
    # (a) bijectivity criterion over all maps with (F0)-(F2)
    total_maps = 0
    bad = []
    count_bad = []
    for q, n in ((2, 1), (3, 1), (2, 2), (4, 1), (5, 1), (7, 1), (2, 3), (3, 2)):
        S = Space(FIELDS[q], n)
        N = S.size
        sm = S.smul[S.gamma]
        nz = S.nonzero
        doubles = {sm[a] * N + sm[b] for a in nz for b in nz} | {0}
        bij_count = 0
        for ain in range(1 << len(nz)):
            for aout in range(1 << len(nz)):
                imgs = set()
                for i, u in enumerate(nz):
                    gu = sm[u]
                    imgs.add(gu * N if ain >> i & 1 else gu)           # image of (0,u)
                    imgs.add(gu if aout >> i & 1 else gu * N)           # image of (u,0)
                bij = (len(imgs) == 2 * len(nz) and not (imgs & doubles)
                       and len(doubles) == (N - 1) ** 2 + 1)
                if bij != (ain == aout):
                    bad.append(((q, n, ain, aout), bij, ain == aout))
                bij_count += bij
                total_maps += 1
        if bij_count != 2 ** (N - 1):
            count_bad.append(((q, n), bij_count, 2 ** (N - 1)))
    check_all("Theorem 1(a): a map with (F0)-(F2) is bijective iff A_in = A_out, every such map on "
              "F_2^1, F_3^1, F_2^2, F_4^1, F_5^1, F_7^1, F_2^3, F_3^2", bad, total_maps)
    check_all("Theorem 1(a): there are exactly 2^(q^n-1) fountains on each of these spaces", count_bad, 8)

    # (a), (b) on random crossing sets
    spaces = [(2, 3), (3, 2), (3, 3), (4, 2), (4, 3), (5, 2), (7, 2), (8, 2), (9, 2),
              (11, 2), (13, 1), (16, 1), (16, 2), (25, 1), (27, 1)]
    bad_d, bad_f, bad_w, bad_x = [], [], [], []
    cases = 0
    for q, n in spaces:
        S = Space(FIELDS[q], n)
        N = S.size
        nz = S.nonzero
        sets = [frozenset(), frozenset(nz)] + [frozenset(v for v in nz if rng.random() < 0.5)
                                              for _ in range(3)]
        for A in sets:
            cases += 1
            P = phi_perm(S, A)
            dstates = [a * N + b for a in nz for b in nz]
            dl = cycle_lengths(P, dstates)
            got = (P[0], set(dl), len(dl))
            exp = (0, {q - 1}, (N - 1) ** 2 // (q - 1))
            if got != exp:
                bad_d.append(((q, n), got, exp))
            for f in S.fibres.values():
                k = sum(1 for v in f if v in A)
                st = [v for v in f] + [v * N for v in f]
                cl = sorted(cycle_lengths(P, st))
                exp = [2 * (q - 1)] if k % 2 else [q - 1, q - 1]
                if cl != exp:
                    bad_f.append(((q, n, f[0]), cl, exp))
                # slot changes in every window of q-1 consecutive steps
                s = st[0]
                orbit = [s]
                while len(orbit) <= 2 * (q - 1):
                    t = P[orbit[-1]]
                    if t == s:
                        break
                    orbit.append(t)
                L = len(orbit)
                inner = [x < N for x in orbit]                      # (0,u) has index u < N
                changes = [inner[i] != inner[(i + 1) % L] for i in range(L)]
                win = {sum(changes[(i + j) % L] for j in range(q - 1)) for i in range(L)}
                if win != {k}:
                    bad_w.append(((q, n, f[0]), win, {k}))
        # disagreement count 2|A delta B|
        for _ in range(3):
            A = frozenset(v for v in nz if rng.random() < 0.5)
            B = frozenset(v for v in nz if rng.random() < 0.5)
            PA, PB = phi_perm(S, A), phi_perm(S, B)
            dis = sum(1 for s in range(N * N) if PA[s] != PB[s])
            if dis != 2 * len(A ^ B):
                bad_x.append(((q, n), dis, 2 * len(A ^ B)))
    check_all("Theorem 1(b): (0,0) is fixed, every double state lies on a cycle of length q-1, "
              "and there are (q^n-1)^2/(q-1) such cycles", bad_d, cases)
    check_all("Theorem 1(b): over each fibre F the single states form one cycle of length 2(q-1) "
              "if |A cap F| is odd and two of length q-1 if it is even", bad_f, cases)
    check_all("Theorem 1(b): every q-1 consecutive steps of a single-state cycle over F "
              "contain exactly |A cap F| slot changes", bad_w, cases)
    check_all("Theorem 1(a): Phi_A and Phi_B differ on exactly 2|A delta B| states",
              bad_x, 3 * len(spaces))

    # (c) counts by brute force over all crossing sets
    bad_c = []
    ncases = 0
    for q, n in ((3, 1), (4, 1), (5, 1), (7, 1), (8, 1), (9, 1), (2, 3), (3, 2), (2, 4)):
        S = Space(FIELDS[q], n)
        N = S.size
        nz = S.nonzero
        singles = [v for v in nz] + [v * N for v in nz]
        sm = S.smul[S.gamma]
        n_long = n_single = 0
        for mask in range(1 << len(nz)):
            A = {u for i, u in enumerate(nz) if mask >> i & 1}
            perm = {}
            for u in nz:
                perm[u] = sm[u] * N if u in A else sm[u]
                perm[u * N] = sm[u] if u in A else sm[u] * N
            if set(cycle_lengths(perm, singles)) == {2 * (q - 1)}:
                n_long += 1
            if all(sum(1 for v in f if v in A) == 1 for f in S.fibres.values()):
                n_single += 1
        ncases += 1
        got = (n_long, n_single)
        exp = (2 ** ((q - 2) * S.nfib), (q - 1) ** S.nfib)
        if got != exp:
            bad_c.append(((q, n), got, exp))
    check_all("Theorem 1(c): exactly 2^((q-2)N) fountains have only single cycles of length 2(q-1) "
              "and exactly (q-1)^N are single-crossing, all crossing sets on nine spaces", bad_c, ncases)

    # F_4^3: per fibre, all 8 subsets
    long_per, single_per = [], []
    N = S4.size
    for f in S4.fibres.values():
        nl = ns = 0
        for r in range(4):
            for T in itertools.combinations(f, r):
                st = list(f) + [v * N for v in f]
                perm = {}
                for s in st:
                    a, b = divmod(s, N)
                    x, y = phi(S4, set(T), a, b)
                    perm[s] = x * N + y
                cl = cycle_lengths(perm, st)
                nl += cl == [6]
                ns += r == 1
        long_per.append(nl)
        single_per.append(ns)
    check("Theorem 7(b): on F_4^3 there are 2^63 fountains, 4^21 with 21 six-beat loops, "
          "3^21 single-crossing",
          (2 ** len(S4.nonzero), math.prod(long_per), math.prod(single_per)),
          (2 ** 63, 4 ** 21, 3 ** 21))


# ---------------------------------------------------------------- symmetry groups

def neg(F, a):
    return next(b for b in range(F.q) if F.add[a][b] == 0)


def random_invertible(F, n, rng):
    """A random invertible n x n matrix over F (rejection sampling, rank by elimination)."""
    while True:
        M = tuple(tuple(rng.randrange(F.q) for _ in range(n)) for _ in range(n))
        A = [list(r) for r in M]
        rank = 0
        for col in range(n):
            piv = next((r for r in range(rank, n) if A[r][col]), None)
            if piv is None:
                continue
            A[rank], A[piv] = A[piv], A[rank]
            inv = F.inv[A[rank][col]]
            A[rank] = [F.mul[inv][x] for x in A[rank]]
            for r in range(n):
                if r != rank and A[r][col]:
                    c = A[r][col]
                    A[r] = [F.add[x][neg(F, F.mul[c][y])] for x, y in zip(A[r], A[rank])]
            rank += 1
        if rank == n:
            return M


def random_monomial(F, n, rng):
    sigma = list(range(n))
    rng.shuffle(sigma)
    return tuple(tuple(rng.randrange(1, F.q) if j == sigma[i] else 0 for j in range(n))
                 for i in range(n))


def random_R_bijection(S, rng):
    """A bijection h of V with h(0) = 0 and h(gamma u) = gamma h(u): a random permutation of
    the fibres and a random scalar on each fibre.  It is linear when n = 1 or V = F_2^2, and
    in general it is not."""
    reps = list(S.fibres)
    targets = reps[:]
    rng.shuffle(targets)
    g = S.gamma
    h = [0] * S.size
    for p, t in zip(reps, targets):
        y = S.smul[rng.randrange(1, S.q)][t]
        x = p
        for _ in range(S.q - 1):
            h[x] = y
            x, y = S.smul[g][x], S.smul[g][y]
    return h


def is_linear(S, h):
    """Whether the map h (image list) satisfies h(v) = sum_i v_i h(e_i) for all v."""
    F = S.F
    basis = [S.coords[h[S.q ** i]] for i in range(S.n)]
    for v in range(S.size):
        w = [0] * S.n
        for c, b in zip(S.coords[v], basis):
            w = [F.add[x][F.mul[c][y]] for x, y in zip(w, b)]
        if S.vec(tuple(w)) != h[v]:
            return False
    return True


def analyse(S, gens):
    """Invariant crossing sets of the group generated by gens (image lists)."""
    q = S.q
    nz = S.nonzero
    vorbs, vid = orbits_under(gens, nz, S.size)
    fgens = [[S.fib[g[p]] if p else 0 for p in range(S.size)] for g in gens]
    forbs, fid = orbits_under(fgens, list(S.fibres), S.size)
    res = {"const_ok": True, "orbit_ok": True}
    e = {}
    for p, f in S.fibres.items():
        vals = set()
        for x in f:
            vals.add(sum(1 for y in f if vid[y] == vid[x]))
        if len(vals) != 1 or (q - 1) % min(vals):
            res["const_ok"] = False
        e[p] = min(vals)
    for orb in vorbs:
        cnt = Counter(S.fib[v] for v in orb)
        fo = forbs[fid[S.fib[orb[0]]]]
        if set(cnt) != set(fo) or set(cnt.values()) != {e[fo[0]]} or \
                any(e[p] != e[fo[0]] for p in fo):
            res["orbit_ok"] = False
    # per fibre orbit: number of invariant choices with k points on the representative
    counts = []
    for fo in forbs:
        p = fo[0]
        mult = Counter(vid[x] for x in S.fibres[p])
        poly = [1] + [0] * (q - 1)
        for m in mult.values():
            new = poly[:]
            for k in range(q - m):
                new[k + m] += poly[k]
            poly = new
        counts.append((e[p], poly))
    res["e"] = e
    res["counts"] = counts
    res["nforbs"] = len(forbs)
    eig = set()
    for x in nz:
        for lam in range(1, q):
            if vid[S.smul[lam][x]] == vid[x]:
                eig.add(lam)
    res["eig"] = eig
    res["vorbs"] = vorbs
    res["vid"] = vid
    res["forbs"] = forbs
    return res


def brute_eigenvalues(S, elements):
    eig = set()
    for M in elements:
        img = S.image(M)
        for x in S.nonzero:
            y = img[x]
            if S.fib[y] == S.fib[x]:
                eig.add(next(lam for lam in range(1, S.q) if S.smul[lam][x] == y))
    return eig


class Tally:
    def __init__(self):
        self.bad = {}
        self.cases = Counter()

    def note(self, family, key, case, got, exp):
        self.cases[(family, key)] += 1
        if got != exp:
            self.bad.setdefault((family, key), []).append((case, got, exp))

    def report(self, family, key, claim):
        check_all(claim + ", " + family, self.bad.get((family, key), []), self.cases[(family, key)])


def theorem3_checks(T, family, case, S, res):
    q = S.q
    F = S.F
    T.note(family, "a", case, (res["const_ok"], res["orbit_ok"]), (True, True))
    # (c) profile counts
    got, exp = [], []
    for e, poly in res["counts"]:
        got.append(poly)
        m = (q - 1) // e
        exp.append([math.comb(m, k // e) if k % e == 0 else 0 for k in range(q)])
    T.note(family, "c", case, got, exp)
    orders = {F.order(l) for l in res["eig"]}
    E_orb = math.lcm(*orders) if orders else 1
    E_e = math.lcm(*[e for e, _ in res["counts"]])
    single_exists = all(poly[1] > 0 for _, poly in res["counts"])
    single_count = math.prod(poly[1] for _, poly in res["counts"])
    T.note(family, "d1", case,
           (single_exists, single_count if single_exists else 0),
           (res["eig"] <= {1}, (q - 1) ** res["nforbs"] if res["eig"] <= {1} else 0))
    long_exists = all(any(poly[k] for k in range(1, q, 2)) for _, poly in res["counts"])
    long_count = math.prod(sum(poly[k] for k in range(1, q, 2)) for _, poly in res["counts"])
    all_odd = all(o % 2 for o in orders)
    T.note(family, "d2", case,
           (long_exists, long_count),
           (all_odd, math.prod(2 ** ((q - 1) // e - 1) for e, _ in res["counts"]) if all_odd else 0))
    uniform = [all(poly[k] > 0 for _, poly in res["counts"]) for k in range(q)]
    T.note(family, "d3", case, (uniform, E_e), ([k % E_orb == 0 for k in range(q)], E_orb))
    return E_orb


def section_D_E(rng):
    T = Tally()
    family_order = []
    not_linear = 0                       # random groups that contain a map that is not linear

    def run(family, case, S, mats=None, imgs=None, elements=None):
        if family not in family_order:
            family_order.append(family)
        if imgs is None:
            imgs = [S.image(M) for M in mats]
        res = analyse(S, imgs)
        E = theorem3_checks(T, family, case, S, res)
        if mats is not None:
            if elements is None:
                elements = group_elements(S.F, list(mats), 30000)
            G = len(elements)
            q = S.q
            d = math.gcd(G, q - 1)
            if G * S.size <= 400000:
                T.note(family, "brute", case, brute_eigenvalues(S, elements), res["eig"])
            single = res["eig"] <= {1}
            long_ok = all(S.F.order(l) % 2 for l in res["eig"])
            T.note(family, "gcd", case, (single, long_ok, d % E, E % rad(d) if d > 1 else 0),
                   (d == 1, d % 2 == 1, 0, 0))
            return res, E, G
        return res, E, None

    gcd_cases = []
    for q in (2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 25, 27):
        F = FIELDS[q]
        for n in range(1, 12):
            if q ** n > 2500:
                break
            S = Space(F, n)
            case = (q, n)
            cyc = perm_matrix([(i - 1) % n for i in range(n)])     # (Cv)_i = v_{i-1}
            res, E, G = run("cyclic shift of the axes", case, S, mats=[cyc])
            g0 = math.gcd(n, q - 1)
            single = res["eig"] <= {1}
            long_ok = all(F.order(l) % 2 for l in res["eig"])
            uniform = [all(poly[k] > 0 for _, poly in res["counts"]) for k in range(q)]
            # eigenvector formula
            img = S.image(cyc)
            lams = [l for l in range(1, q) if F.order(l) and g0 % F.order(l) == 0]
            ok_vec = True
            for l in lams:
                xs = [1]
                for _ in range(n - 1):
                    xs.append(F.mul[xs[-1]][l])
                x = S.vec(tuple(xs))
                if img[x] != S.smul[F.inv[l]][x]:
                    ok_vec = False
            nfixed = sum(1 for p in S.fibres if S.fib[img[p]] == p)
            gcd_cases.append((case, (G, E, single, long_ok, uniform, ok_vec, len(lams), nfixed),
                              (n if n >= 2 else 1, g0, g0 == 1, g0 % 2 == 1,
                               [k % g0 == 0 for k in range(q)], True, g0, g0)))
            if n >= 2:
                tau = perm_matrix([1, 0] + list(range(2, n)))
                run("one transposition of two axes", case, S, mats=[tau])
                if n <= 5 and q ** n <= 1100:
                    res, E, G = run("all permutations of the axes", case, S, mats=[cyc, tau])
                    crit = all((q - 1) % l for l in range(2, n + 1) if is_prime(l))
                    T.note("all permutations of the axes", "Sn", case,
                           (G, res["eig"] <= {1}), (math.factorial(n), crit))
                U = [list(r) for r in identity(n)]
                U[0][1] = 1
                run("unipotent I + E_12", case, S, mats=[tuple(tuple(r) for r in U)])
                D = [list(r) for r in identity(n)]
                D[0][0] = F.gen
                run("phase on one axis diag(gamma,1,...,1)", case, S, mats=[tuple(tuple(r) for r in D)])
            Rm = tuple(tuple(F.gen if i == j else 0 for j in range(n)) for i in range(n))
            res, E, G = run("scalars <R>", case, S, mats=[Rm])
            T.note("scalars <R>", "scal", case,
                   (set(res["e"].values()), [poly for _, poly in res["counts"]][:1]),
                   ({q - 1}, [[1] + [0] * (q - 2) + [1]] if q > 2 else [[1, 1]]))
            if q ** n <= 700 and n >= 2:
                for _ in range(2):
                    M = random_invertible(F, n, rng)
                    els = group_elements(F, [M], 3000)
                    if els is not None:
                        run("random cyclic subgroup of GL_n", case, S, mats=[M], elements=els)
            if q ** n <= 1100 and n >= 2:
                for _ in range(2):
                    gens = [random_monomial(F, n, rng), random_monomial(F, n, rng)]
                    els = group_elements(F, gens, 30000)
                    if els is not None:
                        run("random two-generator monomial group", case, S, mats=gens, elements=els)
            if q ** n <= 700:
                for r in (1, 2):
                    gens = [random_R_bijection(S, rng) for _ in range(r)]
                    ok = all(g[S.smul[S.gamma][v]] == S.smul[S.gamma][g[v]] for g in gens
                             for v in range(S.size)) and all(sorted(g) == list(range(S.size)) for g in gens)
                    T.note("random bijections commuting with R", "commute", case, ok, True)
                    run("random bijections commuting with R", case, S, imgs=gens)
                    not_linear += not all(is_linear(S, g) for g in gens)

    # special groups with E(G) < gcd(|G|, q-1)
    S = Space(FIELDS[5], 2)
    klein = [((4, 0), (0, 1)), ((1, 0), (0, 4))]
    res, E, G = run("special groups", "Klein four-group in GL_2(F_5)", S, mats=klein)
    check("Theorem 4: for the Klein four-group {diag(+-1,+-1)} in GL_2(F_5), |G| = 4, d = 4, E(G) = 2",
          (G, math.gcd(G, 4), E), (4, 4, 2))
    S = Space(FIELDS[3], 2)
    q8 = [((0, 2), (1, 0)), ((1, 1), (1, 2))]
    res, E, G = run("special groups", "Q_8 in GL_2(F_3)", S, mats=q8)
    check("the quaternion group Q_8 in GL_2(F_3): |G| = 8, E(G) = 2, no long-loop invariant fountain",
          (G, E, all(any(poly[k] for k in range(1, 3, 2)) for _, poly in res["counts"])), (8, 2, False))

    claims = {
        "a": "Theorem 3(a),(b): |Gx cap p| is the same for all x in p and divides q-1, and each vector "
             "orbit meets every fibre of its fibre orbit in e_p points",
        "c": "Theorem 3(c): the number of invariant choices with k points on a fibre orbit is "
             "binom((q-1)/e_p, k/e_p) if e_p | k and 0 otherwise, all k",
        "d1": "Theorem 3(d): an invariant single-crossing fountain exists iff no eigenvalue is "
              "other than 1, and then there are (q-1)^(fibre orbits)",
        "d2": "Theorem 3(d): an invariant fountain with all single loops of length 2(q-1) exists iff no "
              "eigenvalue has even order, and then there are prod 2^((q-1)/e_p - 1)",
        "d3": "Theorem 3(d): an invariant fountain with k crossings per turn on every fibre exists iff "
              "E(G) | k (0 <= k <= q-1), and lcm e_p = lcm of eigenvalue orders",
        "brute": "eigenvalues found over all group elements equal those found from orbits",
        "gcd": "Theorem 4: single crossing iff d = gcd(|G|,q-1) = 1, long loops iff d odd, "
               "rad(d) | E(G) | d",
    }
    for fam in family_order:
        for key in ("a", "c", "d1", "d2", "d3", "brute", "gcd"):
            if T.cases[(fam, key)]:
                T.report(fam, key, claims[key])
    T.report("all permutations of the axes", "Sn",
             "Corollary 6: |S_n| = n! and a single-crossing S_n-invariant fountain exists iff no prime "
             "l <= n divides q-1")
    T.report("scalars <R>", "scal",
             "Corollary 6: for <R> every e_p = q-1, so an invariant set meets a fibre in nothing or all of it")
    T.report("random bijections commuting with R", "commute",
             "the random generators are bijections with h(0) = 0 that commute with R")
    check_all("Corollary 5: |<C>| = n, E(<C>) = gcd(n,q-1); single crossing iff gcd = 1; long loops iff gcd "
              "odd; k crossings iff gcd | k; C x_lambda = lambda^(-1) x_lambda for all lambda^gcd = 1; "
              "C fixes exactly gcd fibres",
              [c for c in gcd_cases if c[1] != c[2]], len(gcd_cases))
    total = sum(T.cases[(fam, "a")] for fam in family_order)
    linear = sum(T.cases[(fam, "gcd")] for fam in family_order)
    check("Theorem 3 was tested on 426 (q, n, G) cases and Theorem 4 on the 348 of them with matrix "
          "groups G; 52 of the 78 other groups contain a map that is not linear",
          (total, linear, not_linear), (426, 348, 52))
    return total


def section_D_lemma2(rng):
    bad = []
    cases = 0
    for q, n in ((3, 2), (4, 2), (5, 2), (4, 3), (7, 2), (9, 2)):
        S = Space(FIELDS[q], n)
        N = S.size
        for t in range(6):
            if t % 2:
                h = S.image(random_invertible(S.F, n, rng))
            else:
                h = random_R_bijection(S, rng)
            hinv = [0] * N
            for v, w in enumerate(h):
                hinv[w] = v
            orbs, vid = orbits_under([h], S.nonzero, N)
            for s in range(4):
                if s < 2:
                    A = frozenset(v for v in S.nonzero if rng.random() < 0.5)
                else:
                    A = frozenset(v for o in orbs if rng.random() < 0.5 for v in o)
                hA = frozenset(h[v] for v in A)
                PA = phi_perm(S, A)
                PhA = phi_perm(S, hA)
                conj_ok = all(PhA[a * N + b] == h[PA[hinv[a] * N + hinv[b]] // N] * N
                              + h[PA[hinv[a] * N + hinv[b]] % N] for a in range(N) for b in range(N))
                commutes = all(PA[h[a] * N + h[b]] == h[PA[a * N + b] // N] * N + h[PA[a * N + b] % N]
                               for a in range(N) for b in range(N))
                cases += 1
                if (conj_ok, commutes) != (True, hA == A):
                    bad.append(((q, n, t, s), (conj_ok, commutes), (True, hA == A)))
    check_all("Lemma 2: h Phi_A h^-1 = Phi_h(A), and Phi_A commutes with h iff h(A) = A, for linear and "
              "non-linear h commuting with R", bad, cases)


# ---------------------------------------------------------------- F. Theorem 7

def C_vec(v):
    x, y, z = S4.coords[v]
    return S4.vec((z, x, y))


def section_F(rng):
    N = 64
    Cimg = [C_vec(v) for v in range(N)]
    Cinv = [0] * N
    for v, w in enumerate(Cimg):
        Cinv[w] = v
    check("C is linear and commutes with R",
          all(Cimg[S4.smul[2][v]] == S4.smul[2][Cimg[v]] for v in range(N)) and
          all(Cimg[v ^ w] == Cimg[v] ^ Cimg[w] for v in range(N) for w in range(N)), True)
    P = page_perm(A_PAGE)

    def st(h):
        return vec_of_word(h // 64), vec_of_word(h % 64)

    def hh(a, b):
        return 64 * word_of_vec(a) + word_of_vec(b)
    Cs = [hh(Cimg[st(h)[0]], Cimg[st(h)[1]]) for h in range(4096)]
    Cis = [hh(Cinv[st(h)[0]], Cinv[st(h)[1]]) for h in range(4096)]
    conj = sum(1 for h in range(4096) if Cs[P[Cis[h]]] != P[h])
    comm = sum(1 for h in range(4096) if P[Cs[h]] != Cs[P[h]])
    CA = frozenset(Cimg[v] for v in A_PAGE)
    check("Theorem 7(c): C Phi C^-1 and Phi differ on 40 states, Phi C and C Phi on 40 states; "
          "|A cap C(A)| = 11", (conj, comm, len(A_PAGE & CA), 2 * len(A_PAGE ^ CA)), (40, 40, 11, 40))
    check("Theorem 7(c): C(A) is the set 'first nonzero in the order x, z, y is omega^2'",
          CA, frozenset(v for v in S4.nonzero
                        if next(c for c in (S4.coords[v][0], S4.coords[v][2], S4.coords[v][1]) if c) == 3))
    vorbs, vid = orbits_under([Cimg], S4.nonzero, N)
    bad = []
    for t in range(40):
        if t % 2:
            A = frozenset(v for o in vorbs if rng.random() < 0.5 for v in o)
        else:
            A = frozenset(v for v in S4.nonzero if rng.random() < 0.5)
        PA = page_perm(A)
        commutes = all(PA[Cs[h]] == Cs[PA[h]] for h in range(4096))
        if commutes != (frozenset(Cimg[v] for v in A) == A):
            bad.append((t, commutes, not commutes))
    check_all("Theorem 7(c): Phi_A commutes with C iff C(A) = A, on all 4096 states", bad, 40)
    fixing = []
    sets = set()
    for sigma in itertools.permutations(range(3)):
        img = frozenset(S4.vec(tuple(S4.coords[v][sigma[i]] for i in range(3))) for v in A_PAGE)
        sets.add(img)
        if img == A_PAGE:
            fixing.append(sigma)
    check("Theorem 7(c): only the identity axis permutation fixes A; the six permutations give six sets",
          (fixing, len(sets)), ([(0, 1, 2)], 6))
    # fixed fibres
    fixed = [f for f in S4.fibres.values() if S4.fib[Cimg[f[0]]] == S4.fib[f[0]]]
    desc = sorted((sorted(word_of_vec(v) for v in f),
                   next(l for l in (1, 2, 3) if Cimg[f[0]] == S4.smul[l][f[0]])) for f in fixed)
    check("Theorem 7(d): C fixes exactly the fibres {0,21,63} (C = 1), {7,28,49} (C = omega = R), "
          "{13,19,52} (C = omega^2 = R^-1)",
          desc, [([0, 21, 63], 1), ([7, 28, 49], 2), ([13, 19, 52], 3)])
    check("Theorem 7(d): (1,omega,omega^2) is the word 19, and on h+ the maps act as C: 19->13->52, R: 19->52->13",
          (word_of_vec(S4.vec((1, 2, 3))), [C_text(w) for w in (19, 13, 52)], [R_text(w) for w in (19, 52, 13)]),
          (19, [13, 52, 19], [52, 13, 19]))
    fgen = [[S4.fib[Cimg[p]] if p else 0 for p in range(N)]]
    forbs, _ = orbits_under(fgen, list(S4.fibres), N)
    check("Theorem 7(d): the 21 fibres form 3 fixed fibres and 6 orbits of size 3; "
          "C has 23 orbits on nonzero vectors",
          (sorted(len(o) for o in forbs), len(vorbs)), ([1, 1, 1] + [3] * 6, 23))

    # all 2^23 C-invariant crossing sets, as bit sets over masks
    m = len(vorbs)
    M = 1 << m
    ALL = (1 << M) - 1

    def indicator(i):
        if i == 0:
            b = b"\xaa" * (M // 8)
        elif i == 1:
            b = b"\xcc" * (M // 8)
        elif i == 2:
            b = b"\xf0" * (M // 8)
        else:
            blk = 1 << (i - 3)
            b = (b"\x00" * blk + b"\xff" * blk) * (M // (16 * blk))
        return int.from_bytes(b, "little")
    X = [indicator(i) for i in range(m)]
    ok_ind = all((X[i] >> mask) & 1 == (mask >> i) & 1 for i in range(m)
                 for mask in (0, 1, 5, 77, 1 << 22, M - 1, 3141592))
    helical = [f for f in fixed if Cimg[f[0]] != f[0]]
    all_odd = ALL
    single_all = ALL
    single_19 = ALL
    helical_other = 0
    for p, f in S4.fibres.items():
        eq = [ALL, 0, 0, 0]
        for o, mlt in Counter(vid[v] for v in f).items():
            notx = ALL ^ X[o]
            new = [0, 0, 0, 0]
            for c in range(4):
                new[c] |= eq[c] & notx
                if c + mlt <= 3:
                    new[c + mlt] |= eq[c] & X[o]
            eq = new
        all_odd &= eq[1] | eq[3]
        single_all &= eq[1]
        if f in helical:
            helical_other |= eq[1] | eq[2]
        else:
            single_19 &= eq[1]
    sizes = [ALL] + [0] * 63
    for i, o in enumerate(vorbs):
        notx = ALL ^ X[i]
        L = len(o)
        new = [0] * 64
        for s in range(64):
            if sizes[s]:
                new[s] |= sizes[s] & notx
                if s + L < 64:
                    new[s + L] |= sizes[s] & X[i]
        sizes = new
    smin = next(s for s in range(64) if sizes[s] & all_odd)
    check("Theorem 7(e), all 2^23 C-invariant sets: 16384 = 4^7 give 21 six-beat loops, none is "
          "single-crossing, none meets h+ or h- in 1 or 2 points",
          (ok_ind, all_odd.bit_count(), single_all.bit_count(), helical_other.bit_count()),
          (True, 4 ** 7, 0, 0))
    check("Theorem 7(e): 2187 = 3^7 C-equivariant six-beat fountains are single-crossing off h+ and h-; "
          "the least crossing set has 25 vectors, attained exactly by these",
          ((all_odd & single_19).bit_count(), smin, (sizes[25] & all_odd).bit_count(),
           (all_odd & single_19 & (ALL ^ sizes[25])).bit_count()),
          (3 ** 7, 25, 3 ** 7, 0))

    # Theorem 7(f): subgroups of S_3
    def single_count(gens):
        imgs = [[S4.vec(tuple(S4.coords[v][s[i]] for i in range(3))) for v in range(N)] for s in gens]
        vo, vi = orbits_under(imgs, S4.nonzero, N)
        fg = [[S4.fib[g[p]] if p else 0 for p in range(N)] for g in imgs]
        fo, fi = orbits_under(fg, list(S4.fibres), N)
        total = 1
        for orbit in fo:
            fibres = [S4.fibres[p] for p in orbit]
            inv = sorted({vi[v] for f in fibres for v in f})
            good = 0
            for mask in range(1 << len(inv)):
                chosen = {inv[i] for i in range(len(inv)) if mask >> i & 1}
                if all(sum(1 for v in f if vi[v] in chosen) == 1 for f in fibres):
                    good += 1
            total *= good
        return total, len(fo)
    subgroups = {"trivial": [], "(x y)": [(1, 0, 2)], "(y z)": [(0, 2, 1)], "(x z)": [(2, 1, 0)],
                 "A_3": [(2, 0, 1)], "S_3": [(2, 0, 1), (1, 0, 2)]}
    got = {k: single_count(g) for k, g in subgroups.items()}
    check("Theorem 7(f): single-crossing fountains invariant under the subgroups of S_3 (count, fibre orbits)",
          got, {"trivial": (3 ** 21, 21), "(x y)": (3 ** 13, 13), "(y z)": (3 ** 13, 13),
                "(x z)": (3 ** 13, 13), "A_3": (0, 9), "S_3": (0, 7)})
    return vorbs, vid, X, all_odd, single_19, ALL


# ---------------------------------------------------------------- G. reversal

def section_G(rng, vorbs, vid, X, all_odd, single_19, ALL):
    N = 64

    def Nmu(mu):
        return [S4.vec(tuple(F4.mul[mu][F4.mul[a][a]] for a in S4.coords[v])) for v in range(N)]
    Nw = Nmu(2)
    check("the Klein flip N(u) = omega u^2 equals kleinFlip64 of the section's interactive page on words",
          [word_of_vec(Nw[vec_of_word(w)]) for w in range(64)], [flip_viz(w) for w in range(64)])
    check("Proposition 8(a): N is an additive involution with N(cu) = c^-1 N(u), so N R N = R^-1",
          (all(Nw[Nw[v]] == v for v in range(N)), all(Nw[v ^ w] == Nw[v] ^ Nw[w] for v in range(N) for w in range(N)),
           all(Nw[S4.smul[c][v]] == S4.smul[F4.inv[c]][Nw[v]] for c in (1, 2, 3) for v in range(N))),
          (True, True, True))

    def st_perm(img):
        return [64 * word_of_vec(img[vec_of_word(h // 64)]) + word_of_vec(img[vec_of_word(h % 64)])
                for h in range(4096)]

    def inverse(P):
        inv = [0] * len(P)
        for i, x in enumerate(P):
            inv[x] = i
        return inv
    Nh = st_perm(Nw)
    P0 = page_perm(frozenset())
    doubles = [h for h in range(4096) if h // 64 != 42 and h % 64 != 42]
    check("Proposition 8(a): N Phi N differs from Phi on every double state, so N commutes with no fountain",
          all(Nh[P0[Nh[h]]] != P0[h] for h in doubles), True)
    Fr = [S4.vec(tuple(F4.mul[a][a] for a in S4.coords[v])) for v in range(N)]
    bad = []
    fr_orbs, _ = orbits_under([Fr], S4.nonzero, N)
    for t in range(30):
        if t == 0:
            A = A_PAGE
        elif t % 2:
            A = frozenset(v for v in S4.nonzero if rng.random() < 0.5)
        else:
            A = frozenset(v for o in fr_orbs if rng.random() < 0.5 for v in o)
        P = page_perm(A)
        Pinv = inverse(P)
        rev = all(Nh[P[Nh[h]]] == Pinv[h] for h in range(4096))
        crit = frozenset(Fr[v] for v in A) == A
        if rev != crit:
            bad.append((t, rev, crit))
    check_all("Proposition 8(c): N reverses Phi_A (N Phi_A N = Phi_A^-1) iff A is invariant under "
              "coordinatewise squaring, on all 4096 states", bad, 30)
    table = {}
    for mu in (1, 2, 3):
        Nm = st_perm(Nmu(mu))
        for c in (1, 2, 3):
            P = page_perm(first_value_set(c))
            Pinv = inverse(P)
            table[(mu, c)] = all(Nm[P[Nm[h]]] == Pinv[h] for h in range(4096))
    check("Proposition 8(c): u -> mu u^2 reverses Phi_(A_c) iff mu = omega c^2, all nine pairs",
          table, {(mu, c): mu == F4.mul[2][F4.mul[c][c]] for mu in (1, 2, 3) for c in (1, 2, 3)})
    N3 = Nmu(3)
    check("Proposition 8(c): u -> omega^2 u^2 is digits 1<->3 with 0 and 2 fixed; it reverses the book's "
          "fountain, N does not",
          ([word_of_vec(N3[vec_of_word(w)]) for w in range(64)], table[(3, 3)], table[(2, 3)]),
          ([pack([[0, 3, 2, 1][q] for q in qdig(w)]) for w in range(64)], True, False))
    A1 = first_value_set(1)
    check("Proposition 8(c): the crossing set of the ray heads {43..63} is A_1, single-crossing, and N "
          "reverses Phi_(A_1)",
          (sorted(word_of_vec(v) for v in A1), all(sum(1 for v in f if v in A1) == 1 for f in S4.fibres.values()),
           table[(2, 1)]), (list(range(43, 64)), True, True))
    # Proposition 8(b) for other fields: random N with N(0)=0, N(gamma u) = gamma^-1 N(u)
    bad = []
    cases = 0
    for q, n in ((5, 2), (7, 2), (9, 2), (8, 2)):
        S = Space(FIELDS[q], n)
        Ns = S.size
        g = S.gamma
        gi = S.F.inv[g]
        for t in range(4):
            reps = list(S.fibres)
            targets = reps[:]
            rng.shuffle(targets)
            Nm = [0] * Ns
            for p, tg in zip(reps, targets):
                x, y = p, S.smul[rng.randrange(1, q)][tg]
                for _ in range(q - 1):
                    Nm[x] = y
                    x, y = S.smul[g][x], S.smul[gi][y]
            Ninv = inverse(Nm)
            for s in range(3):
                if s == 0:
                    A = frozenset(v for v in S.nonzero if rng.random() < 0.5)
                else:
                    A = solve_reversal_set(S, Nm, rng)          # a set with N(A) = gamma A
                P = phi_perm(S, A)
                Pinv = inverse(P)
                rev = all(diag(Nm, P[diag(Ninv, h, Ns)], Ns) == Pinv[h] for h in range(Ns * Ns))
                crit = frozenset(Nm[v] for v in A) == frozenset(S.smul[g][v] for v in A)
                cases += 1
                if rev != crit:
                    bad.append(((q, n, t, s), rev, crit))
    check_all("Proposition 8(b): for bijections N with N(gamma u) = gamma^-1 N(u), N Phi_A N^-1 = Phi_A^-1 "
              "iff N(A) = gamma A, on F_5^2, F_7^2, F_9^2, F_8^2", bad, cases)
    # counts 128 and 9
    Cimg = [C_vec(v) for v in range(N)]
    frmap = {}
    for i, o in enumerate(vorbs):
        j = vid[Fr[o[0]]]
        frmap[i] = j
    check("Fr commutes with C and permutes the 23 C-orbits",
          (all(Fr[Cimg[v]] == Cimg[Fr[v]] for v in range(N)),
           all(vid[Fr[v]] == frmap[vid[v]] for v in S4.nonzero)), (True, True))
    inv_fr = ALL
    for i, j in frmap.items():
        if i < j:
            inv_fr &= ALL ^ (X[i] ^ X[j])
    check("Proposition 8(d): 128 of the 16384 C-equivariant six-beat fountains are reversed by N, "
          "9 of them single-crossing off h+ and h-",
          ((all_odd & inv_fr).bit_count(), (all_odd & inv_fr & single_19).bit_count()), (128, 9))


# ---------------------------------------------------------------- H. an explicit symmetric fountain

def section_H(vorbs, vid, X, all_odd, single_19, ALL):
    N = 64
    ad, mu = F4.add, F4.mul

    def value(v):
        x, y, z = S4.coords[v]
        s = ad[ad[x][y]][z]
        if s:
            return s
        e = ad[ad[mu[x][y]][mu[y][z]]][mu[z][x]]
        return mu[e][e]
    val = [value(v) for v in range(N)]
    perms = [[S4.vec(tuple(S4.coords[v][s[i]] for i in range(3))) for v in range(N)]
             for s in itertools.permutations(range(3))]
    Fr = [S4.vec(tuple(mu[a][a] for a in S4.coords[v])) for v in range(N)]
    check("Proposition 9(a): v(cu) = c v(u), v is unchanged by the six axis permutations, "
          "v(u^[2]) = v(u)^2",
          (all(val[S4.smul[c][v]] == mu[c][val[v]] for c in range(4) for v in range(N)),
           all(val[P[v]] == val[v] for P in perms for v in range(N)),
           all(val[Fr[v]] == mu[val[v]][val[v]] for v in range(N))), (True, True, True))
    zeros = sorted(word_of_vec(v) for v in S4.nonzero if val[v] == 0)
    check("Proposition 9(a): the nonzero u with v(u) = 0 are the six vectors of h+ and h-",
          zeros, [7, 13, 19, 28, 49, 52])
    A = frozenset(v for v in S4.nonzero if val[v] in (0, 1))
    P = page_perm(A)

    def st(img):
        return [64 * word_of_vec(img[vec_of_word(h // 64)]) + word_of_vec(img[vec_of_word(h % 64)])
                for h in range(4096)]
    commuting = 0
    for img in perms:
        T = st(img)
        commuting += all(P[T[h]] == T[P[h]] for h in range(4096))
    T = [S4.vec(tuple(mu[2][mu[a][a]] for a in S4.coords[v])) for v in range(N)]
    Nh = st(T)
    reversed_by_flip = all(P[Nh[P[Nh[h]]]] == h for h in range(4096))
    profile = Counter(sum(1 for v in f if v in A) for f in S4.fibres.values())
    check("Proposition 9(b): the fountain that crosses where v(u) is 0 or 1 commutes with all six axis "
          "permutations, is reversed by the Klein flip, has 21 six-beat loops, meets 19 fibres once and "
          "h+ and h- in all three vectors",
          (commuting, reversed_by_flip, sorted(Counter(cycle_lengths(P)).items()),
           sorted(profile.items()), len(A)),
          (6, True, [(1, 1), (3, 1323), (6, 21)], [(1, 19), (3, 2)], 25))
    tau = perms[[s for s in itertools.permutations(range(3))].index((1, 0, 2))]
    inv = ALL
    for i, o in enumerate(vorbs):
        j = vid[tau[o[0]]]
        if i < j:
            inv &= ALL ^ (X[i] ^ X[j])
    check("Proposition 9(c): 4096 = 4^6 six-beat fountains commute with all axis permutations, "
          "729 = 3^6 of them single-crossing off h+ and h-",
          ((all_odd & inv).bit_count(), (all_odd & inv & single_19).bit_count()), (4 ** 6, 3 ** 6))


def diag(img, s, size):
    """A map of V applied to both layers of the state s = a * size + b."""
    return img[s // size] * size + img[s % size]


def solve_reversal_set(S, Nm, rng):
    """A random set with N(A) = gamma A: the condition links u and gamma^-1 N(u);
    take unions of orbits of the map u -> gamma^-1 N(u)."""
    g = S.gamma
    gi = S.F.inv[g]
    T = [S.smul[gi][Nm[u]] if u else 0 for u in range(S.size)]
    orbs, _ = orbits_under([T], S.nonzero, S.size)
    return frozenset(v for o in orbs if rng.random() < 0.5 for v in o)


def main():
    rng = random.Random(20261224)
    section_A()
    section_B()
    section_C(rng)
    section_D_lemma2(rng)
    section_D_E(rng)
    vorbs, vid, X, all_odd, single_19, ALL = section_F(rng)
    section_G(rng, vorbs, vid, X, all_odd, single_19, ALL)
    section_H(vorbs, vid, X, all_odd, single_19, ALL)
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
