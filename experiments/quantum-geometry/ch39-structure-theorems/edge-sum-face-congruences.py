#!/usr/bin/env python3
"""Replay of the finite evidence for congruences between faces of the edge-sum subdivision.

Notation (see edge-sum-face-congruences.md):
  C_0, C_1, C_2  corner steps, C_3 = J - I the centre step
  M_w = C_{w_1} ... C_{w_L}; its columns v_1, v_2, v_3 are the vertices of the face P_w
  n_i = |v_i|^2, g_k = v_i . v_j for {i, j, k} = {1, 2, 3}
  S_3 permutes the letters 0, 1, 2 (and the coordinates) and fixes the letter 3
  N   the least common denominator of the entries of a congruence Q

Sections
  A  the subdivision: generators, child rule, primitivity, determinants, equivariance
  B  the edge lemma and its consequences (norm triples, isosceles faces)
  C  orbit counts (Burnside)
  D  congruence classes by the side-cosine invariant; det G_3
  E  complete search for partners of any depth (Gram descent)
  F  infinite families of coincidences, as identities valid for every exponent
  G  irreducibility of family A for every n
  H  denominator 3: which of the 192 rational orthogonal matrices occur
  I  further denominators
  J  exponentially many merges between faces of the same depth

Exact integer and rational arithmetic, standard library only, no input files, no randomness.
Optional argument: depth bound of the enumeration and of the partner search, 8 to 12 (default 11).
"""
import itertools
import math
import sys
from collections import Counter
from fractions import Fraction as Fr
from functools import reduce

CHECKS = FAILS = 0


def check(claim, got, expected=True):
    global CHECKS, FAILS
    CHECKS += 1
    if got == expected:
        print("ok   " + claim, flush=True)
    else:
        FAILS += 1
        print(f"FAIL {claim}: got {got}, expected {expected}", flush=True)


# ------------------------------------------------------------------ matrices
CM = (((1, 1, 1), (0, 1, 0), (0, 0, 1)),
      ((1, 0, 0), (1, 1, 1), (0, 0, 1)),
      ((1, 0, 0), (0, 1, 0), (1, 1, 1)),
      ((0, 1, 1), (1, 0, 1), (1, 1, 0)))
I3 = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
PERM = list(itertools.permutations(range(3)))


def mul(A, B):
    cols = tuple(zip(*B))
    return tuple(tuple(sum(x * y for x, y in zip(r, c)) for c in cols) for r in A)


def tr(A):
    return tuple(zip(*A))


def det(M):
    (a, b, c), (d, e, f), (g, h, i) = M
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def adj(M):
    (a, b, c), (d, e, f), (g, h, i) = M
    return ((e * i - f * h, c * h - b * i, b * f - c * e),
            (f * g - d * i, a * i - c * g, c * d - a * f),
            (d * h - e * g, b * g - a * h, a * e - b * d))


def inv(M):
    d = det(M)
    return tuple(tuple(Fr(x, d) for x in r) for r in adj(M))


def frm(M):
    return tuple(tuple(Fr(x) for x in r) for r in M)


def Mw(w):
    X = I3
    for ch in w:
        X = mul(X, CM[int(ch)])
    return X


def cols(M):
    return [tuple(M[i][j] for i in range(3)) for j in range(3)]


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def pmat(p):  # P e_i = e_{p(i)}
    return tuple(tuple(int(p[j] == i) for j in range(3)) for i in range(3))


def act(p, w):
    return ''.join(ch if ch == '3' else str(p[int(ch)]) for ch in w)


def canon(w):
    """representative of the S_3-orbit: corner letters relabelled in order of first occurrence"""
    m = {}
    out = []
    for ch in w:
        if ch != '3':
            ch = m.setdefault(ch, str(len(m)))
        out.append(ch)
    return ''.join(out)


def orbits_formula(L):
    return (4 ** L + 3 * 2 ** L + 2) // 6


def denom(Q):
    return reduce(math.lcm, [x.denominator for row in Q for x in row], 1)


def is_pos_monomial(T):
    return (all(x >= 0 for r in T for x in r) and all(sum(1 for x in r if x != 0) == 1 for r in T)
            and all(sum(1 for i in range(3) if T[i][j] != 0) == 1 for j in range(3)))


def congruences(w1, w2):
    """all (pi, r, Q) with Q orthogonal and Q v_i = r_i v'_{pi(i)} for the faces of w1, w2"""
    M1, M2 = Mw(w1), Mw(w2)
    F, G = cols(M1), cols(M2)
    res = []
    for p in PERM:
        Gp = [G[p[i]] for i in range(3)]
        r = []
        for i in range(3):
            q = Fr(dot(F[i], F[i]), dot(Gp[i], Gp[i]))
            a, b = math.isqrt(q.numerator), math.isqrt(q.denominator)
            if a * a != q.numerator or b * b != q.denominator:
                break
            r.append(Fr(a, b))
        if len(r) < 3:
            continue
        if all(dot(F[i], F[j]) == r[i] * r[j] * dot(Gp[i], Gp[j]) for i in range(3) for j in range(3)):
            Mp = tuple(tuple(Gp[j][i] * r[j] for j in range(3)) for i in range(3))
            res.append((p, r, mul(Mp, inv(M1))))
    return res


def vp(x, p):
    k = 0
    while x % p == 0:
        x //= p
        k += 1
    return k


def odd_sq(n):
    """s(n): product over odd primes p of p^floor(v_p(n)/2)"""
    while n % 2 == 0:
        n //= 2
    s, p = 1, 3
    while p * p <= n:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        s *= p ** (e // 2)
        p += 2
    return s


def primes_of(n):
    out, p = [], 2
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 1
    return out + ([n] if n > 1 else [])


def theorem1_ok(w1, w2, p, r, Q):
    """clauses 1 to 4 and 6 of Theorem 1 for one congruence Q v_i = r_i v'_{p(i)}"""
    N = denom(Q)
    n = [dot(c, c) for c in cols(Mw(w1))]
    c2 = cols(Mw(w2))
    m = [dot(c2[p[i]], c2[p[i]]) for i in range(3)]
    ok = mul(tr(Q), Q) == frm(I3) and N % 2 == 1
    ok &= math.prod(r) == 1 and w1.count('3') == w2.count('3') and math.prod(n) == math.prod(m)
    ok &= reduce(math.lcm, [x.numerator for x in r]) == N == reduce(math.lcm, [x.denominator for x in r])
    ok &= all(N % x.numerator == 0 and N % x.denominator == 0 for x in r)
    ok &= all(n[i] % r[i].numerator ** 2 == 0 and m[i] % r[i].denominator ** 2 == 0 for i in range(3))
    ok &= reduce(math.lcm, [odd_sq(x) for x in n]) % N == 0
    for q in primes_of(N):
        k = vp(N, q)
        val = sorted(vp(x.numerator, q) - vp(x.denominator, q) for x in r)
        ok &= val == [-k, 0, k]
    return ok


# ------------------------------------------------------------------ A. the subdivision
def section_A():
    good = True
    for p in PERM:
        P = pmat(p)
        for l in range(4):
            good &= mul(mul(P, CM[l]), tr(P)) == CM[l if l == 3 else p[l]]
    check("A  P_sigma C_l P_sigma^T = C_sigma(l) for all sigma in S_3 and all letters l", good)
    check("A  determinants of C_0, C_1, C_2, C_3", [det(c) for c in CM], [1, 1, 1, 2])

    def children(a, b, c):
        s = lambda x, y: tuple(i + j for i, j in zip(x, y))
        return [(a, s(a, b), s(a, c)), (s(a, b), b, s(b, c)), (s(a, c), s(b, c), c), (s(b, c), s(c, a), s(a, b))]
    good = True
    face = {'': ((1, 0, 0), (0, 1, 0), (0, 0, 1))}
    for L in range(1, 6):
        for t in itertools.product('0123', repeat=L):
            w = ''.join(t)
            face[w] = tuple(children(*face[w[:-1]])[int(w[-1])])
            good &= tuple(cols(Mw(w))) == face[w]
    check("A  the child rule (a,a+b,a+c), (a+b,b,b+c), (a+c,b+c,c), (b+c,c+a,a+b) is right multiplication by C_l"
          " (all 1365 words of length <= 5)", good)
    check("A  columns of M_03112200", cols(Mw('03112200')), [(18, 3, 7), (50, 8, 19), (42, 7, 16)])
    check("A  columns of M_01223100", cols(Mw('01223100')), [(15, 8, 6), (38, 20, 15), (49, 26, 19)])
    prim = pos = dets = equi = True
    for L in range(1, 7):
        for t in itertools.product('0123', repeat=L):
            w = ''.join(t)
            M = Mw(w)
            cs = cols(M)
            prim &= all(math.gcd(*v) == 1 for v in cs)
            pos &= all(dot(u, v) > 0 for u in cs for v in cs)
            dets &= det(M) == 2 ** w.count('3')
            if L <= 5:
                for p in PERM:
                    P = pmat(p)
                    equi &= mul(P, M) == mul(Mw(act(p, w)), P)
    check("A  all 5460 words of length 1..6: columns primitive", prim)
    check("A  all 5460 words of length 1..6: every two columns have positive dot product", pos)
    check("A  all 5460 words of length 1..6: det M_w = 2^c(w)", dets)
    check("A  P_sigma M_w = M_sigma(w) P_sigma for all words of length <= 5", equi)


# ------------------------------------------------------------------ Gram data of a face
# A face is stored as (n_1, n_2, n_3, g_1, g_2, g_3) with g_k the dot product of the two columns other than k.
ROOT = (1, 1, 1, 0, 0, 0)


def child_gram(f, l):
    n, g = f[:3], f[3:]
    if l == 3:
        s = g[0] + g[1] + g[2]
        nn = [n[(k + 1) % 3] + n[(k + 2) % 3] + 2 * g[k] for k in range(3)]
        gg = [n[k] + s for k in range(3)]
    else:
        i, j = (l + 1) % 3, (l + 2) % 3
        a = n[l]
        nn = [0, 0, 0]
        gg = [0, 0, 0]
        nn[l], nn[i], nn[j] = a, a + n[i] + 2 * g[j], a + n[j] + 2 * g[i]
        gg[j], gg[i], gg[l] = a + g[j], a + g[i], a + g[i] + g[j] + g[l]
    return tuple(nn) + tuple(gg)


def parent_gram(h, l):
    """Gram data f with child_gram(f, l) == h and f admissible (norms > 0, dots >= 0), or None"""
    n, g = h[:3], h[3:]
    if l < 3:
        i, j = (l + 1) % 3, (l + 2) % 3
        a = n[l]
        fg = [0, 0, 0]
        fn = [0, 0, 0]
        fg[j], fg[i] = g[j] - a, g[i] - a
        if fg[i] < 0 or fg[j] < 0:
            return None
        fn[l], fn[i], fn[j] = a, n[i] - a - 2 * fg[j], n[j] - a - 2 * fg[i]
        fg[l] = g[l] - a - fg[i] - fg[j]
        if fg[l] < 0 or fn[i] <= 0 or fn[j] <= 0:
            return None
        return tuple(fn) + tuple(fg)
    tot = n[0] + n[1] + n[2]
    fn, fg = [], []
    for k in range(3):
        i, j = (k + 1) % 3, (k + 2) % 3
        t = tot + 2 * (g[k] - g[i] - g[j])
        u = n[k] - n[i] - n[j] + 2 * g[k]
        if t <= 0 or t % 4 or u < 0 or u % 4:
            return None
        fn.append(t // 4)
        fg.append(u // 4)
    return tuple(fn) + tuple(fg)


def gram_word(h):
    """a word w with Gram data h, or None. Complete: the true parent is always admissible,
    and the trace n_1+n_2+n_3 decreases strictly, so the search terminates."""
    stack = [(h, '')]
    while stack:
        f, path = stack.pop()
        if f[:3] == (1, 1, 1):
            if f[3:] == (0, 0, 0):
                return path[::-1]
            continue
        for l in range(4):
            e = parent_gram(f, l)
            if e is not None:
                stack.append((e, path + str(l)))
    return None


def gram_of(w):
    M = Mw(w)
    c = cols(M)
    return tuple(dot(v, v) for v in c) + (dot(c[1], c[2]), dot(c[0], c[2]), dot(c[0], c[1]))


def canonical_grams(D):
    """(w, Gram data) for the canonical words of length <= D, one per S_3-orbit"""
    out = []
    stack = [('', 0, ROOT)]
    while stack:
        w, k, f = stack.pop()
        out.append((w, f))
        if len(w) == D:
            continue
        for l in (3, 2, 1, 0):
            if l < 3 and l > k:
                continue
            stack.append((w + str(l), max(k, l + 1) if l < 3 else k, child_gram(f, l)))
    return out


def kappa(f):
    n, g = f[:3], f[3:]
    return tuple(sorted(Fr(g[k] ** 2, n[(k + 1) % 3] * n[(k + 2) % 3]) for k in range(3)))


def detG3(f):
    """det of the Gram matrix of the unit vertex vectors: det(M)^2 / (n_1 n_2 n_3)"""
    n, g = f[:3], f[3:]
    d2 = n[0] * n[1] * n[2] + 2 * g[0] * g[1] * g[2] - n[0] * g[0] ** 2 - n[1] * g[1] ** 2 - n[2] * g[2] ** 2
    return Fr(d2, n[0] * n[1] * n[2])


# ------------------------------------------------------------------ B. edge lemma
def section_B(faces):
    good = True
    nsq = 0
    sqgood = True
    for w, f in faces:
        n, g = f[:3], f[3:]
        for k in range(3):
            x = n[(k + 1) % 3] * n[(k + 2) % 3]
            good &= g[k] == math.isqrt(x - 1)          # = ceil(sqrt(x)) - 1
            if math.isqrt(x) ** 2 == x:
                nsq += 1
                sqgood &= n[(k + 1) % 3] == n[(k + 2) % 3]
    check(f"B  edge lemma v_i.v_j = ceil(sqrt(n_i n_j)) - 1 on all {3 * len(faces)} edges of the canonical faces of "
          f"depth <= {max(len(w) for w, _ in faces)}", good)
    check(f"B  edges with n_i n_j a square ({nsq} of them) have n_i = n_j", sqgood)
    good = True
    cnt = 0
    for L in range(0, 9):
        for t in itertools.product('0123', repeat=L):
            w = ''.join(t)
            if w != canon(w):
                continue
            c = cols(Mw(w))
            for i, j in ((0, 1), (0, 2), (1, 2)):
                x = dot(c[i], c[i]) * dot(c[j], c[j])
                if math.isqrt(x) ** 2 == x:
                    cnt += 1
                    good &= sorted(a - b for a, b in zip(c[i], c[j])) == [-1, 0, 1]
    check(f"B  on the {cnt} such edges of depth <= 8 the difference of the two vertices is e_k - e_l", good)
    triples = Counter(tuple(sorted(f[:3])) for _, f in faces)
    check(f"B  the norm triples of all {len(faces)} canonical faces of depth <= {max(len(w) for w, _ in faces)} are "
          "pairwise distinct (Theorem 2.3)", max(triples.values()), 1)
    good = True
    for w, f in faces:
        n, g = f[:3], f[3:]
        sides = [g[k] ** 2 * n[k] for k in range(3)]   # equal entries <=> equal side cosines
        iso = len(set(sides)) < 3
        corners = len(set(w) - {'3'})
        good &= iso == (corners <= 1) and (len(set(sides)) == 1) == (corners == 0)
    check("B  a face is isosceles iff its word uses at most one corner letter, equilateral iff it uses none "
          "(all canonical faces of the same range)", good)


# ------------------------------------------------------------------ C. orbit counts
def section_C(faces):
    for L in range(0, 8):
        brute = len({canon(''.join(t)) for t in itertools.product('0123', repeat=L)})
        check(f"C  number of S_3-orbits of words of length {L} = (4^L + 3*2^L + 2)/6 = {orbits_formula(L)}",
              brute, orbits_formula(L))
    per = Counter(len(w) for w, _ in faces)
    check("C  canonical words of length L number (2^L+1)(2^L+2)/6 for L <= " + str(max(per)),
          all(per[L] == orbits_formula(L) == (2 ** L + 1) * (2 ** L + 2) // 6 for L in per), True)
    sizes = Counter(6 // sum(1 for p in PERM if act(p, w) == w) for w, _ in faces if len(w) == 3)
    check("C  depth 3: orbit sizes 1, 3, 6 occur 1, 7, 7 times (15 orbits of the 64 faces)", dict(sizes), {1: 1, 3: 7, 6: 7})


# ------------------------------------------------------------------ D. classes by the side cosines
def section_D(faces):
    byL = {}
    for w, f in faces:
        if len(w) <= 8:
            byL.setdefault(len(w), []).append((w, f))
    counts = [len({kappa(f) for _, f in byL[L]}) for L in range(8)]
    check("D  distinct side-cosine invariants at depths 0..7 equal the orbit counts 1,2,5,15,51,187,715,2795",
          counts, [orbits_formula(L) for L in range(8)])
    check("D  jointly over depths <= 7: 3771 invariants for 3771 orbits",
          len({kappa(f) for L in range(8) for _, f in byL[L]}), 3771)
    k8 = {}
    for w, f in byL[8]:
        k8.setdefault(kappa(f), []).append(w)
    merged = sorted(sorted(v) for v in k8.values() if len(v) > 1)
    check("D  depth 8: 11050 classes for 11051 orbits", (len(k8), len(byL[8])), (11050, 11051))
    check("D  depth 8: the only merge is 01223100 ~ 03112200", merged, [['01223100', '03112200']])
    dg = [len({detG3(f) for _, f in byL[L]}) for L in range(8)]
    check("D  det G_3 separates the orbits at depths <= 6 and takes 2794 values on the 2795 orbits of depth 7",
          dg, [orbits_formula(L) for L in range(7)] + [2794])
    check("D  depth 3: det G_3 has 15 values, from 1/1764 to 1/98",
          (len({detG3(f) for _, f in byL[3]}), min(detG3(f) for _, f in byL[3]), max(detG3(f) for _, f in byL[3])),
          (15, Fr(1, 1764), Fr(1, 98)))


# ------------------------------------------------------------------ E. complete partner search
def section_E(faces, D):
    top = 4 ** D + 1                      # every squared norm at depth <= D is at most 4^D
    s_tab = [1] * top
    p = 3
    while p * p < top:
        if all(p % q for q in range(3, math.isqrt(p) + 1, 2)):
            q = p * p
            while q < top:
                for x in range(q, top, q):
                    s_tab[x] *= p
                q *= p * p
        p += 2
    divcache = {}

    def divs(m):
        if m not in divcache:
            divcache[m] = [d for d in range(1, m + 1, 2) if m % d == 0]
        return divcache[m]

    found = {}            # canonical w -> list of (canonical partner, N, ratios)
    ntrip = ncand = 0
    for w, f in faces:
        if not w:
            continue
        n, g = f[:3], f[3:]
        s = [s_tab[x] for x in n]
        if s == [1, 1, 1]:
            continue
        for a in itertools.product(divs(s[0]), divs(s[1]), divs(s[2])):
            N = math.lcm(*a)
            if N == 1:
                continue
            P = a[0] * a[1] * a[2]
            for b0 in divs(N):
                if P % b0 or math.gcd(a[0], b0) > 1:
                    continue
                for b1 in divs(N):
                    if (P // b0) % b1 or math.gcd(a[1], b1) > 1:
                        continue
                    b2 = P // (b0 * b1)
                    if N % b2 or math.gcd(a[2], b2) > 1 or math.lcm(b0, b1, b2) != N:
                        continue
                    ntrip += 1
                    b = (b0, b1, b2)
                    m = [n[i] // (a[i] * a[i]) * b[i] * b[i] for i in range(3)]
                    gg = []
                    for k in range(3):
                        i, j = (k + 1) % 3, (k + 2) % 3
                        num = g[k] * b[i] * b[j]
                        if num % (a[i] * a[j]):
                            break
                        gg.append(num // (a[i] * a[j]))
                    if len(gg) < 3:
                        continue
                    if any(gg[k] != math.isqrt(m[(k + 1) % 3] * m[(k + 2) % 3] - 1) for k in range(3)):
                        continue     # the edge lemma is necessary for a face
                    ncand += 1
                    w2 = gram_word(tuple(m) + tuple(gg))
                    if w2 is not None:
                        found.setdefault(w, []).append((canon(w2), N, tuple(Fr(a[i], b[i]) for i in range(3)), w2))
    return found, ntrip, ncand


def report_E(found, D, nfaces, ntrip, ncand):
    check(f"E  search over all {nfaces} canonical faces of depth <= {D} ({ntrip} admissible ratio triples, "
          f"{ncand} Gram matrices passing the edge lemma)", nfaces, sum(orbits_formula(L) for L in range(D + 1)))
    check(f"E  depth <= {D}: no face is congruent to a face of its own orbit through a congruence with N > 1",
          any(c == w for w, v in found.items() for c, _, _, _ in v), False)
    check(f"E  depth <= {D}: every face has at most one partner outside its orbit",
          max((len({c for c, _, _, _ in v}) for v in found.values()), default=0), 1)
    per = {L: Counter() for L in range(1, D + 1)}
    for w, v in found.items():
        for c, N, r, _ in v:
            per[len(w)][N] += 1
    expect = {1: {}, 2: {}, 3: {}, 4: {}, 5: {}, 6: {3: 1}, 7: {3: 1}, 8: {3: 4}, 9: {3: 9}, 10: {3: 20, 35: 1},
              11: {3: 58, 35: 1}, 12: {3: 161, 15: 4, 21: 1, 627: 1}}
    check(f"E  orbits with a partner outside the orbit, by depth 1..{D} and denominator N",
          [dict(per[L]) for L in range(1, D + 1)], [expect[L] for L in range(1, D + 1)])
    lst = {w: sorted((c, N) for c, N, _, _ in v) for w, v in found.items() if len(w) <= 8}
    check("E  the partners of the faces of depth <= 8",
          lst, {'011032': [('30000111', 3)], '0111032': [('300000100', 3)], '01223100': [('03112200', 3)],
                '03112200': [('01223100', 3)], '30000111': [('011032', 3)], '30001022': [('000031000', 3)]})
    pairs = {frozenset((w, c)) for w, v in found.items() for c, _, _, _ in v}
    cum = [sum(1 for pr in pairs if max(map(len, pr)) <= L) for L in range(8, D + 1)]
    same = [sum(1 for pr in pairs if {len(x) for x in pr} == {L}) for L in range(8, D + 1)]
    exp_cum = {8: 2, 9: 5, 10: 11, 11: 27, 12: 67}
    exp_same = {8: 1, 9: 1, 10: 2, 11: 10, 12: 31}
    check(f"E  pairs of non-S_3-related congruent faces with both depths <= 8..{D}", cum,
          [exp_cum[L] for L in range(8, D + 1)])
    check(f"E  same-depth merges at depths 8..{D}", same, [exp_same[L] for L in range(8, D + 1)])
    check("E  up to S_3, the only face of depth <= 6 with a partner is 011032, and its partner is 30000111 (depth 8)",
          {w: [c for c, _, _, _ in v] for w, v in found.items() if len(w) <= 6}, {'011032': ['30000111']})
    check("E  both words of each of these pairs use at least two corner letters (Corollary 3)",
          all(len(set(x) - {'3'}) >= 2 for pr in pairs for x in pr))
    good = True
    for w, v in found.items():
        for c, N, r, w2 in v:
            cs = congruences(w, w2)
            good &= len(cs) == 1 and denom(cs[0][2]) == N and theorem1_ok(w, w2, *cs[0])
    check(f"E  every one of the {sum(len(v) for v in found.values())} partners found: the congruence is unique, "
          "its denominator is the N of the search, and clauses 1 to 4 and 6 of Theorem 1 hold", good)


# ------------------------------------------------------------------ F. infinite families
def F3(rows, d):
    return tuple(tuple(Fr(x, d) for x in r) for r in rows)


def run_family(Q, segs):
    """segs = [(u, u'), (x, y), (v, v')] or longer: blocks alternate with loops.
    Checks Q M_u = M_u' S, S M_x = M_y S for every loop, and that the final state is positive monomial.
    Returns the verdict and the list of states after the blocks."""
    ok = mul(tr(Q), Q) == frm(I3)
    st, states = Q, []
    for k, (x, y) in enumerate(segs):
        if k % 2 == 0:
            st = mul(mul(inv(Mw(y)), st), frm(Mw(x)))
            states.append(st)
        else:
            ok &= mul(st, frm(Mw(x))) == mul(frm(Mw(y)), st)
    return ok and is_pos_monomial(st), states


def build(segs, ns):
    w = wp = ''
    it = iter(ns)
    for k, (x, y) in enumerate(segs):
        if k % 2 == 0:
            w += x
            wp += y
        else:
            e = next(it)
            w += x * e
            wp += y * e
    return w, wp


FAMILIES = {
    'A': (F3([[2, 1, 2], [2, -2, -1], [1, 2, -2]], 3), [('012', '031'), ('0', '0'), ('23100', '12200')]),
    'B': (F3([[2, 2, 1], [2, -1, -2], [1, -2, 2]], 3),
          [('00', '01'), ('1', '0'), ('33122', '22033'), ('1', '0'), ('211', '222')]),
    'C': (F3([[1, 2, 2], [-2, 2, -1], [-2, -1, 2]], 3), [('30001', '000031'), ('2', '2'), ('022', '000')]),
    'D': (F3([[2, 1, 2], [-2, 2, 1], [1, 2, -2]], 3), [('30', '01'), ('2', '2'), ('000121121', '1011320000')]),
    'E': (F3([[2, 2, -1], [2, -1, 2], [-1, 2, 2]], 3), [('', ''), ('3', '3'), ('011202213200', '013101220111')]),
    'F': (F3([[3, 0, -4], [0, 5, 0], [4, 0, 3]], 5), [('01201031', '21001301'), ('2', '2'), ('032222', '030000')]),
    'G': (F3([[11, -10, 2], [10, 10, -5], [2, 5, 14]], 15),
          [('0131330221', '12003130031'), ('2', '2'), ('1121', '1212')]),
    'H': (F3([[14, 2, -5], [-5, 10, -10], [2, 11, 10]], 15),
          [('01', '02'), ('0', '0'), ('112102313002', '22220110311130')]),
    'I': (F3([[17, -30, -6], [6, 10, -33], [30, 15, 10]], 35),
          [('000031020', '2200003220'), ('2', '2'), ('02002', '00220')]),
}
FAMILY_N = {'A': 3, 'B': 3, 'C': 3, 'D': 3, 'E': 3, 'F': 5, 'G': 15, 'H': 15, 'I': 35}
# the states printed in Section 9 of the note, after each block; the last one is T
FAMILY_STATES = {
    'A': [F3([[6, 2, -1], [0, 6, 3], [0, 0, 3]], 6), F3([[0, 0, 9], [1, 0, 0], [0, 3, 0]], 3)],
    'B': [F3([[-1, 3, -1], [2, 0, -1], [1, 0, 4]], 3), F3([[0, 3, -2], [3, 0, 0], [0, 0, 3]], 3),
          F3([[0, 1, 0], [3, 0, 0], [0, 0, 9]], 3)],
    'C': [F3([[3, 0, 0], [0, 3, 0], [-2, 0, 3]], 3), F3([[9, 0, 0], [0, 3, 0], [0, 0, 1]], 3)],
    'D': [F3([[0, 6, 0], [3, -3, 0], [0, -1, 3]], 3), F3([[0, 0, 9], [0, 1, 0], [3, 0, 0]], 3)],
    'E': [F3([[2, 2, -1], [2, -1, 2], [-1, 2, 2]], 3), F3([[1, 0, 0], [0, 0, 9], [0, 3, 0]], 3)],
    'F': [F3([[5, 0, 0], [0, 5, 0], [2, 0, 5]], 5), F3([[25, 0, 0], [0, 5, 0], [0, 0, 1]], 5)],
    'G': [F3([[15, 0, 0], [0, 15, 0], [2, 4, 15]], 15), F3([[15, 0, 0], [0, 9, 0], [0, 0, 25]], 15)],
    'H': [F3([[15, -2, 10], [0, 5, -10], [0, 10, 25]], 15), F3([[25, 0, 0], [0, 15, 0], [0, 0, 9]], 15)],
    'I': [F3([[35, 0, 0], [0, 35, 0], [-6, -4, 35]], 35), F3([[49, 0, 0], [0, 35, 0], [0, 0, 25]], 35)],
}


def section_F():
    for name, (Q, segs) in FAMILIES.items():
        npar = len(segs) // 2
        w0, wp0 = build(segs, (0,) * npar)
        check(f"F  family {name}: {w0} ~ {wp0} through Q_{name} only, of denominator {FAMILY_N[name]}",
              ([c[2] for c in congruences(w0, wp0)] == [Q], denom(Q)), (True, FAMILY_N[name]))
        ok, states = run_family(Q, segs)
        check(f"F  family {name}: Q M_u = M_u' S, S M_x = M_y S for every loop (x, y), final state T positive monomial, "
              "S and T as stated (so the identity holds for every exponent)", ok and states == FAMILY_STATES[name])
        good = True
        for ns in itertools.product(range(3), repeat=npar):
            w, wp = build(segs, ns)
            c = congruences(w, wp)
            good &= kappa(gram_of(w)) == kappa(gram_of(wp)) and canon(w) != canon(wp)
            good &= len(c) >= 1 and denom(c[0][2]) == FAMILY_N[name]
        check(f"F  family {name}: members with exponents 0..2 congruent (side cosines), not S_3-related, "
              f"denominator {FAMILY_N[name]}", good)
    pair = build(FAMILIES['A'][1], (0,))
    check("F  family A: Q_A v_1 = v'_2 / 3, Q_A v_2 = v'_3, Q_A v_3 = 3 v'_1",
          [(p, r) for p, r, _ in congruences(*pair)], [((1, 2, 0), [Fr(1, 3), Fr(1), Fr(3)])])
    segB = FAMILIES['B'][1]
    good = True
    for L in range(10, 16):
        prs = [build(segB, (m, L - 10 - m)) for m in range(L - 9)]
        good &= len({canon(x) for pr in prs for x in pr}) == 2 * (L - 9) and all(len(x) == L for pr in prs for x in pr)
    check("F  family B gives L-9 pairwise disjoint merges at every depth L = 10..15", good)


# ------------------------------------------------------------------ G. irreducibility of family A
def affine_never(X, Y):
    """True iff X + mY is neither positive monomial nor orthogonal for every integer m"""
    cands = {-X[i][j] / Y[i][j] for i in range(3) for j in range(3) if Y[i][j] != 0}
    test = {int(c) for c in cands if c.denominator == 1}
    zero_generic = sum(1 for i in range(3) for j in range(3) if X[i][j] == 0 and Y[i][j] == 0)
    if zero_generic >= 6:
        return False
    for m in test:
        S = tuple(tuple(X[i][j] + m * Y[i][j] for j in range(3)) for i in range(3))
        if is_pos_monomial(S) or mul(tr(S), S) == frm(I3):
            return False
    polys = []
    for i in range(3):
        for j in range(3):
            c0 = sum(X[k][i] * X[k][j] for k in range(3)) - (1 if i == j else 0)
            c1 = sum(X[k][i] * Y[k][j] + Y[k][i] * X[k][j] for k in range(3))
            c2 = sum(Y[k][i] * Y[k][j] for k in range(3))
            if (c0, c1, c2) != (0, 0, 0):
                polys.append((c0, c1, c2))
    if not polys:
        return False
    c0, c1, c2 = polys[0]
    roots = set()
    if c2 != 0:
        disc = c1 * c1 - 4 * c2 * c0
        if disc >= 0:
            sn, sd = math.isqrt(disc.numerator), math.isqrt(disc.denominator)
            if sn * sn == disc.numerator and sd * sd == disc.denominator:
                sq = Fr(sn, sd)
                roots = {(-c1 + sq) / (2 * c2), (-c1 - sq) / (2 * c2)}
    elif c1 != 0:
        roots = {-c0 / c1}
    for m in roots:
        if m.denominator == 1:
            S = tuple(tuple(X[i][j] + m * Y[i][j] for j in range(3)) for i in range(3))
            if mul(tr(S), S) == frm(I3):
                return False
    return True


def section_G():
    QA = FAMILIES['A'][0]
    A_, B_, Ap, Bp = '012', '23100', '031', '12200'
    E = frm(((0, 1, 1), (0, 0, 0), (0, 0, 0)))          # C_0^m = I + mE for every integer m
    mE = frm(((0, -1, -1), (0, 0, 0), (0, 0, 0)))
    zero = frm(((0, 0, 0),) * 3)
    R = mul(mul(inv(Mw(Ap)), QA), frm(Mw(A_)))
    check("G  E^2 = 0 and S_A E = E S_A for S_A = M_031^{-1} Q_A M_012", (mul(E, E) == zero, mul(R, E) == mul(E, R)),
          (True, True))
    states = []
    alpha, alphap = [A_[:i] for i in range(3)], [Ap[:j] for j in range(3)]
    gam, gamp = [B_[:i] for i in range(1, 6)], [Bp[:j] for j in range(1, 6)]
    for u in alpha:
        X0 = mul(QA, frm(Mw(u)))
        for up in alphap:
            if (u, up) != ('', ''):
                states.append((mul(inv(Mw(up)), X0), zero))
        base = mul(inv(Mw(Ap)), X0)
        states.append((base, mul(mE, base)))
        for y in gamp:
            states.append((mul(inv(Mw(y)), base), mul(mul(inv(Mw(y)), mE), base)))
    for up in alphap:
        base = mul(mul(inv(Mw(up)), QA), frm(Mw(A_)))
        states.append((base, mul(base, E)))
        for x in gam:
            states.append((mul(base, frm(Mw(x))), mul(mul(base, E), frm(Mw(x)))))
    states.append((R, mul(R, E)))
    for y in gamp:
        states.append((mul(inv(Mw(y)), R), mul(mul(inv(Mw(y)), R), E)))
    for x in gam:
        states.append((mul(R, frm(Mw(x))), mul(mul(R, E), frm(Mw(x)))))
    for x in gam:
        for y in gamp:
            if (x, y) != (B_, Bp):
                states.append((mul(mul(inv(Mw(y)), R), frm(Mw(x))), zero))
    check("G  the prefix states of (w_n, w'_n) other than the two corners fall into 79 affine pencils X + mY",
          len(states), 79)
    TA = FAMILY_STATES['A'][-1]
    check("G  the two corners: Q_A is not monomial and T_A is not orthogonal",
          (is_pos_monomial(QA), mul(tr(TA), TA) == frm(I3)), (False, False))
    check("G  no pencil is positive monomial or orthogonal for any integer m",
          all(affine_never(X, Y) for X, Y in states), True)
    good = True
    for n in range(8):
        w, wp = build(FAMILIES['A'][1], (n,))
        for i in range(len(w) + 1):
            for j in range(len(wp) + 1):
                if (i, j) in ((0, 0), (len(w), len(wp))):
                    continue
                S = mul(mul(inv(Mw(wp[:j])), QA), frm(Mw(w[:i])))
                good &= not is_pos_monomial(S) and mul(tr(S), S) != frm(I3)
        good &= len(congruences(w, wp)) == 1
    check("G  direct computation of all prefix states for n <= 7, and Q_A is the only congruence", good)


# ------------------------------------------------------------------ H. denominator 3
def section_H():
    rows = [r for r in itertools.product(range(-3, 4), repeat=3) if dot(r, r) == 9]
    mats = [(a, b, c) for a in rows for b in rows for c in rows if dot(a, b) == dot(a, c) == dot(b, c) == 0]
    all3 = {A for A in mats if any(x % 3 for r in A for x in r)}
    check("H  integer matrices A with A A^T = 9 I: 240, of which 192 are not 3 times a signed permutation",
          (len(mats), len(all3)), (240, 192))
    P6 = [pmat(p) for p in PERM]

    def tkey(A):
        return min(mul(mul(P, X), Pq) for P in P6 for Pq in P6 for X in (A, tr(A)))
    types = {}
    for A in all3:
        types.setdefault(tkey(A), []).append(A)
    check("H  8 types under left and right permutations and transposition, of sizes 36,36,36,36,18,18,6,6",
          sorted((len(v) for v in types.values()), reverse=True), [36, 36, 36, 36, 18, 18, 6, 6])

    def farkas(A):
        for z in itertools.product((0, 1), repeat=3):
            if z != (0, 0, 0) and all(sum(A[i][j] * z[i] for i in range(3)) <= 0 for j in range(3)):
                return z
        return None
    witness = {}
    for name in 'ABCDE':
        Q = FAMILIES[name][0]
        witness.setdefault(tkey(tuple(tuple(int(3 * x) for x in r) for r in Q)), []).append(name)
    good = True
    nreal = 0
    for k, v in types.items():
        cert = [farkas(A) for A in v]
        if k in witness:
            good &= all(z is None for z in cert)
            nreal += len(v)
        else:
            good &= all(z is not None for z in cert)
    check("H  every type either has a Farkas vector z in {0,1}^3 with A^T z <= 0 for all its matrices, "
          "or is realised by one of the families A-E", good)
    check("H  4 types with 96 matrices are realised", (len(witness), nreal), (4, 96))
    check("H  the families realise the types: A and B the same, C, D, E one each",
          sorted(sorted(v) for v in witness.values()), [['A', 'B'], ['C'], ['D'], ['E']])
    check("H  the realised types of A, C, D, E have 36, 36, 18, 6 elements",
          [len(types[k]) for k in sorted(witness, key=lambda k: min(witness[k]))], [36, 36, 18, 6])
    half = tuple(tuple(2 - 3 * (i == j) for j in range(3)) for i in range(3))
    check("H  the type of E is the type of the half-turn (2J - 3I)/3 about (1,1,1)",
          tkey(half), tkey(tuple(tuple(int(3 * x) for x in r) for r in FAMILIES['E'][0])))


# ------------------------------------------------------------------ I. further denominators
SPORADIC = [
    ('0010231112222', '0011232220000', 5, (Fr(5), Fr(1), Fr(1, 5))),
    ('01120223111111', '222230001222222', 7, (Fr(1), Fr(1, 7), Fr(7))),
    ('001220011112', '01110122111111111111', 15, (Fr(3, 5), Fr(5), Fr(1, 3))),
    ('012202332010', '000121331' + '1' * 33, 21, (Fr(7), Fr(1, 3), Fr(3, 7))),
    ('0011113101', '00003100002', 35, (Fr(7, 5), Fr(5, 7), Fr(1))),
    ('00012302023001', '222001132003100', 45, (Fr(9, 5), Fr(5, 9), Fr(1))),
    ('0031021232112', '300012000321100', 63, (Fr(1), Fr(7, 9), Fr(9, 7))),
    ('01000121211203', '231201111122' + '1' * 12, 105, (Fr(7, 15), Fr(5), Fr(3, 7))),
    ('013211200110', '01120132' + '2' * 42, 627, (Fr(11, 57), Fr(3, 11), Fr(19))),
]


def section_I():
    for w, wp, N, r in SPORADIC:
        cs = congruences(w, wp)
        ok = len(cs) == 1 and denom(cs[0][2]) == N and tuple(cs[0][1]) == r and theorem1_ok(w, wp, *cs[0])
        check(f"I  {w} (depth {len(w)}) ~ {wp[:24]}{'...' if len(wp) > 24 else ''} (depth {len(wp)}): unique "
              f"congruence, N = {N}, ratios {', '.join(map(str, r))}", ok)
    for w, wp, N, r in SPORADIC:
        if len(primes_of(N)) == 1:
            check(f"I  N = {N} is a prime power and the ratios are N, 1, 1/N", sorted(r), [Fr(1, N), 1, Fr(N)])
    check("I  for N = 15 the ratios 3/5, 5, 1/3 contain no 1 (no vertex keeps its norm)", Fr(1) in SPORADIC[2][3], False)


# ------------------------------------------------------------------ J. exponentially many merges
def compositions(m, least):
    """all tuples of integers >= least with sum m"""
    if m == 0:
        return [()]
    return [(p,) + rest for p in range(least, m + 1) for rest in compositions(m - p, least)]


def exp_pair(parts):
    """the pair with blocks 033 0^k 3 and 303 0^k 3 of lengths p = k + 4 for p in parts"""
    w = '01201' + ''.join('033' + '0' * (p - 4) + '3' for p in parts) + '031032222'
    wp = '21001' + ''.join('303' + '0' * (p - 4) + '3' for p in parts) + '301030000'
    return w, wp


def section_J():
    Q = FAMILIES['F'][0]
    S0 = mul(mul(inv(Mw('21001')), Q), frm(Mw('01201')))
    check("J  S_0 = M_21001^{-1} Q_F M_01201 = [[3/5,-1/5,-1/5],[2/5,6/5,1/5],[2/5,1/5,6/5]]",
          S0, F3([[3, -1, -1], [2, 6, 1], [2, 1, 6]], 5))
    U = mul(mul(inv(Mw('303')), S0), frm(Mw('033')))
    C0, C3 = frm(CM[0]), frm(CM[3])
    check("J  U = M_303^{-1} S_0 M_033 = I + (2/5) e_1 (0,1,1), U C_0 = C_0 U and U C_3 = C_3 S_0",
          (U, mul(U, C0) == mul(C0, U), mul(U, C3) == mul(C3, S0)), (F3([[5, 2, 2], [0, 5, 0], [0, 0, 5]], 5), True, True))
    T = mul(mul(inv(Mw('301030000')), S0), frm(Mw('031032222')))
    check("J  M_301030000^{-1} S_0 M_031032222 = diag(5, 1, 1/5), positive monomial", T, F3([[25, 0, 0], [0, 5, 0], [0, 0, 1]], 5))
    a = [1, 0, 0, 0]
    for m in range(4, 15):
        a.append(a[m - 1] + a[m - 4])
    good_cnt = good_len = good_cong = good_dis = True
    for m in range(0, 15):
        ps = [exp_pair(ks) for ks in compositions(m, 4)]
        good_cnt &= len(ps) == a[m]
        good_len &= all(len(x) == 14 + m for pr in ps for x in pr)
        good_dis &= len({canon(x) for pr in ps for x in pr}) == 2 * len(ps)
        if m <= 10:
            for w, wp in ps:
                cs = congruences(w, wp)
                good_cong &= len(cs) == 1 and cs[0][2] == Q and cs[0][1] == [5, 1, Fr(1, 5)]
    check("J  blocks 033 0^k 3 (k >= 0): the pairs of depth 14 + m number a(m), compositions of m into parts >= 4, "
          "a(m) = a(m-1) + a(m-4) (m = 0..14)", good_cnt)
    check("J  both words of each of these pairs have depth 14 + m", good_len)
    check("J  their 2 a(m) words lie in pairwise different S_3-orbits (m = 0..14)", good_dis)
    check("J  direct recomputation for m <= 10: unique congruence Q_F, ratios 5, 1, 1/5", good_cong)
    check("J  a pair with s blocks has 2 + 3s letters 3 in each word (m = 0..14)",
          all(x.count('3') == 2 + 3 * len(ks) for m in range(15) for ks in compositions(m, 4) for x in exp_pair(ks)))
    good = True
    for L in range(10, 29):
        prs = [build(FAMILIES['A'][1], (L - 8,))]
        prs += [build(FAMILIES['B'][1], (k, L - 10 - k)) for k in range(L - 9)]
        prs += [exp_pair(ks) for ks in compositions(L - 14, 4)] if L >= 14 else []
        good &= len({canon(x) for pr in prs for x in pr}) == 2 * len(prs) == 2 * (L - 8 + (a[L - 14] if L >= 14 else 0))
        good &= all(len(x) == L for pr in prs for x in pr)
    check("J  families A, B and the blocks give L - 8 + a(L - 14) pairwise disjoint merges at every depth L = 10..28", good)


if __name__ == "__main__":
    D = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    if not 8 <= D <= 12:
        sys.exit("the depth bound must lie between 8 and 12")
    faces = canonical_grams(D)
    section_A()
    section_B(faces)
    section_C(faces)
    section_D(faces)
    found, ntrip, ncand = section_E(faces, D)
    report_E(found, D, len(faces), ntrip, ncand)
    section_F()
    section_G()
    section_H()
    section_I()
    section_J()
    print(f"{CHECKS} checks, {FAILS} failures")
    sys.exit(1 if FAILS else 0)
