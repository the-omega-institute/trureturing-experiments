#!/usr/bin/env python3
"""Finite checks for the note sums-of-integer-null-vectors.md.

Setting.  A vector of Z^(1+d) is v = (t; x_1, ..., x_d).  B(u, w) = u_0 w_0 -
sum_i u_i w_i and Q(v) = B(v, v).  N_d is the set of future integer null
vectors (t > 0, Q = 0), M_d the set of finite non-empty sums of elements of
N_d, and E_d the set of integer vectors with t > 0, Q >= 0 and Q even.  The
note proves M_d = E_d exactly for d <= 6 and describes E_d minus M_d for
7 <= d <= 11.  Lemma, proposition and theorem numbers refer to the note.

Sections.
 1  Chamber vectors g_k, chamber coordinates (Lemma 9), the walls of P_10 and
    P_11, and every reflection used: integrality, isometry and involution on
    a basis, and the inequality showing that it keeps the future cone.
 2  Every splitting identity of the written proofs (tables I, II, III and
    the relation R), and the case analysis of Propositions 10, 13, 14 and 15
    run as an algorithm on every even chamber point with few generators.
 3  The exact null-vector enumerator against naive enumeration.
 4  Obstructions: Proposition 11 and Proposition 16 as exhaustive finite
    searches, the characteristic vectors of Lemma 12, the families of
    Theorem 4(a), the norm -1 counts of Lemma 17, and the examples of
    Remark 2.
 5  d = 10: the 40 generators of Lemma 18 and the certificate check of
    Theorem 3(a); the splitting of Lemma 19 replayed on sampled points.
 6  d = 11: the 79 generators of Lemma 20 and the certificate check of
    Theorem 3(b); the splitting of Lemma 21 replayed on sampled points.
 7  Brute force from the definitions, with signed permutations and no
    reflections, for d = 1..12 and bounded t, compared with Theorems 1-3,
    and the descriptions by characteristic vectors in Theorem 2(b) and (c).

Membership in M_d is decided by the exact recursion of Lemma 6.  Every
positive answer that a statement relies on comes with an explicit
decomposition into future null vectors that is replayed.  The negative
answers of the recursion are cross-checks only: the note proves every
non-membership by hand.

Not covered: statements for all t and all d (they rest on the written
proofs); the d = 12 data in section 7 is a computation and no theorem.

Standard library only, deterministic (seeded samples), reads no files.
"""
import itertools
import math
import random
import sys
from fractions import Fraction

sys.setrecursionlimit(20000)

N_CHECKS = 0
N_FAIL = 0


def check(claim, got, expected):
    global N_CHECKS, N_FAIL
    N_CHECKS += 1
    if got == expected:
        print('ok   ' + claim)
    else:
        N_FAIL += 1
        print('FAIL %s: got %r, expected %r' % (claim, got, expected))


# ------------------------------------------------------------------ lattice

def B(u, w):
    return u[0] * w[0] - sum(a * b for a, b in zip(u[1:], w[1:]))


def Q(v):
    return B(v, v)


def add(*vs):
    return tuple(map(sum, zip(*vs)))


def sub(u, w):
    return tuple(a - b for a, b in zip(u, w))


def mul(k, v):
    return tuple(k * a for a in v)


def pad(v, d):
    if len(v) > d + 1:
        raise ValueError('vector %r does not fit in dimension %d' % (v, d))
    return tuple(v) + (0,) * (d + 1 - len(v))


def g(d, k):
    """chamber vector g_k of Z^(1+d)"""
    if k == 0:
        return pad((1,), d)
    if k == 1:
        return pad((1, 1), d)
    if k == 2:
        return pad((2, 1, 1), d)
    return pad((3,) + (1,) * k, d)


def unit(d, i):
    e = [0] * (d + 1)
    e[i] = 1
    return tuple(e)


def is_future_null(n):
    return n[0] > 0 and Q(n) == 0


def is_decomposition(D, v):
    return (D is not None and len(D) >= 1 and all(is_future_null(n) for n in D)
            and add(*D) == v)


def characteristic(v):
    return all(a % 2 for a in v)


def canon(v):
    """canonical form under signed permutations of the spatial coordinates"""
    return (v[0],) + tuple(sorted((abs(a) for a in v[1:]), reverse=True))


def canon_map(v):
    idx = sorted(range(1, len(v)), key=lambda i: -abs(v[i]))
    return (v[0],) + tuple(abs(v[i]) for i in idx), idx


def refl(v, r):
    """reflection in r with Q(r) in {-1, -2}: v - 2 B(v, r) / Q(r) * r"""
    c = -2 * B(v, r)
    q = Q(r)
    if c % q:
        raise ValueError('reflection not integral')
    return tuple(a + (c // q) * b for a, b in zip(v, r))


def walls(d):
    """roots whose reflections drive the descent (Lemma 8; Sections 12, 13;
    for d = 12 only to report computed data)"""
    if d == 1:
        return []
    if d == 2:
        return [(1, 1, 1)]
    w = [pad((1, 1, 1, 1), d)]
    if d == 10:
        w.append((3,) + (1,) * 10)
    if d == 11:
        w.append((3,) + (1,) * 11)
    if d == 12:
        w.append((3,) + (1,) * 11 + (0,))
    return w


def descend(v, d):
    w = canon(v)
    rs = walls(d)
    while True:
        for r in rs:
            if B(w, r) < 0:
                w2 = refl(w, r)
                if not (Q(w2) == Q(w) and 0 < w2[0] < w[0]):
                    raise ValueError('descent step failed at %r' % (w,))
                w = canon(w2)
                break
        else:
            return w


# ---------------------------------------------- exact membership (Lemma 6)

def nulls_below(v, bmax, n0max):
    """All future null n with n_0 <= n0max and B(v, n) <= bmax, one in each
    orbit of the stabiliser of v (v canonical: x sorted, non-negative)."""
    d = len(v) - 1
    t = v[0]
    x = v[1:]
    tail = [0] * (d + 1)
    for i in range(d - 1, -1, -1):
        tail[i] = tail[i + 1] + x[i] * x[i]
    for n0 in range(1, n0max + 1):
        base = t * n0
        n = [0] * d

        def rec(i, R, S):
            # final B = base - S - sum_{j>=i} x_j n_j >= base - S - sqrt(R tail_i)
            gap = base - S - bmax
            if gap > 0 and gap * gap > R * tail[i]:
                return
            if i == d:
                if R == 0:
                    yield (n0,) + tuple(n)
                return
            r = math.isqrt(R)
            lo, hi = -r, r
            if i > 0 and x[i] == x[i - 1]:
                hi = min(hi, n[i - 1])
            if x[i] == 0:
                lo = max(lo, 0)
            for a in range(hi, lo - 1, -1):
                n[i] = a
                yield from rec(i + 1, R - a * a, S + x[i] * a)
            n[i] = 0

        yield from rec(0, n0 * n0, 0)


MEMO = {}


def member(v):
    """v canonical with t > 0 and Q(v) >= 0 even.  v is in M iff Q(v) = 0 or
    v - n is in M for a future null n with n_0 < t and B(v, n) <= Q(v)/2."""
    if v in MEMO:
        return MEMO[v] is not None
    q = Q(v)
    if q == 0:
        MEMO[v] = 'null'
        return True
    MEMO[v] = None
    for n in nulls_below(v, q // 2, v[0] - 1):
        if member(canon(sub(v, n))):
            MEMO[v] = n
            return True
    return False


def decompose(v):
    """explicit list of future null vectors with sum v, or None"""
    if Q(v) == 0:
        return [v] if v[0] > 0 else None
    c, idx = canon_map(v)
    if not member(c):
        return None
    nc = MEMO[c]
    n = [nc[0]] + [0] * (len(v) - 1)
    for k, i in enumerate(idx):
        n[i] = -nc[k + 1] if v[i] < 0 else nc[k + 1]
    n = tuple(n)
    return [n] + decompose(sub(v, n))


def replay_memo():
    """every positive answer: v = n + w with n future null and canon(w) a
    positive answer of smaller t; induction on t gives v in M"""
    bad = 0
    for v, c in MEMO.items():
        if c is None:
            continue
        if c == 'null':
            ok = v[0] > 0 and Q(v) == 0
        else:
            w = sub(v, c)
            cw = canon(w)
            ok = (is_future_null(c) and w[0] > 0 and Q(w) >= 0 and cw[0] < v[0]
                  and MEMO.get(cw) is not None)
        bad += not ok
    return bad


# ============================================== 1. chamber and reflections

def section_chamber():
    for d in range(3, 12):
        G = [g(d, k) for k in range(d + 1)]
        check('d=%d: Q(g_0), ..., Q(g_%d) are 1, 0, 2 and 9-k for k >= 3' % (d, d),
              [Q(x) for x in G], [1, 0, 2] + [9 - k for k in range(3, d + 1)])
        check('d=%d: the odd chamber vectors are g_0 and g_k for even k >= 4' % d,
              [k for k in range(d + 1) if sum(G[k]) % 2],
              [k for k in range(d + 1) if k == 0 or (k >= 4 and k % 2 == 0)])

        def acoord(v):
            t, x = v[0], v[1:]
            return ([t - x[0] - x[1] - x[2]] + [x[k] - x[k + 1] for k in range(d - 1)]
                    + [x[d - 1]])
        check('d=%d: the chamber coordinates of g_k are the unit vector e_k (Lemma 9)' % d,
              [acoord(G[k]) for k in range(d + 1)],
              [[int(i == k) for i in range(d + 1)] for k in range(d + 1)])
    G2 = [g(2, k) for k in range(3)]
    check('d=2: the chamber coordinates of g_0, g_1, g_2 are the unit vectors',
          [[v[0] - v[1] - v[2], v[1] - v[2], v[2]] for v in G2],
          [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    r10 = (3,) + (1,) * 10
    check('d=10: B(g_k, (3;1^10)) = c_k = 3,2,4,6,5,4,3,2,1,0 for k <= 9 and -1 for k = 10',
          [B(g(10, k), r10) for k in range(11)], [3, 2, 4, 6, 5, 4, 3, 2, 1, 0, -1])
    r11 = (3,) + (1,) * 11
    check('d=11: B(g_k, (3;1^11)) = c_k for k <= 9, then -1 and -2',
          [B(g(11, k), r11) for k in range(12)], [3, 2, 4, 6, 5, 4, 3, 2, 1, 0, -1, -2])
    check('d=11: B(g_k, g_10) = c_k for k <= 9, Q(g_10) = -1, Q(g_11) = -2, B(g_10, g_11) = -1',
          ([B(g(11, k), g(11, 10)) for k in range(10)], Q(g(11, 10)), Q(g(11, 11)),
           B(g(11, 10), g(11, 11))), ([3, 2, 4, 6, 5, 4, 3, 2, 1, 0], -1, -2, -1))
    cases = [(2, (1, 1, 1), 'R_0'), (3, pad((1, 1, 1, 1), 3), 'R_1')]
    cases += [(d, pad((1, 1, 1, 1), d), 'R_1') for d in range(4, 13)]
    cases += [(10, r10, 'R_2'), (11, r11, 'R_gamma'), (12, r11 + (0,), 'R_gamma')]
    for d, r, name in cases:
        E = [unit(d, i) for i in range(d + 1)]
        try:
            S = [refl(e, r) for e in E]
            iso = all(B(S[i], S[j]) == B(E[i], E[j]) for i in range(d + 1) for j in range(d + 1))
            inv = all(refl(S[i], r) == E[i] for i in range(d + 1))
        except ValueError:
            iso = inv = False
        # t(s v) = t (1 + k r_0) - k <x, rho> with k = -2 r_0 / Q(r) > 0; future
        # cone kept iff (1 + k r_0)^2 > k^2 |rho|^2
        k = Fraction(-2 * r[0], Q(r))
        rho2 = sum(a * a for a in r[1:])
        keeps = k > 0 and (1 + k * r[0]) ** 2 > k * k * rho2
        check('d=%d: %s, reflection in %s with Q=%d, is an integral involutive isometry '
              'that maps the future cone into itself' % (d, name, short(r, True), Q(r)),
              (iso, inv, keeps), (True, True, True))


def short(v, zeros=False):
    """compact (a;b^k,...) notation; trailing zeros shown only if zeros"""
    parts = []
    xs = list(v[1:])
    if not zeros:
        while len(xs) > 1 and xs[-1] == 0:
            xs.pop()
    i = 0
    while i < len(xs):
        j = i
        while j < len(xs) and xs[j] == xs[i]:
            j += 1
        parts.append('%d' % xs[i] if j - i == 1 else '%d^%d' % (xs[i], j - i))
        i = j
    return '(%d;%s)' % (v[0], ','.join(parts))


# ============================================ 2. identities and case analysis

NU = (2, 1, 1, 1, 1)

PIECES = {
    # table I (d <= 6)
    (1,): [(1, 1)],
    (2,): [(1, 1), (1, 0, 1)],
    (3,): [(1, 1), (1, 0, 1), (1, 0, 0, 1)],
    (5,): [(1, 1), (2, 0, 1, 1, 1, 1)],
    (0, 0): [(1, 1), (1, -1)],
    (0, 6): [(1, 1), (1, 0, 1), (2, 0, 0, 1, 1, 1, 1)],
    (6, 6): [(2, 1, 1, 1, 1), (2, 0, 0, 1, 1, 1, 1), (2, 1, 1, 0, 0, 1, 1)],
    # table II (d = 7)
    (1, 7): [(2, 1, 1, 1, 1), (2, 1, 0, 0, 0, 1, 1, 1)],
    (2, 7): [(2, 1, 1, 1, 1), (1, 1), (2, 0, 1, 0, 0, 1, 1, 1)],
    (3, 7): [(2, 1, 1, 1, 1), (1, 1), (1, 0, 1), (2, 0, 0, 1, 0, 1, 1, 1)],
    (5, 7): [(2, 1, 1, 1, 1), (2, 1, 1, 1, 0, 1), (2, 0, 0, 0, 1, 1, 1, 1)],
    (7, 7): [(3, 2, 1, 1, 1, 1, 1, 0), (3, 0, 1, 1, 1, 1, 1, 2)],
    (7, 7, 7): [(1, 1), (3, 0, 2, 1, 1, 1, 1, 1), (5, 2, 1, 2, 2, 2, 2, 2)],
    (0, 0, 7): [(1, 1), (1, 0, 0, 0, 0, 0, 0, -1), (3, 0, 1, 1, 1, 1, 1, 2)],
    (0, 6, 7): [(2, 0, 0, 0, 0, 0, 0, 2), (5, 2, 2, 2, 2, 2, 2, -1)],
    (6, 6, 7): [(1, 1), (1, 0, 0, 0, 0, 0, 0, 1), (7, 2, 3, 3, 3, 3, 3, 0)],
    # table III (d = 8)
    (8, 8, 8, 8): [(1, 1), (11, 3, 4, 4, 4, 4, 4, 4, 4)],
    (8, 8, 8, 8, 8, 8): [(1, 1), (7, 1, 3, 3, 3, 3, 2, 2, 2), (10, 4, 3, 3, 3, 3, 4, 4, 4)],
    (7, 8, 8): [(1, 0, 0, 0, 0, 0, 0, 0, 1), (8, 3, 3, 3, 3, 3, 3, 3, 1)],
    (7, 8, 8, 8, 8): [(1, 1), (3, 0, 2, 1, 1, 1, 1, 1, 0), (11, 4, 3, 4, 4, 4, 4, 4, 4)],
    (1, 8, 8): [(2, 0, 1, 1, 1, 1), (5, 3, 1, 1, 1, 1, 2, 2, 2)],
    (2, 8, 8): [(1, 0, -1), (7, 3, 4, 2, 2, 2, 2, 2, 2)],
    (3, 8, 8): [(2, 1, 1, -1, 0, 0, 0, 0, -1), (7, 2, 2, 4, 2, 2, 2, 2, 3)],
    (5, 8, 8): [(1, 0, 0, 0, 0, -1), (8, 3, 3, 3, 3, 4, 2, 2, 2)],
    (7, 7, 8, 8): [(1, 0, 0, 0, 0, 0, 0, 0, -1), (11, 4, 4, 4, 4, 4, 4, 4, 3)],
    (0, 8): [(2, 1, 1, 1, 1), (2, 0, 0, 0, 0, 1, 1, 1, 1)],
    (6, 8): [(1, 0, 0, 0, 0, 0, 0, 1), (5, 2, 2, 2, 2, 2, 2, 0, 1)],
    (0, 7, 8): [(2, 2), (5, 0, 2, 2, 2, 2, 2, 2, 1)],
    (6, 7, 8): [(1, 0, 0, 0, 0, 0, 0, -1), (8, 3, 3, 3, 3, 3, 3, 3, 1)],
    (0, 8, 8, 8): [(2, 2), (8, 1, 3, 3, 3, 3, 3, 3, 3)],
    (6, 8, 8, 8): [(1, 0, 0, 0, 0, 0, 0, 0, -1), (11, 4, 4, 4, 4, 4, 4, 3, 4)],
    # d = 9: 2 g_8 is in M_9
    (8, 8): [(3,) + (1,) * 9, (3,) + (1,) * 8 + (-1,)],
}


class Exceptional(Exception):
    pass


def piece(key, d):
    key = tuple(sorted(key))
    if key in PIECES:
        return [pad(s, d) for s in PIECES[key]]
    if 4 in key:  # relation R: g_4 = nu + g_0
        k = list(key)
        k.remove(4)
        return [pad(NU, d)] + piece(k + [0], d)
    raise KeyError(key)


def remove(S, *ks):
    S = list(S)
    for k in ks:
        S.remove(k)
    return S


def prop10(S, d):
    """Proposition 10: even multiset of indices in 0..6"""
    out = []
    for k in sorted(S):
        if k in (1, 2, 3, 5):
            out += piece((k,), d)
    odds = sorted(k for k in S if k in (0, 4, 6))
    if len(odds) % 2:
        raise ValueError('odd multiset')
    for i in range(0, len(odds), 2):
        out += piece(odds[i:i + 2], d)
    return out


def prop13(S, d):
    """Proposition 13: even multiset of indices in 0..7"""
    a7 = S.count(7)
    b = sorted(k for k in S if k != 7)
    if a7 == 0:
        return prop10(b, d)
    if a7 % 2 == 0:
        return piece((7, 7), d) * (a7 // 2) + (prop10(b, d) if b else [])
    m = (a7 - 1) // 2
    if not b:
        if m == 0:
            raise Exceptional
        return piece((7, 7, 7), d) + piece((7, 7), d) * (m - 1)
    evens = [k for k in b if k in (1, 2, 3, 5)]
    if evens:
        x = evens[0]
        rest = remove(b, x)
        head = piece((7, x), d)
    else:
        y, z = b[0], b[1]
        rest = remove(b, y, z)
        head = piece((7, y, z), d)
    return head + (prop10(rest, d) if rest else []) + piece((7, 7), d) * m


def eights(a8, d):
    """a8 g_8 for even a8 >= 4, as 4i + 6j"""
    j = 0 if a8 % 4 == 0 else 1
    i = (a8 - 6 * j) // 4
    return piece((8,) * 4, d) * i + piece((8,) * 6, d) * j


def prop14(S, d):
    """Proposition 14: even multiset of indices in 0..8"""
    a8 = S.count(8)
    b = sorted(k for k in S if k != 8)
    if a8 == 0:
        return prop13(b, d)
    if a8 % 2 == 0 and a8 >= 4:                       # case B
        if b != [7]:
            return (prop13(b, d) if b else []) + eights(a8, d)
        if a8 == 4:
            return piece((7, 8, 8, 8, 8), d)
        return piece((7, 8, 8), d) + eights(a8 - 2, d)
    if a8 == 2:                                       # case C
        if not b:
            raise Exceptional
        if b == [7]:
            return piece((7, 8, 8), d)
        evens = [k for k in b if k in (1, 2, 3, 5, 7)]
        if evens:                                     # C1
            x = evens[0]
            rest = remove(b, x)
            if not rest:
                return piece((x, 8, 8), d)
            if rest == [7]:
                if x != 7:
                    return piece((7, 8, 8), d) + piece((x,), d)
                return piece((7, 7, 8, 8), d)
            return piece((x, 8, 8), d) + prop13(rest, d)
        y, z = b[0], b[1]                             # C2
        rest = remove(b, y, z)
        return piece((y, 8), d) + piece((z, 8), d) + (prop10(rest, d) if rest else [])
    y = [k for k in b if k in (0, 4, 6)][0]           # case D
    rest = remove(b, y)
    if a8 == 1:
        if rest == [7]:
            return piece((y, 7, 8), d)
        return piece((y, 8), d) + (prop13(rest, d) if rest else [])
    w = rest + [8] * (a8 - 1)
    if w == [8, 8]:
        return piece((y, 8, 8, 8), d)
    return piece((y, 8), d) + prop14(w, d)


def prop15(S, d):
    """Proposition 15: even multiset of indices in 0..9, d = 9"""
    a9 = S.count(9)
    b = sorted(k for k in S if k != 9)
    tail = [g(d, 9)] * a9
    if not b:
        return tail
    if b == [7]:
        raise Exceptional
    if b == [8, 8]:
        return piece((8, 8), d) + tail
    return prop14(b, d) + tail


def chamber_algorithm(S, d):
    if d <= 6:
        return prop10(S, d)
    return {7: prop13, 8: prop14, 9: prop15}[d](list(S), d)


def chamber_exception(S, d):
    S = tuple(sorted(S))
    if d <= 6:
        return False
    if d == 7:
        return S == (7,)
    if d == 8:
        return S in ((7,), (8, 8))
    return S[0] == 7 and all(k == 9 for k in S[1:])


def name(key):
    c = {}
    for k in key:
        c[k] = c.get(k, 0) + 1
    return '+'.join(('g%d' % k) if m == 1 else ('%dg%d' % (m, k)) for k, m in sorted(c.items()))


def section_identities():
    for key, summands in PIECES.items():
        d = max(max(key), max(len(s) for s in summands) - 1, 1)
        target = add(*[g(d, k) for k in key])
        ss = [pad(s, d) for s in summands]
        check('d=%d: %s = %s is a sum of %d future null vector%s (zero padding keeps it '
              'in every larger d)' % (d, name(key), short(target), len(ss),
                                      's' if len(ss) > 1 else ''),
              (all(is_future_null(s) for s in ss), add(*ss)), (True, target))
    check('d=4: relation R, g_4 = (2;1^4) + g_0 with (2;1^4) future null',
          (is_future_null(NU), add(NU, g(4, 0))), (True, g(4, 4)))
    check('d=1: (1;1) + (1;-1) = 2 g_0 and every even (t;x) with |x| <= t is '
          '((t+x)/2)(1;1) + ((t-x)/2)(1;-1) for t <= 60',
          all(add(mul((t + x) // 2, (1, 1)), mul((t - x) // 2, (1, -1))) == (t, x)
              for t in range(1, 61) for x in range(-t, t + 1) if (t - x) % 2 == 0), True)
    check('every even number >= 4 is 4i + 6j with i, j >= 0 (checked up to 200)',
          all(any(4 * i + 6 * (n - 4 * i) // 6 == n and (n - 4 * i) % 6 == 0
                  for i in range(n // 4 + 1)) for n in range(4, 201, 2)), True)
    # the case analysis as an algorithm
    for d, maxsize in ((3, 9), (4, 8), (5, 8), (6, 8), (7, 8), (8, 7), (9, 7)):
        tested = exc = fails = 0
        multisets = [S for size in range(1, maxsize + 1)
                     for S in itertools.combinations_with_replacement(range(d + 1), size)]
        if d in (8, 9):
            for size in range(0, 3):
                for b in itertools.combinations_with_replacement(range(8), size):
                    for a8 in range(4, 13):
                        for a9 in (range(3) if d == 9 else (0,)):
                            multisets.append(tuple(sorted(b + (8,) * a8 + (9,) * a9)))
        for S in multisets:
            target = add(*[g(d, k) for k in S])
            if Q(target) % 2:
                continue
            tested += 1
            want_exc = chamber_exception(S, d)
            try:
                D = chamber_algorithm(S, d)
                ok = (not want_exc) and is_decomposition(D, target)
            except Exceptional:
                ok = want_exc
                exc += 1
            fails += not ok
        label = {3: 'Proposition 10', 4: 'Proposition 10', 5: 'Proposition 10',
                 6: 'Proposition 10', 7: 'Proposition 13', 8: 'Proposition 14',
                 9: 'Proposition 15'}[d]
        tail = ('at every point' if d <= 6 else
                'except at the %d point%s that the proposition excludes, where it stops'
                % (exc, 's' if exc > 1 else ''))
        check('d=%d: the case analysis of %s, run on %d even chamber points (up to %d '
              'generators%s), returns a valid decomposition %s'
              % (d, label, tested, maxsize, ', and up to 12 copies of g_8' if d >= 8 else '',
                 tail), fails, 0)


# ================================================== 3. enumerator self-test

def section_enumerator():
    def naive(v, bmax, n0max):
        d = len(v) - 1
        out = []
        for n0 in range(1, n0max + 1):
            for y in itertools.product(range(-n0, n0 + 1), repeat=d):
                n = (n0,) + y
                if Q(n) == 0 and B(v, n) <= bmax:
                    out.append(n)
        return out

    rnd = random.Random(7)
    agree = total = 0
    while total < 120:
        d = rnd.choice([1, 2, 3, 4])
        t = rnd.randrange(1, 8)
        x = sorted((rnd.randrange(0, t + 1) for _ in range(d)), reverse=True)
        v = (t,) + tuple(x)
        if Q(v) < 0:
            continue
        bmax = rnd.randrange(0, 14)
        n0max = rnd.randrange(1, 4 if d == 4 else 5)
        got = list(nulls_below(v, bmax, n0max))

        def key(n):
            return (n[0], tuple(sorted((xi, abs(ni) if xi == 0 else ni)
                                       for xi, ni in zip(x, n[1:]))))
        sound = all(is_future_null(n) and B(v, n) <= bmax and n[0] <= n0max for n in got)
        keys = [key(n) for n in got]
        total += 1
        agree += (sound and len(set(keys)) == len(keys)
                  and set(keys) == {key(n) for n in naive(v, bmax, n0max)})
    check('the pruned null-vector enumerator lists exactly one vector in each stabiliser '
          'orbit of the naive enumeration, in 120 sampled cases with d <= 4', agree, total)


# ============================================================ 4. obstructions

def count_perp_norm_minus_one(v):
    """number of integer u with B(u, v) = 0 and Q(u) = -1 (Lemma 17); the
    bound u_0^2 <= |x|^2 / Q(v) makes the count exhaustive"""
    t, x = v[0], v[1:]
    d = len(x)
    xx = sum(a * a for a in x)
    u0max = math.isqrt(xx // Q(v))
    tail = [0] * (d + 1)
    for i in range(d - 1, -1, -1):
        tail[i] = tail[i + 1] + x[i] * x[i]
    count = 0
    for u0 in range(-u0max, u0max + 1):
        target = t * u0

        def rec(i, R, D):
            if (target - D) ** 2 > R * tail[i]:
                return 0
            if i == d:
                return 1 if R == 0 and D == target else 0
            r = math.isqrt(R)
            return sum(rec(i + 1, R - a * a, D + x[i] * a) for a in range(-r, r + 1))
        count += rec(0, u0 * u0 + 1, 0)
    return count


def section_obstructions():
    # Proposition 11 as a finite search: B(g7, n) >= (3 - sqrt 7) n_0, so
    # B(g7, n) = 1 forces n_0 <= 2; the search goes to n_0 <= 6.
    for d in range(7, 15):
        v = canon(g(d, 7))
        found = [n for n in nulls_below(v, 1, 6) if B(v, n) == 1]
        check('d=%d: no future null n with n_0 <= 6 has B(%s, n) = 1 (exhaustive, since '
              'B >= (3 - sqrt 7) n_0 forces n_0 <= 2)' % (d, short(v, True)), found, [])
    # Proposition 16(a): B(p, n) >= (4 - sqrt 14) n_0 forces n_0 <= 3
    for d in range(11, 15):
        p = pad((4, 2) + (1,) * 10, d)
        found = [n for n in nulls_below(canon(p), 1, 6) if B(p, n) == 1]
        check('d=%d: no future null n with n_0 <= 6 has B(%s, n) = 1 (exhaustive, since '
              'B >= (4 - sqrt 14) n_0 forces n_0 <= 3)' % (d, short(p, True)), found, [])
    # Proposition 16(b) and (c): the small values of B(q, n) and B(r, n)
    for d in range(11, 15):
        q = pad((5, 3) + (1,) * 10, d)
        check('d=%d: the only future null n with n_0 <= 4 and B(%s, n) <= 3 is (1;1), with '
              'the value 2' % (d, short(q, True)),
              [(n, B(q, n)) for n in nulls_below(q, 3, 4)], [(pad((1, 1), d), 2)])
    for d in range(12, 15):
        r = pad((4,) + (1,) * 12, d)
        check('d=%d: no future null n with n_0 <= 3 has B(%s, n) <= 2' % (d, short(r, True)),
              list(nulls_below(r, 2, 3)), [])
    # characteristic vectors of Lemma 12 and the mod 8 remark
    wit = [(7, g(7, 7), g(7, 7), 2, 2), (8, g(8, 8), g(8, 7), 1, 2),
           (8, g(8, 8), mul(2, g(8, 8)), 1, 4)]
    wit += [(9, g(9, 9), add(g(9, 7), mul(k, g(9, 9))), 0, 2 + 4 * k) for k in range(6)]
    for d, c, v, qc, qv in wit:
        check('d=%d: c = %s is future and characteristic with Q(c) = %d = 1-d mod 8, '
              'and v = %s has Q(v) = %d and B(c, v) = 2' % (d, short(c), qc, short(v), qv),
              (c[0] > 0, characteristic(c), Q(c), (1 - d - Q(c)) % 8, Q(v), B(c, v)),
              (True, True, qc, 0, qv, 2))
    # Theorem 4(a): the family for d = 1 mod 8
    for d in range(9, 106, 8):
        t = 1
        while t * t < d:
            t += 2
        a, r = divmod(t * t - d, 8)
        c = (t,) + (3,) * a + (1,) * (d - a)
        w = list(c)
        w[-1] -= 1
        w[-2] -= 1
        w = tuple(w)
        vk = [add(w, mul(k, c)) for k in range(6)]
        got = (r, 0 <= a <= d - 2, len(c), Q(c), characteristic(c),
               [(Q(v), B(c, v), v[0] > 0) for v in vk])
        check('d=%d: t=%d, a=%d, c=%s is null and characteristic, and v_k = w + k c has '
              'Q = 2+4k and B(c, v_k) = 2 for k <= 5' % (d, t, a, short(c)),
              got, (0, True, d + 1, 0, True, [(2 + 4 * k, 2, True) for k in range(6)]))
    # searches that confirm hand-proved exceptions (cross-checks)
    tests = [(short(pad((3,) + (1,) * 7, d), True), pad((3,) + (1,) * 7, d))
             for d in range(7, 13)]
    tests += [('(3+3k;(1+k)^7,k,k), k=%d, d=9' % k, add(g(9, 7), mul(k, g(9, 9))))
              for k in range(5)]
    tests += [(short(pad((5, 3) + (1,) * 10, d), True), pad((5, 3) + (1,) * 10, d))
              for d in range(11, 15)]
    tests += [(short(pad((4,) + (1,) * 12, d), True), pad((4,) + (1,) * 12, d))
              for d in range(12, 15)]
    for d, c0 in ((17, (5, 3) + (1,) * 16), (25, (5,) + (1,) * 25)):
        w = c0[:-2] + (0, 0)
        tests += [('the Theorem 4(a) vector v_%d = %s' % (k, short(add(w, mul(k, c0)), True)),
                   add(w, mul(k, c0))) for k in range(3)]
    for label, v in tests:
        check('exhaustive search finds no decomposition of %s into future null vectors '
              '(d=%d, Q=%d)' % (label, len(v) - 1, Q(v)), member(canon(v)), False)
    # Lemma 17: norm -1 vectors in the orthogonal complement
    for d in (11, 12, 13):
        check('d=%d: v^perp has 2(d-7) = %d vectors of norm -1 for v = %s and 2(d-11) = %d '
              'for v = %s' % (d, 2 * (d - 7), short(pad((3,) + (1,) * 7, d), True),
                              2 * (d - 11), short(pad((4, 2) + (1,) * 10, d), True)),
              (count_perp_norm_minus_one(pad((3,) + (1,) * 7, d)),
               count_perp_norm_minus_one(pad((4, 2) + (1,) * 10, d))),
              (2 * (d - 7), 2 * (d - 11)))
    # Remark 2: norm-2 vectors in d = 8, each residue pattern has both kinds
    pairs = [((0, 2), (2, 1, 1, 0, 0, 0, 0, 0, 0), (6, 3, 2, 2, 2, 2, 2, 2, 1)),
             ((0, 6), (4, 3, 1, 1, 1, 1, 1, 0, 0), (4, 2, 2, 1, 1, 1, 1, 1, 1)),
             ((1, 3), (3, 2, 1, 1, 1, 0, 0, 0, 0), (5, 2, 2, 2, 2, 2, 1, 1, 1)),
             ((1, 7), (5, 4, 1, 1, 1, 1, 1, 1, 1), (3, 1, 1, 1, 1, 1, 1, 1, 0))]
    for (tp, k), mem, exc in pairs:
        D = decompose(mem)
        check('d=8: t = %d mod 2 with %d odd x_i: %s = sum of %d future null vectors, while '
              '%s descends to g_7 and so is an exception' % (tp, k, short(mem), len(D or []),
                                                            short(exc)),
              (Q(mem), Q(exc), mem[0] % 2, exc[0] % 2, sum(a % 2 for a in mem[1:]),
               sum(a % 2 for a in exc[1:]), is_decomposition(D, mem), descend(exc, 8)),
              (2, 2, tp, tp, k, k, True, g(8, 7)))


# ===================================================================== 5. d=10

C = [3, 2, 4, 6, 5, 4, 3, 2, 1, 0]


def in_chamber(v, d):
    x = v[1:]
    ok = canon(v) == v and v[0] >= x[0] + x[1] + x[2]
    if d == 10:
        ok = ok and 3 * v[0] >= sum(x)
    if d == 11:
        ok = ok and 3 * v[0] >= sum(x)
    return ok


def base_check(d, HV, parity_odd, bad_vectors, n_mult, n_dist):
    """even sums of at most 3 generators: count, decompose, return table"""
    sums = {}
    nm = 0
    for r in (1, 2, 3):
        for combo in itertools.combinations_with_replacement(range(len(HV)), r):
            if sum(parity_odd[i] for i in combo) % 2:
                continue
            nm += 1
            v = add(*[HV[i] for i in combo])
            sums.setdefault(v, combo)
    check('d=%d: there are %d even multisets of at most three generators, with %d distinct '
          'vectors' % (d, n_mult, n_dist), (nm, len(sums)), (n_mult, n_dist))
    certs = {}
    missing = []
    invalid = 0
    for v in sums:
        D = decompose(v)
        if D is None:
            missing.append(v)
        elif is_decomposition(D, v):
            certs[v] = D
        else:
            invalid += 1
    check('d=%d: each of the %d vectors outside the exceptional list has an explicit '
          'decomposition into future null vectors, replayed in original coordinates'
          % (d, n_dist - len(bad_vectors)), (len(certs), invalid), (n_dist - len(bad_vectors), 0))
    check('d=%d: the vectors without a decomposition are exactly %s, the exceptions proved '
          'by hand' % (d, ', '.join(short(b, True) for b in bad_vectors)),
          sorted(missing), sorted(bad_vectors))
    return certs


def split_replay(d, HV, parity_odd, bad_sets, certs, samples, seed):
    """Lemmas 19 and 21: split a multiset into blocks until at most 3 remain"""
    def is_bad(T):
        return tuple(sorted(T)) in bad_sets

    def split(S):
        S = sorted(S)
        if len(S) <= 3:
            return certs[add(*[HV[i] for i in S])]
        ev = [[i] for i in S if not parity_odd[i]]
        od = [i for i in S if parity_odd[i]]
        blocks = ev + [od[j:j + 2] for j in range(0, len(od), 2)]
        part = None
        if len(S) >= 5:
            good = [b for b in blocks if not is_bad(b)]
            part = good[0] if good else None
        else:
            good = [b for b in blocks if len(b) == 1 and not is_bad(b)]
            if good:
                part = good[0]
            else:
                for b in blocks:
                    if len(b) == 2 and not is_bad(remove(S, *b)):
                        part = b
                        break
        if part is None:  # every block is a bad singleton: split off two equal copies
            for i in S:
                if S.count(i) >= 2:
                    part = [i, i]
                    break
        rest = remove(S, *part)
        if is_bad(part) or is_bad(rest):
            raise ValueError('bad split')
        return split(part) + split(rest)

    rnd = random.Random(seed)
    tested = ok = 0
    while tested < samples:
        size = rnd.randrange(4, 11)
        S = [rnd.randrange(len(HV)) for _ in range(size)]
        if sum(parity_odd[i] for i in S) % 2:
            continue
        tested += 1
        v = add(*[HV[i] for i in S])
        try:
            ok += is_decomposition(split(S), v)
        except (ValueError, KeyError):
            pass
    # also all-bad multisets, the last branch
    extra = [[bs[0]] * m for bs in sorted(bad_sets) if len(bs) == 1 for m in (4, 5, 6, 7)]
    if len(bad_sets) > 1:
        sing = sorted(bs[0] for bs in bad_sets if len(bs) == 1)
        extra += [[sing[0]] * 2 + [sing[1]] * 2, [sing[0]] * 3 + [sing[1]] * 2]
    for S in extra:
        tested += 1
        try:
            ok += is_decomposition(split(S), add(*[HV[i] for i in S]))
        except (ValueError, KeyError):
            pass
    return tested, ok


def section_d10():
    d = 10
    H = [(i, j) for i in range(10) for j in range(C[i] + 1)]
    HV = [add(g(d, i), mul(j, g(d, 10))) for i, j in H]
    check('d=10: Lemma 18 lists 40 generators g_i + j g_10 (0 <= j <= c_i)', len(H), 40)
    check('d=10: every generator lies in the closed future cone and in P_10',
          all(v[0] > 0 and Q(v) >= 0 and in_chamber(v, d) for v in HV), True)
    check('d=10: Q(g_i + j g_10) = Q(g_i) + 2 j c_i - j^2 for every generator',
          all(Q(v) == Q(g(d, i)) + 2 * j * C[i] - j * j for (i, j), v in zip(H, HV)), True)
    rnd = random.Random(10)
    ok = 0
    for _ in range(2000):
        a = [rnd.randrange(4) for _ in range(10)]
        W = sum(c * x for c, x in zip(C, a))
        a10 = rnd.randrange(W + 1)
        rest, parts = a10, []
        for i in range(10):
            for _ in range(a[i]):
                j = min(C[i], rest)
                rest -= j
                parts.append((i, j))
        v = add(*([mul(a[k], g(d, k)) for k in range(10)] + [mul(a10, g(d, 10))]))
        ok += rest == 0 and add(*[HV[H.index(p)] for p in parts]) == v if parts else rest == 0
    check('d=10: the greedy step of Lemma 18 writes 2000 sampled points of P_10 as sums '
          'of generators', ok, 2000)
    # a_0 + ... + a_9 = (t - x_1 - x_2 - x_3) + (x_1 - x_10), read off the vectors
    check('d=10: a_0 + ... + a_9 = 1 for each generator, and only h_{7,0} equals g_7, so g_7 '
          'has the single representation h_{7,0}',
          ([v[0] - v[2] - v[3] - v[10] for v in HV],
           [h for h, v in zip(H, HV) if v == g(d, 7)]), ([1] * 40, [(7, 0)]))
    odd = [sum(v) % 2 for v in HV]
    certs = base_check(d, HV, odd, [g(d, 7)], 6271, 1389)
    bad_sets = {(H.index((7, 0)),)}
    tested, ok = split_replay(d, HV, odd, bad_sets, certs, 400, 1010)
    check('d=10: the splitting of Lemma 19 turns %d even multisets of 4 to 10 generators '
          'into replayed decompositions' % tested, ok, tested)


# ===================================================================== 6. d=11

def section_d11():
    d = 11
    H, A = [], []
    for i in range(10):
        for k in range(C[i] // 2 + 1):
            for j in range(C[i] - 2 * k + 1):
                H.append(('s', i, j, k))
                a = [0] * 12
                a[i], a[10], a[11] = 1, j, k
                A.append(tuple(a))
    oddc = [i for i in range(10) if C[i] % 2]
    for i, l in itertools.combinations_with_replacement(oddc, 2):
        H.append(('p', i, l))
        a = [0] * 12
        a[i] += 1
        a[l] += 1
        a[11] = (C[i] + C[l]) // 2
        A.append(tuple(a))

    def vec(a):
        return add(*[mul(a[k], g(d, k)) for k in range(12)])
    HV = [vec(a) for a in A]
    check('d=11: Lemma 20 lists 69 singles and 10 pairs, 79 generators',
          (sum(h[0] == 's' for h in H), sum(h[0] == 'p' for h in H)), (69, 10))
    check('d=11: every generator satisfies a_10 + 2 a_11 <= sum c_i a_i, lies in the '
          'closed future cone and in P_11',
          all(a[10] + 2 * a[11] <= sum(C[i] * a[i] for i in range(10)) and v[0] > 0
              and Q(v) >= 0 and in_chamber(v, d) for a, v in zip(A, HV)), True)

    def greedy(a):
        copies = []
        for i in range(10):
            copies += [i] * a[i]
        need = a[11]
        groups = []
        for i in [i for i in copies if C[i] % 2 == 0]:
            k = min(C[i] // 2, need)
            need -= k
            groups.append(['s', i, 0, k])
        od = [i for i in copies if C[i] % 2]
        while len(od) >= 2 and need > 0:
            i, l = od.pop(), od.pop()
            full = (C[i] + C[l]) // 2
            if need >= full:
                groups.append(['p', min(i, l), max(i, l)])
                need -= full
            else:
                ki = min((C[i] - 1) // 2, need)
                need -= ki
                kl = min((C[l] - 1) // 2, need)
                need -= kl
                groups += [['s', i, 0, ki], ['s', l, 0, kl]]
        for i in od:
            k = min((C[i] - 1) // 2, need)
            need -= k
            groups.append(['s', i, 0, k])
        rest = a[10]
        for gr in groups:
            if gr[0] == 's':
                j = min(C[gr[1]] - 2 * gr[3], rest)
                rest -= j
                gr[2] = j
        if need or rest:
            return None
        return [tuple(gr) for gr in groups]

    rnd = random.Random(11)
    ok = 0
    for _ in range(3000):
        a = [rnd.randrange(3) for _ in range(10)]
        W = sum(c * x for c, x in zip(C, a))
        k = rnd.randrange(W // 2 + 1)
        j = rnd.randrange(W - 2 * k + 1)
        a = a + [j, k]
        gr = greedy(a)
        ok += gr is not None and all(x in H for x in gr) and (
            tuple(map(sum, zip(*[A[H.index(x)] for x in gr]))) == tuple(a) if gr else a == [0] * 12)
    check('d=11: the greedy argument of Lemma 20 writes 3000 sampled points of P_11 as sums '
          'of generators', ok, 3000)
    p = (4, 2) + (1,) * 10
    q = (5, 3) + (1,) * 10
    X = [g(d, 7), p, q]
    ax = {(0,) * 7 + (1,) + (0,) * 4: 'g7', (0, 1) + (0,) * 9 + (1,): 'p',
          (0, 2) + (0,) * 9 + (1,): 'q'}
    check('d=11: the chamber coordinates of g_7, p = (4;2,1^10), q = (5;3,1^10) are e_7, '
          'e_1+e_11, 2e_1+e_11', [vec(a) for a in ax], X)
    check('d=11: every generator has one or two units among a_0..a_9 (two exactly for pairs)',
          [sum(a[:10]) for a in A], [1] * 69 + [2] * 10)
    reps = {}
    for r in (1, 2):
        for combo in itertools.combinations_with_replacement(range(len(A)), r):
            s = tuple(map(sum, zip(*[A[i] for i in combo])))
            if s in ax:
                reps.setdefault(ax[s], []).append([H[i] for i in combo])
    check('d=11: g_7, p and q have the single representations {g_7}, {g_1+g_11} and '
          '{g_1, g_1+g_11} (exhaustive, since they need at most two generators)', reps,
          {'g7': [[('s', 7, 0, 0)]], 'p': [[('s', 1, 0, 1)]],
           'q': [[('s', 1, 0, 0), ('s', 1, 0, 1)]]})
    odd = [sum(v) % 2 for v in HV]
    check('d=11: g_7, g_1+g_11 and g_1 are even generators',
          [odd[H.index(h)] for h in (('s', 7, 0, 0), ('s', 1, 0, 1), ('s', 1, 0, 0))], [0, 0, 0])
    certs = base_check(d, HV, odd, X, 46268, 9941)
    bad_sets = {(H.index(('s', 7, 0, 0)),), (H.index(('s', 1, 0, 1)),),
                tuple(sorted((H.index(('s', 1, 0, 0)), H.index(('s', 1, 0, 1)))))}
    tested, ok = split_replay(d, HV, odd, bad_sets, certs, 400, 1111)
    check('d=11: the splitting of Lemma 21 turns %d even multisets of 4 to 10 generators '
          'into replayed decompositions' % tested, ok, tested)


# =========================================================== 7. brute force

def sorted_vectors(d, t):
    def rec(i, mx, R, cur):
        if i == d:
            yield tuple(cur)
            return
        for a in range(min(mx, math.isqrt(R)), -1, -1):
            cur.append(a)
            yield from rec(i + 1, a, R - a * a, cur)
            cur.pop()
    return rec(0, t, t * t, [])


def predicted_exception(v, d):
    if d <= 6:
        return False
    nf = descend(v, d)
    if d == 7:
        return nf == g(7, 7)
    if d == 8:
        return nf in (g(8, 7), mul(2, g(8, 8)))
    if d == 9:
        k = (nf[0] - 3) // 3
        return k >= 0 and nf == add(g(9, 7), mul(k, g(9, 9)))
    if d == 10:
        return nf == g(10, 7)
    if d == 11:
        return nf in (g(11, 7), (4, 2) + (1,) * 10, (5, 3) + (1,) * 10)
    raise ValueError(d)


def characteristic_partner(v, qc):
    """a characteristic c with c_0 > 0, Q(c) = qc >= 0 and B(c, v) = 2, or None.
    Exhaustive: 2 = B(c, v) >= c_0 (t - |x|) gives c_0 <= 2 (t + |x|) / Q(v)."""
    d, t, x = len(v) - 1, v[0], v[1:]
    tail = [0] * (d + 1)
    for i in range(d - 1, -1, -1):
        tail[i] = tail[i + 1] + x[i] * x[i]
    c = [0] * d

    def rec(i, R, S):
        gap = S - 2
        if R < d - i or (gap > 0 and gap * gap > R * tail[i]):
            return False
        if i == d:
            return R == 0 and S == 2
        r = math.isqrt(R)
        lo, hi = -r, r
        if i > 0 and x[i] == x[i - 1]:
            hi = min(hi, c[i - 1])
        if x[i] == 0:
            lo = 1
        if hi % 2 == 0:
            hi -= 1
        for a in range(hi, lo - 1, -2):
            c[i] = a
            if rec(i + 1, R - a * a, S - x[i] * a):
                return True
        return False
    for c0 in range(1, 4 * t // Q(v) + 1, 2):
        if c0 * c0 >= qc and rec(0, c0 * c0 - qc, t * c0):
            return (c0,) + tuple(c)
    return None


BRUTE = {1: (40, 440, 0), 2: (30, 2075, 0), 3: (20, 2692, 0), 4: (18, 5384, 0),
         5: (18, 12908, 0), 6: (20, 48379, 0), 7: (18, 49898, 67), 8: (15, 26334, 212),
         9: (14, 24491, 453), 10: (13, 20136, 399), 11: (13, 25700, 669)}


def section_brute():
    for d in range(1, 12):
        T, n_exp, x_exp = BRUTE[d]
        n = nx = mism = 0
        extra_bad = 0
        for t in range(1, T + 1):
            for x in sorted_vectors(d, t):
                v = (t,) + x
                if Q(v) % 2:
                    continue
                n += 1
                m = member(v)
                nx += not m
                mism += (not m) != predicted_exception(v, d)
                if d == 7:
                    extra_bad += (not m) != (Q(v) == 2 and characteristic(v))
                if d == 8 and not m:
                    extra_bad += not (Q(v) == 2 or (Q(v) == 4 and all(a % 4 == 2 for a in v)))
                if d == 8 and m and Q(v) == 4:
                    extra_bad += all(a % 4 == 2 for a in v)
                if d == 9 and not m:
                    extra_bad += Q(v) % 4 != 2
        what = {7: 'Theorem 2(a), also in the form Q = 2 with all coordinates odd',
                8: 'Theorem 2(b), also the congruence form of the norm-4 orbit',
                9: 'Theorem 2(c), and every exception has Q = 2 mod 4',
                10: 'Theorem 3(a)', 11: 'Theorem 3(b)'}.get(d, 'Theorem 1(b)')
        check('d=%d, t <= %d: membership of all %d even classes under signed permutations '
              'agrees with %s; %d are exceptions' % (d, T, n_exp, what, x_exp),
              (n, nx, mism, extra_bad), (n_exp, x_exp, 0, 0))
    for d, qc, text in ((8, 1, 'some characteristic c in the future cone has Q(c) = 1 and '
                               'B(c, v) = 2'),
                        (9, 0, 'Q(v) = 2 mod 4 and some characteristic future null c has '
                               'B(c, v) = 2')):
        T = BRUTE[d][0]
        n = nx = mism = 0
        for t in range(1, T + 1):
            for x in sorted_vectors(d, t):
                v = (t,) + x
                q = Q(v)
                if q % 2 or q == 0:
                    continue
                n += 1
                found = False
                if d == 8 or q % 4 == 2:
                    c = characteristic_partner(v, qc)
                    found = c is not None
                    if found and not (characteristic(c) and c[0] > 0 and Q(c) == qc
                                      and B(c, v) == 2):
                        mism += 1
                nx += found
                mism += found == member(v)
        check('d=%d, t <= %d: v with Q(v) > 0 even is an exception exactly when %s (%d '
              'exceptions)' % (d, T, text, BRUTE[d][2]), (nx, mism), (BRUTE[d][2], 0))
    d, T = 12, 11
    nf = {}
    nx = 0
    for t in range(1, T + 1):
        for x in sorted_vectors(d, t):
            v = (t,) + x
            if Q(v) % 2 == 0 and not member(v):
                nx += 1
                w = descend(v, 12)
                nf[w] = nf.get(w, 0) + 1
    expect = [(3, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0), (4, 2) + (1,) * 10 + (0,),
              (4,) + (1,) * 12, (8, 4) + (2,) * 11, (5, 3) + (1,) * 10 + (0,),
              (8, 3, 3) + (2,) * 10]
    check('d=12, t <= 11 (computed only): the %d exception classes descend to the six '
          'points %s with norms 2, 2, 4, 4, 6, 6' % (452, ', '.join(short(e, True) for e in expect)),
          (nx, sorted(nf), sorted(Q(w) for w in nf)), (452, sorted(expect), [2, 2, 4, 4, 6, 6]))
    npos = sum(c is not None for c in MEMO.values())
    check('all %d positive answers of the membership recursion replay as v = n + w with n '
          'future null and w a positive answer of smaller t' % npos, replay_memo(), 0)


# ============================================================================

def main():
    sections = [('section 1', section_chamber), ('section 2', section_identities),
                ('section 3', section_enumerator), ('section 4', section_obstructions),
                ('section 5', section_d10), ('section 6', section_d11),
                ('section 7', section_brute)]
    for label, fn in sections:
        try:
            fn()
        except Exception as e:  # report instead of crashing
            check('%s runs to the end' % label, repr(e), 'no exception')
    print('%d checks, %d failures' % (N_CHECKS, N_FAIL))
    sys.exit(1 if N_FAIL else 0)


if __name__ == '__main__':
    main()
