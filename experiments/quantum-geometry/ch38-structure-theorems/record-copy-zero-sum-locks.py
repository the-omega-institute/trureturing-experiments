#!/usr/bin/env python3
"""Finite checks for the theorem on record copies that cannot be undone
(section 38.7 of Geometric Intuition for Quantum Computing).

A record copy l writes a unit vector e_l(i) next to level i of a system and
thereby multiplies the matrix entry rho_ij by the overlap C_l(i,j).  Reversing
the copy applies the channel of the conjugated vectors.  After M copies have
been written, the copies in a set S are reversed.  A family of copies is locked
if rho comes back for no S except possibly the set of all copies.  The note
record-copy-zero-sum-locks.md shows that a family whose overlaps have modulus
one is locked exactly when no nonempty subfamily of its phase vectors has
product 1, and deduces how long locked families can be.

The program works with integers, exact fractions and exact sums of roots of
unity.  The only floating point numbers are logarithms in the upper bound of
Theorem 3(d).  Some checks use random samples with fixed seeds, and their output
lines say so.

Run from the repository root:
    python3 experiments/quantum-geometry/ch38-structure-theorems/record-copy-zero-sum-locks.py
"""
import random
import sys
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial, gcd, lcm, log, prod

CHECKS = 0
FAILURES = 0


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label, flush=True)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected), flush=True)


def totient(n):
    return sum(gcd(k, n) == 1 for k in range(1, n + 1))


# ---------------------------------------------------------------------------
# Exact arithmetic with m-th roots of unity.  An element is a dictionary
# {exponent mod m: integer}.  It is zero as a complex number if and only if the
# polynomial is divisible by the cyclotomic polynomial of order m.
# ---------------------------------------------------------------------------

def divide(a, b):
    """Quotient and remainder by a monic integer polynomial (low degree first)."""
    a, q = list(a), [0] * max(1, len(a) - len(b) + 1)
    for k in range(len(a) - len(b), -1, -1):
        c = a[k + len(b) - 1]
        q[k] = c
        if c:
            for i, x in enumerate(b):
                a[k + i] -= c * x
    return q, a[:len(b) - 1]


CYCLOTOMIC = {}


def cyclotomic(n):
    if n not in CYCLOTOMIC:
        p = [-1] + [0] * (n - 1) + [1]
        for d in range(1, n):
            if n % d == 0:
                p, _ = divide(p, cyclotomic(d))
        CYCLOTOMIC[n] = p
    return CYCLOTOMIC[n]


def is_zero(x, m):
    v = [0] * m
    for e, c in x.items():
        v[e] += c
    return not any(divide(v, cyclotomic(m))[1]) if any(v) else True


def mul(x, y, m):
    z = {}
    for a, c in x.items():
        for b, d in y.items():
            e = (a + b) % m
            z[e] = z.get(e, 0) + c * d
    return z


def add_to(x, y, factor=1):
    for e, c in y.items():
        x[e] = x.get(e, 0) + factor * c


def conj(x, m):
    return {(-e) % m: c for e, c in x.items()}


def minus(x, y):
    z = dict(x)
    add_to(z, y, -1)
    return z


# ---------------------------------------------------------------------------
# Theorems 1 and 2 on the record channel itself
# ---------------------------------------------------------------------------

BASES = ((1, 2, 2), (2, 1, 2), (2, 2, 1))     # integer vectors of length 3


def write_copy(rho, e, m):
    """Write |i> -> |i> (x) e[i] and trace the record out.  With integer vectors
    of length 3 this multiplies the normalised channel by 9."""
    d = len(rho)
    out = []
    for i in range(d):
        row = []
        for j in range(d):
            s = {}
            for a in range(3):                 # the diagonal blocks of the joint matrix
                add_to(s, mul(mul(e[i][a], rho[i][j], m), conj(e[j][a], m), m))
            row.append(s)
        out.append(row)
    return out


def overlap(e, i, j, m):
    s = {}
    for a in range(3):
        add_to(s, mul(e[i][a], conj(e[j][a], m), m))
    return s


def components(d, edges):
    root = list(range(d))
    for _ in range(d):
        for i, j in edges:
            root[i] = root[j] = min(root[i], root[j])
    return root


def random_record(rng, d, root, m, sharp):
    """Unit vectors (times 3) with entries integer * root of unity."""
    shape = {}
    e = []
    for i in range(d):
        key = root[i] if sharp else i
        if key not in shape:
            shape[key] = (rng.choice(BASES), [rng.randrange(m) for _ in range(3)])
        base, twist = shape[key]
        k = rng.randrange(m)
        e.append([{(k + twist[a]) % m: base[a]} for a in range(3)])
    return e


def channel_checks():
    rng = random.Random(3807)
    pairs = restored = mismatches = lemma = locks = closure = sharp_families = 0
    unsharp_restored = 0
    for trial in range(720):
        d = 1 + trial % 4
        m = 1 + (trial // 4) % 6
        M = (trial // 24) % 5
        support = [(i, j) for i in range(d) for j in range(d)
                   if i != j and rng.random() < (0.25, 0.5, 0.9)[trial % 3]]
        rho = [[{} for _ in range(d)] for _ in range(d)]
        for i in range(d):
            rho[i][i] = {0: rng.randint(1, 5)}
        for i, j in support:
            rho[i][j] = {rng.randrange(m): rng.choice((-3, -2, -1, 1, 2, 3))}
        root = components(d, support)
        copies = [random_record(rng, d, root, m, rng.random() < 0.9) for _ in range(M)]
        # sharpness and phase vectors, read off the overlaps
        phases, all_sharp = [], True
        for e in copies:
            sharp = all(is_zero(minus(mul(overlap(e, i, j, m), conj(overlap(e, i, j, m), m), m),
                                      {0: 81}), m) for i, j in support)
            all_sharp &= sharp
            if sharp:
                chi = []
                for i in range(d):
                    c = overlap(e, i, root[i], m)
                    chi.append([s for s in range(m) if is_zero(minus(c, {s: 9}), m)])
                lemma += any(len(c) != 1 for c in chi)
                chi = [c[0] for c in chi]
                for i in range(d):             # Lemma 1 for all pairs in a component
                    for j in range(d):
                        if root[i] == root[j]:
                            lemma += not is_zero(minus(overlap(e, i, j, m),
                                                       {(chi[i] - chi[j]) % m: 9}), m)
                phases.append(chi)
        written = rho
        for e in copies:
            written = write_copy(written, e, m)
        reversed_copies = [[[conj(x, m) for x in v] for v in e] for e in copies]
        hits = set()

        def visit(l, state, S):
            nonlocal pairs, restored, mismatches
            if l == M:
                scale = 9 ** (M + len(S))
                back = all(is_zero(minus(state[i][j], {k: scale * c for k, c in rho[i][j].items()}), m)
                           for i in range(d) for j in range(d))
                rest = [k for k in range(M) if k not in S]
                want = all_sharp and all(sum(phases[k][i] for k in rest) % m == 0 for i in range(d))
                pairs += 1
                restored += back
                mismatches += back != want
                if back:
                    hits.add(S)
                return
            visit(l + 1, state, S)
            visit(l + 1, write_copy(state, reversed_copies[l], m), S | {l})

        visit(0, written, frozenset())
        everything = frozenset(range(M))
        if all_sharp:
            sharp_families += 1
            subsets = [c for k in range(1, M + 1) for c in combinations(range(M), k)]
            free = not any(all(sum(phases[l][i] for l in T) % m == 0 for i in range(d)) for T in subsets)
            locks += free != (hits <= {everything}) or everything not in hits
            total_one = all(sum(phases[l][i] for l in range(M)) % m == 0 for i in range(d))
            closure += total_one != all(everything - S in hits for S in hits)
        else:
            unsharp_restored += len(hits)
    check("Lemma 1: an overlap table of modulus one on the support is given by one phase vector "
          "(exact roots of unity, random copies)", lemma, 0)
    check("Theorem 1: channel, reversal and partial trace agree with the criterion for %d pairs "
          "(random family, S), %d of them restored, d = 1..4, m = 1..6, M = 0..4" % (pairs, restored), mismatches, 0)
    check("Theorem 2(a): locked means zero-sum free in %d random families of modulus one" % sharp_families, locks, 0)
    check("Theorem 2(b): no reversal restores rho in the other %d random families" % (720 - sharp_families),
          unsharp_restored, 0)
    check("Theorem 2(c): the restoring sets are closed under complements iff the total phase is 1 "
          "(same random families)", closure, 0)


def small_example_checks():
    def f(c, S):
        return prod(abs(x) ** 2 if l in S else x for l, x in enumerate(c))
    check("Theorem 1: |c| <= 1 is needed, c = (2, 1/2) with S empty and c = (2, 1/4) with S = {1} give factor 1",
          (f((Fraction(2), Fraction(1, 2)), ()), f((Fraction(2), Fraction(1, 4)), (0,))), (1, 1))
    counts = [sum((M - bin(b).count("1")) % 4 == 0 for b in range(2 ** M)) for M in range(1, 9)]
    check("quarter turns c = i: number of restoring sets S for M = 1..8", counts, [1, 1, 1, 2, 6, 16, 36, 72])
    check("quarter turns: the number is the sum of the binomials C(M, 4j)",
          counts, [sum(comb(M, j) for j in range(0, M + 1, 4)) for M in range(1, 9)])
    bad = total = closed = 0
    for m in (2, 3, 4, 5):
        for M in range(1, 5):
            for s in product(range(m), repeat=M):
                full = 2 ** M - 1
                R = {b for b in range(2 ** M) if sum(s[l] for l in range(M) if not b >> l & 1) % m == 0}
                shut = all(full ^ b in R for b in R)
                bad += not (shut == (0 in R) == (sum(s) % m == 0)) or full not in R
                total += 1
                closed += shut
    check("Theorem 2(c): all %d ordered qubit families with m = 2..5 and M = 1..4, %d closed under complements"
          % (total, closed), bad, 0)
    signs = (1, 1, -1)
    rho = [[1, 1, 0], [1, 1, 0], [0, 0, 1]]
    check("Theorem 6: on a support graph with an isolated level the sign record (1,1,-1) changes nothing",
          [[signs[i] * signs[j] * rho[i][j] for j in range(3)] for i in range(3)], rho)


# ---------------------------------------------------------------------------
# Finite abelian groups.  An element is an index, a set of elements a bit mask.
# ---------------------------------------------------------------------------

class Group:
    """C_n1 x ... x C_nr, written additively."""

    def __init__(self, ns):
        self.ns = tuple(ns)
        self.size = prod(ns)
        self.elements = list(product(*[range(n) for n in ns]))
        self.index = {e: i for i, e in enumerate(self.elements)}
        self.neg = [self.index[tuple(-x % n for x, n in zip(e, ns))] for e in self.elements]
        self.moves = []
        for g in self.elements:
            ops = []
            for k, a in enumerate(g):
                if a:
                    n, stride = ns[k], prod(ns[k + 1:])
                    low = high = 0
                    for i, e in enumerate(self.elements):
                        if e[k] >= n - a:
                            high |= 1 << i
                        else:
                            low |= 1 << i
                    ops.append((low, a * stride, high, (n - a) * stride))
            self.moves.append(ops)

    def translate(self, mask, g):
        for low, up, high, down in self.moves[g]:
            mask = (mask & low) << up | (mask & high) >> down
        return mask

    def add(self, i, j):
        return self.index[tuple((x + y) % n for x, y, n in zip(self.elements[i], self.elements[j], self.ns))]

    def exponent(self):
        return lcm(*self.ns)


def longest_lock(G, alphabet=None):
    """Greatest length of a zero-sum free family, by breadth-first search over
    the sets of subset sums (the empty sum included)."""
    alphabet = range(1, G.size) if alphabet is None else [g for g in alphabet if g]
    level, length = {1}, 0
    while True:
        following = {S | G.translate(S, g) for S in level for g in alphabet if not S >> G.neg[g] & 1}
        if not following:
            return length
        level, length = following, length + 1


def zero_sum_free_multisets(G, M):
    out = []

    def extend(S, last, seq):
        if len(seq) == M:
            out.append(tuple(seq))
            return
        for g in range(last, G.size):
            if not S >> G.neg[g] & 1:
                extend(S | G.translate(S, g), g, seq + [g])
    extend(1, 1, [])
    return out


def sum_counts(G, seq):
    """For each g the number of index sets with sum g."""
    v = [0] * G.size
    v[0] = 1
    for g in seq:
        w = v[:]
        for i, x in enumerate(v):
            if x:
                w[G.add(i, g)] += x
        v = w
    return v


def steps(R, n):
    """Number of steps R -> R - ceil(R/n) needed to reach 0."""
    t = 0
    while R:
        R -= -(-R // n)
        t += 1
    return t


DAVENPORT = [((1,), 1), ((2,), 2), ((3,), 3), ((4,), 4), ((6,), 6), ((2, 2), 3), ((2, 2, 2), 4),
             ((2, 2, 2, 2), 5), ((3, 3), 5), ((3, 3, 3), 7), ((4, 4), 7), ((2, 4), 5), ((2, 6), 7),
             ((2, 8), 9), ((2, 10), 11), ((3, 6), 8), ((4, 8), 11), ((3, 9), 11), ((5, 5), 9),
             ((2, 2, 4), 6), ((2, 2, 6), 8), ((6, 6), 11)]


def davenport_checks():
    groups = {ns: Group(ns) for ns, _ in DAVENPORT}
    values = {ns: longest_lock(G) + 1 for ns, G in groups.items()}
    check("Theorem 3(c): D(A) for 22 groups by exhaustive search",
          values, dict(DAVENPORT))
    check("Theorem 3(c): for these groups D(A) = 1 + sum(n_i - 1)",
          [ns for ns, D in values.items() if D != 1 + sum(n - 1 for n in ns)], [])
    check("Theorem 3(d): D(A) <= s(|A|, n) <= n + floor(n ln(|A|/n)) for these groups",
          [ns for ns, D in values.items() for n in [groups[ns].exponent()]
           if not D <= steps(groups[ns].size, n) <= n + int(n * log(groups[ns].size / n) + 1e-9)], [])
    check("Theorem 3(d): s(nk, n) <= n + floor(n ln k) for n = 1..60 and k = 1..200",
          [(n, k) for n in range(1, 61) for k in range(1, 201)
           if steps(n * k, n) > n + int(n * log(k) + 1e-9)], [])
    pairs = [(a, b) for a in range(1, 7) for b in range(a, 7) if a * b <= 24]
    check("corollary: phases of orders a and b on a qutrit, longest lock gcd(a,b) + lcm(a,b) - 2 "
          "for %d pairs a <= b <= 6, ab <= 24" % len(pairs),
          [(a, b) for a, b in pairs if longest_lock(Group((a, b))) != gcd(a, b) + lcm(a, b) - 2], [])
    # the lemma behind the rank-two case
    for p in (2, 3):
        G = Group((p, p))
        bad = total = 0
        for s in combinations_with_replacement(range(G.size), 3 * p - 2):
            total += 1
            sums = [{0}] + [set() for _ in range(p)]
            for g in s:
                for k in range(p, 0, -1):
                    sums[k] |= {G.add(x, g) for x in sums[k - 1]}
            bad += not any(0 in sums[k] for k in range(1, p + 1))
        check("Lemma 2 for p = %d: every family of length %d in C_p x C_p has a nonempty subfamily "
              "of length at most p with product 1 (%d multisets)" % (p, 3 * p - 2, total), bad, 0)


def counting_checks():
    bad = families = 0
    minima = []
    for ns, longest in (((2,), 8), ((3,), 7), ((4,), 7), ((5,), 7), ((6,), 8), ((2, 2), 7), ((3, 3), 6),
                        ((2, 4), 6), ((2, 2, 2), 6)):
        G = Group(ns)
        D = 1 + sum(n - 1 for n in ns)
        for M in range(longest + 1):
            least = None
            for s in combinations_with_replacement(range(G.size), M):
                v = sum_counts(G, s)
                bad += any(x and x * 2 ** D < 2 ** (M + 1) for x in v)
                least = v[0] if least is None else min(least, v[0])
                families += 1
            if M >= D - 1:
                minima.append(least == 2 ** (M - D + 1))
    check("Theorem 3(b): each value that occurs occurs at least 2^(M-D+1) times, all %d multisets "
          "in 9 groups" % families, bad, 0)
    check("Theorem 3(b): the minimum 2^(M-D+1) for the value 1 is attained in all %d cases with M >= D-1"
          % len(minima), all(minima), True)
    bad = 0
    for ns, p in (((2, 2), 2), ((4,), 2), ((3,), 3), ((3, 3), 3), ((5,), 5), ((2, 4), 2)):
        G = Group(ns)
        for s in combinations_with_replacement(range(G.size), 1 + sum(n - 1 for n in ns)):
            v = [0] * G.size
            v[0] = 1
            for g in s:
                w = v[:]
                for i, x in enumerate(v):
                    w[G.add(i, g)] -= x
                v = w
            bad += any(x % p for x in v)
    check("proof of Theorem 3(c): a product of 1 + sum(q_i - 1) factors 1 - g vanishes in F_p[A], 6 p-groups",
          bad, 0)


# ---------------------------------------------------------------------------
# Families longer than the per-level count
# ---------------------------------------------------------------------------

def multiplicity_solutions(ns, family):
    """Number of vectors (c_1, c_2, ...) with 0 <= c_i <= mult_i and
    sum c_i g_i = 0 in C_n1 x ... x C_nr.  The family is zero-sum free
    if and only if this number is 1."""
    size = prod(ns)
    strides = [prod(ns[k + 1:]) for k in range(len(ns))]
    v = [0] * size
    v[0] = 1
    for g, mult in family:
        w = [0] * size
        seen = bytearray(size)
        for start in range(size):
            if seen[start]:
                continue
            orbit, x = [], start                # the coset of <g> through start
            while not seen[x]:
                seen[x] = 1
                orbit.append(x)
                coords = [x // st % n for st, n in zip(strides, ns)]
                x = sum((c + a) % n * st for c, a, n, st in zip(coords, g, ns, strides))
            k = len(orbit)
            values = [v[y] for y in orbit]
            if any(values):
                window = sum(values[-j % k] for j in range(mult + 1))
                for i, y in enumerate(orbit):
                    w[y] = window
                    window += values[(i + 1) % k] - values[(i - mult) % k]
        v = w
    return v[0]


def excess_checks():
    out = []
    for m in (1, 2, 3, 4):
        ns = (m, 3 * m, 3 * m, 3 * m, 6 * m)
        g2, g3, g4, g5 = (0, 1, 0, 0, 1), (0, 0, 1, 0, 1), (0, 0, 0, 1, 0), (0, 0, 0, 0, 1)
        g6 = tuple(map(sum, zip(g2, g3, g4, g5)))
        family = [((1, 1, 2, 1, 5), 3 * m - 1), (g2, 3 * m - 1), (g3, 3 * m - 1), (g4, 2 * m - 1),
                  (g5, 2 * m - 1), (g6, 2 * m), (tuple(map(sum, zip(g4, g5))), 2 * m)]
        out.append((sum(k for _, k in family), sum(n - 1 for n in ns), multiplicity_solutions(ns, family)))
    check("Theorem 3(e): length, per-level count and number of zero-sum index vectors of the family in "
          "C_m x C_3m^3 x C_6m for m = 1..4", out, [(17 * m - 5, 16 * m - 5, 1) for m in (1, 2, 3, 4)])
    out = []
    for q in (3, 5, 7):
        r = 2 * q - 2
        basis = [tuple(int(i == j) for j in range(r)) for i in range(r)] + [(1,) * r]
        family = [(a + (y,), 1) for a in basis for y in (1, 1 + q)]
        ns = (2,) * r + (2 * q,)
        out.append((len(family), sum(n - 1 for n in ns), multiplicity_solutions(ns, family)))
    check("Theorem 3(e): the same for the family in C_2^(2q-2) x C_2q, q = 3, 5, 7",
          out, [(4 * q - 2, 4 * q - 3, 1) for q in (3, 5, 7)])
    found = []
    for q in (2, 4, 6):
        r = 2 * q - 2
        basis = [tuple(int(i == j) for j in range(r)) for i in range(r)] + [(1,) * r]
        found.append(multiplicity_solutions((2,) * r + (2 * q,),
                                            [(a + (y,), 1) for a in basis for y in (1, 1 + q)]) > 1)
    check("Theorem 3(e): the same construction is not locked for even q = 2, 4, 6", found, [True] * 3)


# ---------------------------------------------------------------------------
# Theorem 4: cyclic phases
# ---------------------------------------------------------------------------

def cyclic_checks():
    lengths, extremal, long_families, long_bad = [], [], 0, 0
    for m in range(1, 15):
        G = Group((m,))
        lengths.append(longest_lock(G))
        want = [(g,) * (m - 1) for g in range(1, m) if gcd(g, m) == 1] if m > 1 else [()]
        found = zero_sum_free_multisets(G, m - 1)
        extremal.append(sorted(found) == sorted(want) and len(found) == totient(m))
        if 2 <= m <= 12:
            units = [u for u in range(1, m) if gcd(u, m) == 1]
            for M in range(m // 2 + 1, m):
                for s in zero_sum_free_multisets(G, M):
                    long_families += 1
                    long_bad += not any(sum(u * x % m for x in s) < m for u in units)
    check("Theorem 4(a): longest lock of m-th root phases for m = 1..14", lengths, list(range(14)))
    check("Theorem 4(a): the locks of length m-1 are the phi(m) repeated primitive roots, m = 1..14",
          extremal, [True] * 14)
    check("quoted theorem of Savchev and Chen: all %d locked families of length > m/2, m = 2..12"
          % long_families, long_bad, 0)


def margin_checks():
    bad = total = equal = wrong = expected = 0
    for m in range(2, 13):
        for M in range(1, 6 if m < 11 else 5):
            if m % (M + 1) == 0:
                expected += totient(M + 1)
            for s in combinations_with_replacement(range(m), M):
                sums = set()
                for a in s:
                    sums |= {(x + a) % m for x in sums} | {a}
                nearest = min(min(x, m - x) for x in sums)     # arc to 1, in units of 1/m of a turn
                total += 1
                bad += nearest * (M + 1) > m
                if nearest * (M + 1) == m:
                    equal += 1
                    wrong += not (len(set(s)) == 1 and m // gcd(m, s[0]) == M + 1)
    check("Theorem 4(b): some nonempty product lies within 1/(M+1) of a turn from 1, %d families of "
          "m-th roots, m = 2..12" % total, bad, 0)
    check("Theorem 4(b): the %d equality cases are repeated primitive (M+1)-th roots of unity" % equal,
          (wrong, equal), (0, expected))
    rng = random.Random(4)
    Q, bad = 1000003, 0
    for M in range(1, 11):
        for _ in range(60):
            sums = [0]
            for _ in range(M):
                a = rng.randrange(Q)
                sums += [(x + a) % Q for x in sums]
            bad += min(min(x, Q - x) for x in sums[1:]) * (M + 1) >= Q
    check("Theorem 4(b): the inequality is strict for 600 random families of 1000003-rd roots, M = 1..10", bad, 0)
    turns = [(Fraction(3, 5), Fraction(4, 5)), (Fraction(5, 13), Fraction(-12, 13)), (Fraction(-8, 17), Fraction(15, 17)),
             (Fraction(0), Fraction(1)), (Fraction(-1), Fraction(0)), (Fraction(1), Fraction(0))]
    bad = 0
    for M in range(1, 6):
        for _ in range(40):
            size = [Fraction(rng.randint(0, 6), 6) for _ in range(M)]
            c = [(s * x, s * y) for s, (x, y) in zip(size, (rng.choice(turns) for _ in range(M)))]
            for b in range(2 ** M):
                f = (Fraction(1), Fraction(0))
                for l, (x, y) in enumerate(c):
                    g = (size[l] ** 2, 0) if b >> l & 1 else (x, y)
                    f = (f[0] * g[0] - f[1] * g[1], f[0] * g[1] + f[1] * g[0])
                bad += (1 - f[0]) ** 2 + f[1] ** 2 < (1 - prod(size)) ** 2
    check("Theorem 4(c): |1 - f_S| >= 1 - prod |c_l| for all S in 200 random families of rational overlaps", bad, 0)
    # Proposition 5: d levels, phases in units of 1/Q of a turn
    bad = 0
    for r, M in ((2, 4), (2, 9), (3, 8), (2, 5), (1, 6)):
        N = max(n for n in range(1, M + 1) if n ** r <= M)
        for _ in range(40):
            x = [[rng.randrange(Q) for _ in range(r)] for _ in range(M)]
            good = False
            for b in range(1, 2 ** M):
                delta = [0] + [sum(x[l][i] for l in range(M) if b >> l & 1) for i in range(r)]
                if all(min((u - v) % Q, (v - u) % Q) * N < 2 * Q for u in delta for v in delta):
                    good = True
                    break
            bad += not good
    check("Proposition 5: some S other than all copies leaves every phase within 2/N of a turn, "
          "200 random families", bad, 0)


# ---------------------------------------------------------------------------
# Theorem 6 (signs) and Theorem 7 (alphabets)
# ---------------------------------------------------------------------------

def sign_checks():
    def rank(vectors):
        basis = []
        for v in vectors:
            for p in basis:
                v = min(v, v ^ p)
            if v:
                basis.append(v)
        return len(basis)

    bad, counts = 0, []
    for d in (2, 3, 4, 5):
        r = d - 1
        for M in range(1, r + 2):
            locked = 0
            for s in combinations_with_replacement(range(2 ** r), M):
                sums = {0}
                free = True
                for v in s:
                    new = {x ^ v for x in sums}
                    free &= 0 not in new
                    sums |= new
                bad += free != (rank(s) == M)
                locked += free
            if M >= r:
                counts.append(locked)
    check("Theorem 6: sign copies are locked iff linearly independent over F_2, all multisets with "
          "d = 2..5 and M <= d", bad, 0)
    check("Theorem 6: 1, 3, 28, 840 locked families of d-1 sign copies for d = 2, 3, 4, 5, and none of d copies",
          counts, [x for r in range(1, 5)
                   for x in (prod(2 ** r - 2 ** i for i in range(r)) // factorial(r), 0)])


def alphabet_checks():
    def times(u, v):
        return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])

    one = (Fraction(1), Fraction(0))
    phases = []
    for a, b in ((2, 1), (3, 2), (4, 1), (5, 2), (6, 1), (5, 4), (7, 2), (6, 5), (8, 3), (8, 5)):
        p = a * a + b * b
        phases.append((Fraction(a * a - b * b, p), Fraction(2 * a * b, p)))
    check("Theorem 7(d): the ten phases for p = 5, ..., 89 have modulus one",
          {x * x + y * y for x, y in phases}, {1})
    products = [one]
    for z in phases:
        products += [times(q, z) for q in products]
    check("Theorem 7(d): their 1024 subset products are different", len(set(products)), 1024)
    power, hits = one, 0
    for _ in range(300):
        power = times(power, phases[0])
        hits += power == one
    check("Theorem 7(d): ((3+4i)/5)^k is not 1 for k = 1..300", hits, 0)
    table = []
    for z in phases[:4]:
        w = (z[0], -z[1])
        row = {0: one}
        for k in range(1, 4):
            row[k], row[-k] = times(row[k - 1], z), times(row[1 - k], w)
        table.append(row)
    relations = []
    for ks in product(range(-3, 4), repeat=4):
        q = one
        for row, k in zip(table, ks):
            q = times(q, row[k])
        if q == one:
            relations.append(ks)
    check("Theorem 7(d): no relation with exponents |n| <= 3 among the first four phases",
          relations, [(0, 0, 0, 0)])
    # greedy choice from the infinite set of phases exp(2 pi i/k)
    sums, family, k = {Fraction(0)}, [], 1
    while len(family) < 10:
        k += 1
        x = Fraction(1, k)
        if -x % 1 not in sums:
            family.append(x)
            sums |= {(s + x) % 1 for s in sums}
    check("Theorem 7(a): the greedy choice from exp(2 pi i/k), k >= 2, gives a locked family of length 10",
          any(sum(x for l, x in enumerate(family) if b >> l & 1) % 1 == 0 for b in range(1, 2 ** 10)), False)
    rng = random.Random(7)
    bad = smaller = 0
    for trial in range(60):
        G = Group(((12,), (4, 4), (2, 6), (3, 6), (2, 2, 4))[trial % 5])
        X = rng.sample(range(1, G.size), rng.randint(1, 4))
        span, frontier = {0}, [0]
        while frontier:
            frontier = [y for y in {G.add(x, g) for x in frontier for g in X} if y not in span]
            span |= set(frontier)
        a, b = longest_lock(G, X), longest_lock(G, sorted(span))
        bad += a > b
        smaller += a < b
    check("Theorem 7(a): locks over an alphabet X have length at most D(<X>) - 1, 60 random alphabets, "
          "%d of them strictly below" % smaller, bad, 0)


def main():
    channel_checks()
    small_example_checks()
    davenport_checks()
    counting_checks()
    excess_checks()
    cyclic_checks()
    margin_checks()
    sign_checks()
    alphabet_checks()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
