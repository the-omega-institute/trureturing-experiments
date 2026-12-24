"""Finite replay for fixed-cell-square-rule.md.

Labels are 0, ..., n-1.  A cell is an ordered pair (i, j), stored as the number n*i + j.  An edge is
an unordered pair of different labels.  A permutation p of the cells is compatible with a permutation
s of the labels if p(i, j) is (s(i), s(j)) or (s(j), s(i)) for all i, j.

  square rule   the fixed cells of p are exactly the pairs of fixed labels of s
  count rule    the number of fixed cells of p is the square of the number of fixed labels of s
  R             edges whose two labels are fixed by s and whose two cells are exchanged by p
  T             edges whose two labels are exchanged by s and whose two cells are fixed by p

  Part 1   the definition and Lemma A
  Part 2   Theorem 1: the deviation, all compatible pairs on at most 5 labels
  Part 3   Theorem 2: the hypothesis p^N = 1
  Part 4   Theorem 3: the exact order of p
  Part 5   Theorems 4 and 5: group actions
  Part 6   Theorem 6: all powers of one permutation
  Part 7   Theorem 7: a fixed label permutation and a single power
  Part 8   Theorem 8 and Corollary 9: distribution, and the numbers for odd order
  Part 9   the 8 x 8 table of the book

Permutations are lists of values and are composed and iterated directly.  Standard library only,
integers only, no input.  Nothing is random: the larger pairs of Part 6 come from a fixed sequence.

Run:
    python3 experiments/quantum-geometry/ch38-structure-theorems/fixed-cell-square-rule.py
"""

import itertools
import sys
from collections import Counter, defaultdict
from math import comb, factorial, isqrt, lcm

FAILURES = 0
CHECKS = 0


def check(label, got, expected):
    global FAILURES, CHECKS
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


# ---------------------------------------------------------------------------
# Permutations, cells and edges
# ---------------------------------------------------------------------------

def compose(a, b):
    """first b, then a"""
    return tuple([a[x] for x in b])


def inverse(a):
    r = [0] * len(a)
    for x, y in enumerate(a):
        r[y] = x
    return tuple(r)


def cycle_lengths(p):
    seen = [False] * len(p)
    out = []
    for x in range(len(p)):
        if not seen[x]:
            length = 0
            while not seen[x]:
                seen[x] = True
                x = p[x]
                length += 1
            out.append(length)
    return out


def order(p):
    return lcm(*cycle_lengths(p))


def number_fixed(p):
    return sum(x == y for x, y in enumerate(p))


def square(s):
    """the permutation (i, j) -> (s(i), s(j)) of the cells"""
    n = len(s)
    return [n * a + b for a in s for b in s]


def reversal(n):
    return [n * j + i for i in range(n) for j in range(n)]


def edges(n):
    return list(itertools.combinations(range(n), 2))


def reverse_on(p, chosen):
    """p, with the two values above each chosen edge exchanged"""
    n = isqrt(len(p))
    q = list(p)
    for i, j in chosen:
        a, b = n * i + j, n * j + i
        q[a], q[b] = q[b], q[a]
    return q


def compatible_over(s):
    """all compatible p over s: one binary choice per edge"""
    n = len(s)
    E = edges(n)
    base = square(s)
    for bits in range(1 << len(E)):
        yield reverse_on(base, [e for k, e in enumerate(E) if bits >> k & 1])


def is_compatible(p, s):
    n = len(s)
    return sorted(p) == list(range(n * n)) and all(
        p[n * i + j] in (n * s[i] + s[j], n * s[j] + s[i]) for i in range(n) for j in range(n))


def fixed_cells(p):
    return [x for x, y in enumerate(p) if x == y]


def square_cells(s):
    """the pairs of fixed labels, straight from the definition"""
    n = len(s)
    return [n * i + j for i in range(n) for j in range(n) if s[i] == i and s[j] == j]


def edge_orbits(s):
    seen, out = set(), []
    for e in edges(len(s)):
        if e not in seen:
            orbit, x = [], e
            while x not in seen:
                seen.add(x)
                orbit.append(x)
                x = tuple(sorted((s[x[0]], s[x[1]])))
            out.append(orbit)
    return out


def twist(p, orbit):
    """0 if p^l fixes the cells above the orbit of l edges, 1 if it exchanges them"""
    n = isqrt(len(p))
    i, j = orbit[0]
    x = c = n * i + j
    for _ in orbit:
        x = p[x]
    return {c: 0, n * j + i: 1}[x]


def partitions(n, largest=None):
    largest = n if largest is None else largest
    if n == 0:
        yield ()
    for k in range(min(n, largest), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def permutation_of_type(parts):
    s = []
    for k in parts:
        start = len(s)
        s += [start + (t + 1) % k for t in range(k)]
    return tuple(s)


# ---------------------------------------------------------------------------
# Part 1  the definition and Lemma A
# ---------------------------------------------------------------------------

good = True
for n in range(0, 3):
    for s in itertools.permutations(range(n)):
        listed = sorted(p for p in itertools.permutations(range(n * n)) if is_compatible(p, s))
        good &= listed == sorted(map(tuple, compatible_over(s)))
for n in range(2, 4):
    for s in itertools.permutations(range(n)):
        choices = [sorted({n * s[i] + s[j], n * s[j] + s[i]}) for i in range(n) for j in range(n)]
        listed = sorted(p for p in itertools.product(*choices) if len(set(p)) == n * n)
        good &= listed == sorted(map(tuple, compatible_over(s)))
check("Lemma A(d): on n <= 3 labels the permutations that satisfy the definition are one binary choice per edge",
      good, True)

PAIRS3 = [(tuple(p), s) for s in itertools.permutations(range(3)) for p in compatible_over(s)]
PSET3 = set(PAIRS3)
tau3 = reversal(3)
check("Lemma A(a),(b): on 3 labels p determines s and commutes with the reversal",
      (len({p for p, s in PAIRS3}), all(compose(p, tau3) == compose(tau3, p) for p, s in PAIRS3)),
      (len(PAIRS3), True))
check("Lemma A(c): the 48 compatible pairs on 3 labels are closed under products and inverses",
      (len(PAIRS3),
       all((compose(p, q), compose(s, t)) in PSET3 for p, s in PAIRS3 for q, t in PAIRS3),
       all((inverse(p), inverse(s)) in PSET3 for p, s in PAIRS3)),
      (48, True, True))

# ---------------------------------------------------------------------------
# Part 2  Theorem 1, all compatible pairs on at most 5 labels
# ---------------------------------------------------------------------------

# TABLE[n][order of p] = [pairs with the count rule, pairs without, pairs without the square rule]
TABLE = {}
DIST = {}          # DIST[s] = Counter of (number of fixed cells)
ODD = defaultdict(int)          # number of compatible p of odd order over s
SQUARE_RULE = defaultdict(int)  # number of compatible p over s with the square rule
ODD_VALUES = defaultdict(set)   # n -> numbers of fixed cells for odd order

for n in range(0, 6):
    table = defaultdict(lambda: [0, 0, 0])
    criterion = deviation = no_two_cycle = odd_order = count_criterion = True
    for s in itertools.permutations(range(n)):
        f = number_fixed(s)
        target = square_cells(s)
        E = edges(n)
        still = [(n * i + j, n * j + i) for i, j in E if s[i] == i and s[j] == j]
        swapped = [n * i + j for i, j in E if s[i] == j and s[j] == i]
        dist = Counter()
        for p in compatible_over(s):
            fix = fixed_cells(p)
            R = sum(p[a] == b for a, b in still)
            T = sum(p[a] == a for a in swapped)
            rule = fix == target
            criterion &= rule == (R == 0 and T == 0)
            deviation &= len(fix) == f * f - 2 * R + 2 * T
            holds = len(fix) == f * f
            count_criterion &= holds == (R == T)
            lengths = cycle_lengths(p)
            N = lcm(*lengths)
            if 2 not in lengths:
                no_two_cycle &= rule
            if N % 2:
                odd_order &= rule
                ODD[s] += 1
                ODD_VALUES[n].add(len(fix))
            SQUARE_RULE[s] += rule
            dist[len(fix)] += 1
            row = table[N]
            row[0 if holds else 1] += 1
            row[2] += not rule
        DIST[s] = dist
    TABLE[n] = {N: tuple(row) for N, row in sorted(table.items())}
    total = sum(a + b for a, b, c in TABLE[n].values())
    check("Theorem 1, n = %d, number of pairs %d: square rule iff R and T are empty; deviation -2|R|+2|T|; count rule iff "
          "|R| = |T|; no 2-cycle, and in particular odd order, gives the square rule" % (n, total),
          (total, criterion, deviation, count_criterion, no_two_cycle, odd_order),
          (factorial(n) * 2 ** comb(n, 2), True, True, True, True, True))


def split(n):
    """pairs of odd order; of even order without and with the count rule"""
    odd = sum(a + b for N, (a, b, c) in TABLE[n].items() if N % 2)
    bad = sum(b for N, (a, b, c) in TABLE[n].items() if N % 2 == 0)
    ok = sum(a for N, (a, b, c) in TABLE[n].items() if N % 2 == 0)
    return odd, bad, ok


check("numbers of pairs on 2, 3, 4, 5 labels: (odd order; even order without the count rule; even order with it)",
      [split(n) for n in (2, 3, 4, 5)],
      [(1, 2, 1), (9, 19, 20), (129, 399, 1008), (7425, 40703, 74752)])

s = (0, 1)
p = [0, 2, 1, 3]
check("smallest failure: on 2 labels s = 1 and p = ((0,1) (1,0)) have order 2 and 2 fixed cells instead of 4",
      (is_compatible(p, s), order(p), number_fixed(p), number_fixed(s) ** 2), (True, 2, 2, 4))

s = (0, 1, 3, 2)
p = reverse_on(square(s), [(0, 1), (2, 3)])
check("on 4 labels with s = (2 3): the count rule holds with 4 fixed cells, |R| = |T| = 1, and the square rule fails",
      (is_compatible(p, s), [divmod(c, 4) for c in fixed_cells(p)], number_fixed(s) ** 2, fixed_cells(p) == square_cells(s)),
      (True, [(0, 0), (1, 1), (2, 3), (3, 2)], 4, False))

s = (1, 2, 3, 0)
p = square(s)
check("p = s x s for a 4-cycle s has order 4 and no 2-cycle, so 'no 2-cycle' is weaker than 'odd order'",
      (order(p), sorted(set(cycle_lengths(p)))), (4, [4]))

# ---------------------------------------------------------------------------
# Part 3  Theorem 2: the hypothesis p^N = 1
# ---------------------------------------------------------------------------

for n in range(2, 6):
    forced_square = [N for N in range(0, 61) if not any(row[2] for m, row in TABLE[n].items() if N % m == 0)]
    forced_count = [N for N in range(0, 61) if not any(row[1] for m, row in TABLE[n].items() if N % m == 0)]
    check("Theorem 2, n = %d, 0 <= N <= 60: p^N = 1 forces the square rule iff N is odd, and the same for the "
          "count rule" % n, (forced_square, forced_count), (list(range(1, 61, 2)),) * 2)
check("Theorem 2: on 0 and 1 labels every pair satisfies the square rule",
      [sum(row[2] for row in TABLE[n].values()) for n in (0, 1)], [0, 0])

# ---------------------------------------------------------------------------
# Part 4  Theorem 3: the exact order of p
# ---------------------------------------------------------------------------


def prime_powers(m):
    out, q = [], 2
    while m > 1:
        pe = 1
        while m % q == 0:
            m //= q
            pe *= q
        if pe > 1:
            out.append(pe)
        q += 1
    return out


def two_part(N):
    a = 0
    while N % 2 == 0:
        N //= 2
        a += 1
    return a, N


def mu(N):
    a, m = two_part(N)
    w = sum(prime_powers(m))
    return 2 + w if a == 1 else 2 + max(1, w) if a == 2 else 2 + 2 ** (a - 1) + w


for n in range(2, 6):
    check("Theorem 3(a), n = %d, all pairs: the orders without the count rule are the even N with mu(N) <= n, and the "
          "same for the square rule" % n,
          ([N for N, row in TABLE[n].items() if row[1]], [N for N, row in TABLE[n].items() if row[2]]),
          ([N for N in range(2, 61, 2) if mu(N) <= n],) * 2)


def orders_by_type(n):
    """orders of all compatible p, and of those without the count rule, from the orbits of s on edges.

    By Lemma B the order depends only on which pairs (length l, twist) occur."""
    everything, failing = set(), set()
    for parts in partitions(n):
        s = permutation_of_type(parts)
        sq = square(s)
        orbits = edge_orbits(s)
        lengths = sorted({len(O) for O in orbits if len(O) > 1})
        still = sum(len(O) == 1 and twist(sq, O) == 0 for O in orbits)
        swapped = sum(len(O) == 1 and twist(sq, O) == 1 for O in orbits)
        small = [(x != y, 2 if x or y < swapped else 1) for x in range(still + 1) for y in range(swapped + 1)]
        for some in itertools.product((1, 2), repeat=len(lengths)):
            base = lcm(order(s), *[l * t for l, t in zip(lengths, some)])
            for fails, factor in small:
                N = lcm(base, factor)
                everything.add(N)
                if fails:
                    failing.add(N)
    return everything, failing


BY_TYPE = {n: orders_by_type(n) for n in range(2, 15)}
check("the computation from edge orbits gives the same orders as the enumeration of all pairs for n = 2, 3, 4, 5",
      [(sorted(BY_TYPE[n][0]), sorted(BY_TYPE[n][1])) for n in (2, 3, 4, 5)],
      [(sorted(TABLE[n]), [N for N, row in TABLE[n].items() if row[1]]) for n in (2, 3, 4, 5)])
check("Theorem 3(a) for n = 2..14 from edge orbits: the orders without the count rule are the even N with mu(N) <= n",
      [sorted(BY_TYPE[n][1]) for n in range(2, 15)],
      [[N for N in range(2, 2001, 2) if mu(N) <= n] for n in range(2, 15)])
ORDERS = {n: {order(permutation_of_type(parts)) for parts in partitions(n)} for n in range(2, 15)}
check("Theorem 3(b) for n = 3..14: the orders that occur are the orders of permutations of n labels and their doubles",
      [sorted(BY_TYPE[n][0]) for n in range(3, 15)],
      [sorted(ORDERS[n] | {2 * M for M in ORDERS[n]}) for n in range(3, 15)])
check("on 2 labels only the orders 1 and 2 occur", sorted(BY_TYPE[2][0]), [1, 2])
check("even orders that occur with automatic count rule, n = 2..9",
      [sorted(N for N in BY_TYPE[n][0] - BY_TYPE[n][1] if N % 2 == 0) for n in range(2, 10)],
      [[], [6], [6, 8], [8, 10], [10], [14, 24], [14, 16, 24, 30], [16, 18, 30, 40]])


def witness(N):
    """the pair of the existence proof on exactly mu(N) labels"""
    a, m = two_part(N)
    w = prime_powers(m)
    if a == 1:
        s = permutation_of_type([1, 1] + w)
        return s, reverse_on(square(s), [(0, 1)])
    if a == 2:
        s = permutation_of_type([2] + (w or [1]))
        return s, reverse_on(square(s), [(0, 1), (0, 2)])
    s = permutation_of_type([1, 1, 2 ** (a - 1)] + w)
    return s, reverse_on(square(s), [(0, 1), (0, 2)])


built = [N for N in range(2, 2001, 2) if mu(N) <= 24]
good = True
for N in built:
    s, p = witness(N)
    good &= is_compatible(p, s) and len(s) == mu(N) and order(p) == N
    good &= abs(number_fixed(p) - number_fixed(s) ** 2) == 2
check("Theorem 3(a), existence: the pair of the proof on exactly mu(N) labels has order N and misses the square by 2, "
      "for all %d even N with mu(N) <= 24" % len(built), good, True)

FORCED8 = [1, 3, 5, 7, 14, 15, 16, 24, 30]
FAIL8 = [2, 4, 6, 8, 10, 12, 20]
check("8 labels: orders with automatic count rule, orders at which it can fail",
      (sorted(BY_TYPE[8][0] - BY_TYPE[8][1]), sorted(BY_TYPE[8][1])), (FORCED8, FAIL8))
check("8 labels: the orders of permutations of 8 labels are 1..8, 10, 12, 15",
      sorted(ORDERS[8]), [1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 15])
new = []
for parts, e in (((7, 1), (0, 1)), ((8,), (0, 1)), ((5, 2, 1), (0, 5)), ((4, 3, 1), (0, 4)), ((5, 3), (0, 5))):
    s = permutation_of_type(parts)
    p = reverse_on(square(s), [e])
    new.append((order(s), order(p), is_compatible(p, s)))
check("8 labels: reversing one edge over a permutation of order 7, 8, 10, 12, 15 gives order 14, 16, 20, 24, 30",
      new, [(k, 2 * k, True) for k in (7, 8, 10, 12, 15)])

# ---------------------------------------------------------------------------
# Part 5  Theorems 4 and 5: group actions
# ---------------------------------------------------------------------------


def words(gens):
    """the group generated by gens, with a word for every element"""
    e = tuple(range(len(gens[0])))
    W, queue = {e: ()}, [e]
    for g in queue:
        for k, h in enumerate(gens):
            x = compose(h, g)
            if x not in W:
                W[x] = (k,) + W[g]
                queue.append(x)
    return W


def evaluate(word, images, size):
    r = tuple(range(size))
    for k in reversed(word):
        r = compose(images[k], r)
    return r


def orbits_on_edges(elements, n):
    seen, count = set(), 0
    for e in edges(n):
        if e not in seen:
            count += 1
            seen |= {tuple(sorted((g[e[0]], g[e[1]]))) for g in elements}
    return count


def all_lifts(gens, sig, n):
    """every homomorphism g -> p_g with p_g compatible with s_g, and the three conditions for each"""
    W = words(gens)
    S = {g: evaluate(w, sig, n) for g, w in W.items()}
    assert all(S[compose(h, g)] == compose(sig[k], S[g]) for g in W for k, h in enumerate(gens))
    SQ = {g: square(S[g]) for g in W}
    flips = [tuple(p) for p in compatible_over(tuple(range(n)))]
    tau = reversal(n)
    total = untwisted = 0
    agree = True
    for images in itertools.product(*[[tuple(p) for p in compatible_over(s)] for s in sig]):
        P = {g: evaluate(w, images, n * n) for g, w in W.items()}
        if any(P[compose(h, g)] != compose(images[k], P[g]) for g in W for k, h in enumerate(gens)):
            continue
        total += 1
        one = all(fixed_cells(P[g]) == square_cells(S[g]) for g in W)
        two = all(P[g][c] == SQ[g][c] for g in W for c in range(n * n) if SQ[g][c] in (c, tau[c]))
        three = any(all(f[P[g][c]] == SQ[g][f[c]] for g in W for c in range(n * n)) for f in flips)
        agree &= one == two == three
        untwisted += one
    return len(W), total, untwisted, agree, len(edges(n)) - orbits_on_edges(S.values(), n)


C2 = [(1, 0)]
C3 = [(1, 2, 0)]
C4 = [(1, 2, 3, 0)]
C6 = [(1, 2, 0, 4, 3)]
V4 = [(1, 0, 3, 2), (2, 3, 0, 1)]
S3 = [(1, 0, 2), (1, 2, 0)]
C3C3 = [(1, 2, 0, 3, 4, 5), (0, 1, 2, 4, 5, 3)]
ACTIONS = [
    ("C2 on no labels", C2, [()], 0),
    ("C2 on one label", C2, [(0,)], 1),
    ("C2, trivial on 3 labels", C2, [(0, 1, 2)], 3),
    ("C2, one transposition on 4 labels", C2, [(1, 0, 2, 3)], 4),
    ("C3 on 3+1 labels", C3, [(1, 2, 0, 3)], 4),
    ("C3, trivial on 4 labels", C3, [(0, 1, 2, 3)], 4),
    ("C3 x C3 through one factor on 3+1 labels", C3C3, [(1, 2, 0, 3), (0, 1, 2, 3)], 4),
    ("C4, regular", C4, [(1, 2, 3, 0)], 4),
    ("C4 through C2 on 4 labels", C4, [(1, 0, 2, 3)], 4),
    ("V4, regular", V4, [(1, 0, 3, 2), (2, 3, 0, 1)], 4),
    ("V4, trivial on 3 labels", V4, [(0, 1, 2), (0, 1, 2)], 3),
    ("V4 on 2+2 labels", V4, [(1, 0, 2, 3), (0, 1, 3, 2)], 4),
    ("S3 on 3 labels", S3, [(1, 0, 2), (1, 2, 0)], 3),
    ("S3 on 3+1 labels", S3, [(1, 0, 2, 3), (1, 2, 0, 3)], 4),
    ("C6 through C3 on 3+1 labels", C6, [(1, 2, 0, 3)], 4),
]
for name, gens, sig, n in ACTIONS:
    size, total, untwisted, agree, free = all_lifts(gens, sig, n)
    check("Theorem 4, %s: the three conditions agree on every compatible action (%d in all); number of actions that "
          "satisfy them: %d%s" % (name, total, 2 ** free, " (all, as the group order is odd)" if size % 2 else ""),
          (agree, untwisted, size % 2 == 0 or total == untwisted), (True, 2 ** free, True))


def rank_mod_2(rows):
    pivots = {}
    for r in rows:
        while r:
            b = r.bit_length()
            if b not in pivots:
                pivots[b] = r
                break
            r ^= pivots[b]
    return len(pivots)


def lift_dimension(gens, n):
    """the lifts of a faithful action form a vector space over F_2: unknowns r(g, e) = 1 if p_g reverses
    the image of the edge e, with r(gh, e) = r(g, h e) + r(h, e)"""
    G = list(words(gens))
    number = {g: k for k, g in enumerate(G)}
    E = edges(n)
    place = {e: k for k, e in enumerate(E)}

    def bit(g, e):
        return 1 << (number[g] * len(E) + place[e])
    rows = []
    for g in G:
        for h in gens:
            for e in E:
                he = tuple(sorted((h[e[0]], h[e[1]])))
                rows.append(bit(compose(g, h), e) ^ bit(g, he) ^ bit(h, e))
    return len(G), len(G) * len(E) - rank_mod_2(rows), len(E) - orbits_on_edges(G, n)


C9 = [tuple((x + 1) % 9 for x in range(9))]
C3C3R = [tuple(x // 3 * 3 + (x + 1) % 3 for x in range(9)), tuple((x + 3) % 9 for x in range(9))]
F21 = [tuple((x + 1) % 7 for x in range(7)), tuple(2 * x % 7 for x in range(7))]
F21_8 = [g + (7,) for g in F21]
for name, gens, n, size in (("C9 on 9 labels", C9, 9, 9), ("C3 x C3 on 9 labels", C3C3R, 9, 9),
                            ("the group of order 21 on 7 labels", F21, 7, 21),
                            ("the group of order 21 on 7+1 labels", F21_8, 8, 21)):
    got = lift_dimension(gens, n)
    check("Theorem 5, %s: the compatible actions number 2^%d, as many as edge flips of s x s provide" % (name, got[2]),
          (got[0], got[1] == got[2]), (size, True))


def subgroup(g):
    e = tuple(range(len(g)))
    out, x = [e], g
    while x != e:
        out.append(x)
        x = compose(g, x)
    return out


def induced_failure(G, g):
    """the action built in the proof of Theorem 5 from an element g of even order"""
    H, K = subgroup(g), subgroup(compose(g, g))

    def coset(x, U):
        return frozenset(compose(x, u) for u in U)

    def move(y, c):
        return frozenset(compose(y, x) for x in c)
    big = sorted({coset(x, H) for x in G}, key=sorted)
    small = sorted({coset(x, K) for x in G}, key=sorted)
    labels = [(A, b) for A in big for b in (0, 1)]
    number = {x: k for k, x in enumerate(labels)}
    n = len(labels)
    theta = {}
    for A in big:
        halves = [B for B in small if B <= A]
        theta[n * number[A, 0] + number[A, 1]] = halves[0]
        theta[n * number[A, 1] + number[A, 0]] = halves[1]
    back = {B: c for c, B in theta.items()}
    S = {y: tuple(number[move(y, A), b] for A, b in labels) for y in G}
    P = {}
    for y in G:
        q = square(S[y])
        for c, B in theta.items():
            q[c] = back[move(y, B)]
        P[y] = tuple(q)
    ok = all(is_compatible(P[y], S[y]) for y in G)
    ok &= all(P[compose(y, z)] == compose(P[y], P[z]) and S[compose(y, z)] == compose(S[y], S[z]) for y in G for z in G)
    return ok, n, number_fixed(P[g]), number_fixed(S[g])


def left_regular_quaternions():
    """Q8 as permutations of its elements 1, i, j, k, -1, -i, -j, -k"""
    unit = {(1, 2): (0, 3), (2, 3): (0, 1), (3, 1): (0, 2), (2, 1): (1, 3), (3, 2): (1, 1), (1, 3): (1, 2)}

    def times(a, b):
        sign, (x, y) = a // 4 ^ b // 4, (a % 4, b % 4)
        if x == 0 or y == 0:
            t, z = 0, x + y
        elif x == y:
            t, z = 1, 0
        else:
            t, z = unit[x, y]
        return z + 4 * (sign ^ t)
    return [tuple(times(a, b) for b in range(8)) for a in (1, 2)]


for name, gens, size in (("C2", C2, 2), ("C4", C4, 4), ("C6", C6, 6), ("S3", S3, 6),
                         ("D4", [(1, 2, 3, 0), (0, 3, 2, 1)], 8), ("Q8", left_regular_quaternions(), 8),
                         ("A4", [(1, 2, 0, 3), (1, 0, 3, 2)], 12), ("S4", [(1, 0, 2, 3), (1, 2, 3, 0)], 24)):
    G = list(words(gens))
    even = [g for g in G if order(g) % 2 == 0]
    results = [induced_failure(G, g) for g in even]
    check("Theorem 5, %s: for each element g of even order (%d in all) the action of the proof is compatible, lives on "
          "2|G|/ord(g) labels, and g fixes fewer cells than the square" % (name, len(even)),
          (len(G), all(ok and n == 2 * len(G) // order(g) and a < b * b for g, (ok, n, a, b) in zip(even, results))),
          (size, True))

# ---------------------------------------------------------------------------
# Part 6  Theorem 6: all powers of one permutation
# ---------------------------------------------------------------------------


def mismatch(p, s):
    """D[l] = B_l - A_l, and whether all A_l and B_l are 0"""
    sq = square(s)
    D, clean = Counter(), True
    for O in edge_orbits(s):
        a, b = twist(p, O), twist(sq, O)
        D[len(O)] += b - a
        clean &= a == b
    return D, clean


def power_formula(p, s, limit):
    """formula (2) for k = 1, ..., limit; and whether the count rule holds for all these k"""
    D, clean = mismatch(p, s)
    good = every = True
    q, t = tuple(range(len(p))), tuple(range(len(s)))
    for k in range(1, limit + 1):
        q, t = compose(p, q), compose(s, t)
        d = number_fixed(q) - number_fixed(t) ** 2
        good &= d == 2 * sum(l * v for l, v in D.items() if k % l == 0 and k // l % 2)
        every &= d == 0
    return good, every, all(v == 0 for v in D.values()), clean


formula = equivalence = periods = True
pairs = 0
for n in range(1, 5):
    for s in itertools.permutations(range(n)):
        sq = square(s)
        for p in compatible_over(s):
            pairs += 1
            N = order(p)
            good, every, balanced, clean = power_formula(p, s, 2 * lcm(N, order(s)))
            formula &= good
            equivalence &= every == balanced == (sorted(cycle_lengths(p)) == sorted(cycle_lengths(sq)))
            periods &= N == lcm(order(s), *[len(O) * (1 + twist(p, O)) for O in edge_orbits(s)])
            periods &= N in (order(s), 2 * order(s))
check("Lemma B(c), all %d pairs on 1..4 labels: ord p = lcm(ord s, l(1 + twist)), and it is ord s or 2 ord s" % pairs,
      (pairs, periods), (1589, True))
good = True
for n in range(1, 9):
    for parts in partitions(n):
        s = permutation_of_type(parts)
        opposite = set()
        start = 0
        for L in parts:       # the cycle start, start+1, ..., start+L-1 of s
            if L % 2 == 0:
                opposite |= {(L // 2, (start + t, start + t + L // 2)) for t in range(L // 2)}
            start += L
        good &= all(twist(square(s), O) == int(all((len(O), e) in opposite for e in O)) for O in edge_orbits(s))
check("Lemma B(a), every cycle type on n <= 8 labels: the twist of s x s on an orbit of l edges is 1 iff the edges join "
      "opposite points of a cycle of length 2l of s", good, True)
check("Theorem 6, all pairs on 1..4 labels, k up to 2 lcm(ord p, ord s): formula (2) for the fixed cells of p^k",
      formula, True)
check("Theorem 6, same range: count rule for all powers iff A_l = B_l for all l iff p and s x s have the same cycle type",
      equivalence, True)

good, tested = True, 0
for n, types in ((1, None), (2, None), (3, None), (4, partitions(4))):
    flips = list(compatible_over(tuple(range(n))))
    for s in itertools.permutations(range(n)) if types is None else map(permutation_of_type, types):
        sq = square(s)
        for p in compatible_over(s):
            found = any(all(f[p[c]] == sq[f[c]] for c in range(n * n)) for f in flips)
            good &= found == mismatch(p, s)[1]
            tested += 1
check("Theorem 6, flips by exhaustive search for %d pairs (all on 1..3 labels, one s per cycle type on 4): an edge flip "
      "carries p to s x s iff all A_l = B_l = 0" % tested, (tested, good), (373, True))

state = 20011


def pseudo_random(bound):
    """a fixed linear congruential sequence"""
    global state
    state = (state * 1103515245 + 12345) % 2 ** 31
    return (state >> 8) % bound


good, tested = True, 0
for n in range(6, 10):
    for parts in partitions(n):
        s = permutation_of_type(parts)
        for density in (2, 8):
            p = reverse_on(square(s), [e for e in edges(n) if pseudo_random(density) == 0])
            good &= power_formula(p, s, 2 * order(s))[0]
            tested += 1
check("Theorem 6, formula (2) for %d pairs on 6..9 labels, two for each cycle type of s" % tested, (tested, good),
      (156, True))

s = (0, 1, 3, 2)
p = reverse_on(square(s), [(0, 1), (2, 3)])
check("the 4-label example with |R| = |T| = 1: p and s x s have the same cycle type, but no edge flip conjugates them",
      (sorted(cycle_lengths(p)) == sorted(cycle_lengths(square(s))), mismatch(p, s)[1]), (True, False))

# ---------------------------------------------------------------------------
# Part 7  Theorem 7: a fixed label permutation and a single power
# ---------------------------------------------------------------------------

criterion = parity = first_power = True
cases = 0
for n in range(1, 6):
    for parts in partitions(n):
        s = permutation_of_type(parts)
        base = order(s)
        limit = 2 * base
        orbits = [(len(O), twist(square(s), O)) for O in edge_orbits(s)]
        powers_s = []
        t = tuple(range(n))
        for k in range(limit):
            t = compose(s, t)
            powers_s.append((number_fixed(t) ** 2, square_cells(t)))
        count_fails, square_fails = defaultdict(set), defaultdict(set)
        for p in compatible_over(s):
            N = order(p)
            q = tuple(range(n * n))
            for k in range(limit):
                q = compose(p, q)
                fix = fixed_cells(q)
                if len(fix) != powers_s[k][0]:
                    count_fails[N].add(k + 1)
                if fix != powers_s[k][1]:
                    square_fails[N].add(k + 1)
        for N in range(base, 49, base):
            forced = []
            for k in range(1, limit + 1):
                expected = not any(k % l == 0 and k // l % 2 and (h == 1 or N % (2 * l) == 0) for l, h in orbits)
                a = not any(k in ks for m, ks in count_fails.items() if N % m == 0)
                b = not any(k in ks for m, ks in square_fails.items() if N % m == 0)
                criterion &= a == b == expected
                forced.append(a)
                cases += 1
            if n >= 2:
                parity &= all(forced) == (N % 2 == 1)
                if N % 2 == 0:
                    first_power &= forced[0] == (parts.count(1) <= 1 and parts.count(2) == 0)
check("Theorem 7, every cycle type of s on 1..5 labels, N <= 48, k <= 2 ord s (%d cases): p^N = 1 forces the count rule "
      "for p^k, and equally the square rule, iff no orbit of the stated kind exists" % cases, criterion, True)
check("Theorem 7(a), same range, n >= 2: all powers are forced iff N is odd", parity, True)
check("Theorem 7(b), same range, n >= 2, N even: k = 1 is forced iff s has at most one fixed label and no 2-cycle",
      first_power, True)

# ---------------------------------------------------------------------------
# Part 8  Theorem 8 and Corollary 9
# ---------------------------------------------------------------------------

for n in range(1, 6):
    distribution = rule = odd = True
    for s in itertools.permutations(range(n)):
        f, c = number_fixed(s), cycle_lengths(s).count(2)
        F, E = comb(f, 2), comb(n, 2)
        expected = {f * f + 2 * t: 2 ** (E - F - c) * comb(F + c, c - t) for t in range(-F, c + 1)}
        distribution &= dict(DIST[s]) == expected and min(expected) == f
        rule &= SQUARE_RULE[s] == 2 ** (E - F - c)
        has_even_cycle = any(k % 2 == 0 for k in cycle_lengths(s))
        odd &= ODD[s] == (0 if has_even_cycle else 2 ** (E - len(edge_orbits(s))))
    check("Theorem 8, n = %d, each of the %d label permutations: numbers of p with f^2+2t fixed cells, with the square "
          "rule, and of odd order" % (n, factorial(n)), (distribution, rule, odd), (True, True, True))

check("Corollary 9, all pairs of odd order on 1..5 labels: the numbers of fixed cells are (n-t)^2 with t not 1, 2, 4",
      [sorted(ODD_VALUES[n]) for n in range(1, 6)],
      [sorted((n - t) ** 2 for t in range(n + 1) if t not in (1, 2, 4)) for n in range(1, 6)])


def odd_types(n):
    return [parts for parts in partitions(n) if all(k % 2 for k in parts)]


check("Corollary 9 for n <= 30: the numbers of fixed labels of permutations with only odd cycles are n-t, t not 1, 2, 4",
      all({parts.count(1) for parts in odd_types(n)} == {n - t for t in range(n + 1) if t not in (1, 2, 4)}
          for n in range(1, 31)), True)
check("Corollary 9 for n = 8: 0, 1, 4, 9, 25, 64; the value 1 comes only from a 7-cycle; p^3 = 1 leaves 4, 25, 64",
      (sorted({parts.count(1) ** 2 for parts in odd_types(8)}),
       [parts for parts in odd_types(8) if parts.count(1) == 1],
       sorted({parts.count(1) ** 2 for parts in odd_types(8) if set(parts) <= {1, 3}})),
      ([0, 1, 4, 9, 25, 64], [(7, 1)], [4, 25, 64]))

# ---------------------------------------------------------------------------
# Part 9  the 8 x 8 table of the book: labels are triples of bits, one bit per axis
# ---------------------------------------------------------------------------


def bits(x):
    return x >> 2 & 1, x >> 1 & 1, x & 1


def axis_permutation(a):
    """the label with bits (b_0, b_1, b_2) goes to the label with bits (b_a[0], b_a[1], b_a[2])"""
    return tuple(4 * bits(x)[a[0]] + 2 * bits(x)[a[1]] + bits(x)[a[2]] for x in range(8))


def address(c):
    """row g, column p: one base-four digit 2 g_a + p_a per axis"""
    value = 0
    for g, p in zip(bits(c // 8), bits(c % 8)):
        value = 4 * value + 2 * g + p
    return value


rotation = axis_permutation((1, 2, 0))
exchange = axis_permutation((1, 0, 2))
check("the rotation of the axes fixes the labels 0 and 7 and the cells with addresses 0, 21, 42, 63",
      (order(square(rotation)), [x for x in range(8) if rotation[x] == x],
       sorted(address(c) for c in fixed_cells(square(rotation)))), (3, [0, 7], [0, 21, 42, 63]))


def patterns(s):
    """one p for every pattern of twists: reverse one edge in any set of edge orbits.  Every pattern
    stands for 2^(edges - orbits) compatible p with the same cycle type over the same orbits."""
    orbits = edge_orbits(s)
    out = Counter()
    for some in itertools.product((0, 1), repeat=len(orbits)):
        p = reverse_on(square(s), [O[0] for O, x in zip(orbits, some) if x])
        out[order(p), number_fixed(p)] += 1
    weight = 2 ** (comb(len(s), 2) - len(orbits))
    return len(orbits), {key: v * weight for key, v in out.items()}


found = patterns(rotation)
check("over the rotation of the axes 2^18 of the 2^28 compatible p have order 3, all with 4 fixed cells; the others have "
      "order 6 and fix 4 or 2 cells",
      found, (10, {(3, 4): 2 ** 18, (6, 4): 2 ** 27 - 2 ** 18, (6, 2): 2 ** 27}))
f, c = number_fixed(exchange), cycle_lengths(exchange).count(2)
F = comb(f, 2)
invariant = [O[0] for O in edge_orbits(exchange) if len(O) == 1]
values = Counter()
for some in itertools.product((0, 1), repeat=len(invariant)):
    values[number_fixed(reverse_on(square(exchange), [e for e, x in zip(invariant, some) if x]))] += 1
check("over the exchange of two axes f = 4, c = 2: the values 4, 6, ..., 20 occur with weights binom(8, k)/256, the "
      "square 16 in 28 of 256 cases",
      (f, c, len(invariant), dict(values), values[16]),
      (4, 2, 8, {4 + 2 * k: comb(8, k) for k in range(9)}, 28))

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
