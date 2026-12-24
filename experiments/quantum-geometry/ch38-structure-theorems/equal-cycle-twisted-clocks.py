"""Finite checks for equal-cycle-twisted-clocks.md: clocks on a twisted ring whose seam
permutation kappa has only cycles of one length n >= 2.

A ring of M letters moves by (s_0,...,s_{M-1}) -> (s_1,...,s_{M-1},kappa(s_0)).  An orbit is a
clock for readings of j letters if the readings in one period are pairwise different.

  Part 1  Theorem 1 and Lemma 1 from the definition: every state of every ring in a range
  Part 2  Theorem 2 by complete search over the edge sets of the quotient graph Q_j
  Part 3  Theorem 2 and Theorem 1(1) by the construction of the proof, every length and holonomy
  Part 4  the lemmas: line digraph, degree patterns, holonomy of the full set
  Part 5  Theorem 1(3): Eulerian circuits by search, spanning trees by exact determinants
  Part 6  the binary corollary, the comparison formula and the numbers quoted in the note

In part 1 the cycles of kappa are scattered over the alphabet by a fixed shuffle, and nothing
but the definition is used on the left-hand side.  In the other parts the alphabet is
{0,...,q-1}, q = n*r, a letter is x = n*b + phase, and kappa raises the phase by 1 modulo n.
Standard library only, exact integers and fractions, no input files.

Run:
    python3 experiments/quantum-geometry/ch38-structure-theorems/equal-cycle-twisted-clocks.py
"""

import sys
from fractions import Fraction
from itertools import product
from math import factorial, gcd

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


class Tally:
    """Counts comparisons and keeps the first few that disagree."""

    def __init__(self):
        self.cases = 0
        self.bad = []

    def add(self, condition, where):
        self.cases += 1
        if not condition and len(self.bad) < 3:
            self.bad.append(where)

    def report(self, label, cases):
        """The number of comparisons is part of the check, so an empty loop is a failure."""
        check("%s (%d comparisons)" % (label, cases), (self.cases, self.bad), (cases, []))


# ------------------------------------------------------------------ the claims of the note

def half(q, n, j):
    """R_j: the largest number of ticks of a clock is n * R_j."""
    r = q // n
    if j == 1:
        return r
    if j == 2 and n == 2 and r % 2 == 1:
        return q * q // 2
    return q ** j // n - 1


def full_holonomy(q, n, j):
    """D_j: the sum of all labels of Q_j."""
    r = q // n
    return n // 2 if j == 2 and n % 2 == 0 and r % 2 == 1 else 0


def reaches_all_words(q, n, j):
    return j >= 2 and half(q, n, j) == q ** j // n


def claimed_periods(q, n, j, M):
    return {n * m for m in range(1, M + 1)
            if M % m == 0 and gcd(M // m, n) == 1 and m <= half(q, n, j)}


def claimed_longest(q, n, j):
    """The number of longest clocks on one admissible ring."""
    r = q // n
    if j == 1:
        return factorial(r - 1) * n ** (r - 1)
    if reaches_all_words(q, n, j):
        x = Fraction(2 * factorial(q) ** (q // 2), q * q)
    else:
        x = Fraction(factorial(q) ** (q ** (j - 1) // n), q ** (j - 1) * (q - 1))
    return int(x) if x.denominator == 1 else x


def exceptional_lengths(q, j):
    """Lengths below the number of edges at which holonomy 0 is impossible."""
    return {2, 2 ** (j - 1) - 2} if q == 2 and j >= 3 else set()


def claimed_spectrum(q, n, j):
    top = q ** j // n
    pairs = {(m, h) for m in range(1, top) for h in range(n)}
    pairs -= {(m, 0) for m in exceptional_lengths(q, j)}
    pairs.add((top, full_holonomy(q, n, j)))
    return pairs


# ------------------------------------------------------------------ part 1: the definition

def scattered_permutation(q, n):
    """A permutation of range(q) with all cycles of length n, cycles spread by a fixed shuffle."""
    order = list(range(q))
    state = 20 * q + n
    for i in range(q - 1, 0, -1):
        state = (state * 1103515245 + 12345) % 2 ** 31
        k = (state >> 8) % (i + 1)
        order[i], order[k] = order[k], order[i]
    kappa = [0] * q
    for b in range(q // n):
        cycle = order[n * b:n * b + n]
        for i in range(n):
            kappa[cycle[i]] = cycle[(i + 1) % n]
    return kappa


def orbits(q, kappa, M):
    """All orbits of the ring as lists of first letters over one period."""
    seen = set()
    for state in product(range(q), repeat=M):
        if state in seen:
            continue
        letters, x = [], state
        while x not in seen:
            seen.add(x)
            letters.append(x[0])
            x = x[1:] + (kappa[x[0]],)
        yield letters


def windows(letters, j):
    P = len(letters)
    return [tuple(letters[(i + k) % P] for k in range(j)) for i in range(P)]


def power(kappa, a, c):
    for _ in range(c):
        a = kappa[a]
    return a


def part_1():
    # (q, n, largest M, largest j; orbits, pairs (ring, clock period), rings with a longest clock).
    # The number of orbits of one ring is (1/(nM)) sum of q^g over d mod nM with g = gcd(d,M) and
    # n | d/g, by Burnside's lemma, because kappa^i fixes a letter only for n | i.
    plan = [(2, 2, 16, 5, 4436, 85, 17), (4, 2, 8, 3, 5766, 29, 3), (6, 2, 6, 2, 4886, 15, 1),
            (8, 2, 5, 2, 3900, 13, 1), (3, 3, 10, 3, 3163, 38, 12), (6, 3, 6, 2, 3269, 17, 2),
            (9, 3, 4, 2, 654, 13, 1), (4, 4, 9, 3, 10169, 29, 7), (8, 4, 5, 2, 1950, 11, 1),
            (5, 5, 8, 2, 12714, 22, 9), (10, 5, 4, 2, 587, 14, 2), (6, 6, 6, 2, 1626, 8, 3),
            (7, 7, 6, 2, 3403, 20, 7)]
    for q, n, top, jmax, expected_orbits, expected_periods, expected_rings in plan:
        kappa = scattered_permutation(q, n)
        lemma, spectra, counts, missed = Tally(), Tally(), Tally(), Tally()
        n_periods = n_rings = expected_missed = 0
        for M in range(1, top + 1):
            found = [dict() for _ in range(jmax + 1)]
            for s in orbits(q, kappa, M):
                P = len(s)
                m = gcd(P, M)
                t = M // m
                good = P == n * m and gcd(t, n) == 1
                if good:
                    u = pow(t, -1, n)
                    good = all(s[(i + m) % P] == power(kappa, s[i], u) for i in range(P))
                lemma.add(good, (M, s))
                for j in range(1, jmax + 1):
                    if len(set(windows(s, j))) == P:
                        found[j].setdefault(P, []).append(s)
            for j in range(1, jmax + 1):
                spectra.add(set(found[j]) == claimed_periods(q, n, j, M), (j, M))
                n_periods += len(found[j])
                R = half(q, n, j)
                longest = found[j].get(n * R, [])
                admissible = M % R == 0 and gcd(M // R, n) == 1
                n_rings += admissible
                counts.add(len(longest) == (claimed_longest(q, n, j) if admissible else 0),
                           (j, M, len(longest)))
                if j == 1 or not admissible or reaches_all_words(q, n, j):
                    continue
                c = (full_holonomy(q, n, j) - pow(M // R, -1, n)) % n
                tally_by_cycle = {}
                expected_missed += claimed_longest(q, n, j) + 1
                for s in longest:
                    gone = set(product(range(q), repeat=j)) - set(windows(s, j))
                    a = min(w[0] for w in gone)
                    want = {tuple(power(kappa, a, e + c * k) for k in range(j)) for e in range(n)}
                    missed.add(gone == want, (j, M, s))
                    cycle = frozenset(w[0] for w in gone)
                    tally_by_cycle[cycle] = tally_by_cycle.get(cycle, 0) + 1
                missed.add(len(tally_by_cycle) == q // n and len(set(tally_by_cycle.values())) == 1,
                           (j, M, "split"))
        name = "q=%d n=%d, every ring M<=%d" % (q, n, top)
        lemma.report("Lemma 1, %s: period nm and shift by m of every orbit" % name,
                     expected_orbits)
        spectra.report("Theorem 1(1)(2), %s, j<=%d: set of clock periods" % (name, jmax), top * jmax)
        counts.report("Theorem 1(2)(3), %s, j<=%d: number of longest clocks" % (name, jmax), top * jmax)
        if expected_missed:
            missed.report("Theorem 1(4), %s, j<=%d: missed words and split over the cycles"
                          % (name, jmax), expected_missed)
        check("%s, j<=%d: %d pairs (ring, period) and %d rings with a longest clock occur"
              % (name, jmax, expected_periods, expected_rings),
              (n_periods, n_rings), (expected_periods, expected_rings))


# ------------------------------------------------------------------ the quotient graph Q_j

def turn(word, c, n):
    """kappa^c applied letter by letter."""
    return tuple(x - x % n + (x + c) % n for x in word)


def cls(word, n):
    """The representative of the kappa-class whose first letter has phase 0."""
    return turn(word, -word[0], n)


def tail(w, n):
    return cls(w[:-1], n)


def head(w, n):
    return cls(w[1:], n)


def label(w, n):
    return (w[1] - w[0]) % n


def edge_classes(q, n, j):
    return [w for w in product(range(q), repeat=j) if w[0] % n == 0]


def vertex_classes(q, n, j):
    return edge_classes(q, n, j - 1)


class Forest:
    """Union-find."""

    def __init__(self):
        self.up = {}

    def root(self, x):
        self.up.setdefault(x, x)
        while self.up[x] != x:
            self.up[x] = self.up[self.up[x]]
            x = self.up[x]
        return x

    def join(self, x, y):
        self.up[self.root(x)] = self.root(y)

    def parts(self):
        return len({self.root(x) for x in list(self.up)})


# ------------------------------------------------------------------ part 2: complete search

def all_closed_trails(q, n, j):
    """All pairs (number of edges, holonomy) of balanced connected edge sets of Q_j."""
    E = edge_classes(q, n, j)
    number = {v: i for i, v in enumerate(vertex_classes(q, n, j))}
    ends = [(number[tail(w, n)], number[head(w, n)], label(w, n)) for w in E]
    found = set()
    for mask in range(1, 1 << len(E)):
        balance = [0] * len(number)
        used = [ends[i] for i in range(len(E)) if mask >> i & 1]
        for a, b, _ in used:
            balance[a] += 1
            balance[b] -= 1
        if any(balance):
            continue
        forest = Forest()
        for a, b, _ in used:
            forest.join(a, b)
        if forest.parts() == 1:
            found.add((len(used), sum(d for _, _, d in used) % n))
    return found


def part_2():
    for q, n, j in [(2, 2, 2), (2, 2, 3), (2, 2, 4), (2, 2, 5), (3, 3, 2), (3, 3, 3), (4, 4, 2),
                    (4, 4, 3), (4, 2, 2), (5, 5, 2), (6, 3, 2), (6, 6, 2), (6, 2, 2), (8, 4, 2)]:
        check("Theorem 2, q=%d n=%d j=%d, %d edges: all (length, holonomy) of closed trails"
              % (q, n, j, q ** j // n),
              sorted(all_closed_trails(q, n, j)), sorted(claimed_spectrum(q, n, j)))


# ------------------------------------------------------------------ part 3: the construction

class Broken(Exception):
    """Raised if a step of the construction does not do what the proof says."""


def need(condition, where):
    if not condition:
        raise Broken(where)


def pattern(rows, cols, g, d):
    """Lemma 6: a set of pairs (row, column) in which every element e occurs g[e] times."""
    values = sorted({g[e] for e in rows} | {g[e] for e in cols})
    if values[-1] - values[0] <= 1:                                    # (P1)
        k = values[0]
        if k == d:                                                     # all values equal to d
            k = d - 1
        R = sorted(rows, key=lambda e: (-g[e], e))
        C = sorted(cols, key=lambda e: (-g[e], e))
        a = sum(g[e] == k + 1 for e in rows)
        cells = [(x, (x + i) % d) for x in range(d) for i in range(1, k + 1)]
        cells += [(x, x) for x in range(a)]
    else:                                                              # (P2)
        need(len(values) == 3 and values[2] - values[0] == 2 and d >= 3, "values of g")
        k = values[1]
        big = [e for e in rows if g[e] == k + 1]
        small = [e for e in rows if g[e] == k - 1]
        need(len(big) == len(small) == 1 and big[0] in cols and small[0] in cols, "two loops")
        R = big + small + [e for e in rows if g[e] == k]
        others = [e for e in cols if g[e] == k]
        C = others[:1] + big + small + others[1:]
        cells = {(x, (x + i) % d) for x in range(d) for i in range(k)}
        for old, new in (((1, k % d), (0, k % d)), ((2, 2), (2, 1))):
            need(old in cells and new not in cells, "exchange %r" % (old,))
            cells.remove(old)
            cells.add(new)
        cells = sorted(cells)
    need(len(R) == len(C) == d and len(set(cells)) == len(cells), "numbering")
    for i in range(d):
        need(sum(x == i for x, _ in cells) == g[R[i]], "row sum")
        need(sum(y == i for _, y in cells) == g[C[i]], "column sum")
    return [(R[x], C[y]) for x, y in cells]


def edge_between(x, y, n):
    """The edge of Q_j from the class of x to the class of y (words of length j-1 >= 2)."""
    y = turn(y, x[1] - y[0], n)
    need(y[:-1] == x[1:], "adjacent edges of the line digraph")
    return x + (y[-1],)


def realise(q, n, g):
    """Lemma 5: a balanced connected edge set of Q_j = L(H) in which e has both degrees g[e]."""
    into, out = {}, {}
    for e in g:
        out.setdefault(tail(e, n), []).append(e)
        into.setdefault(head(e, n), []).append(e)
    block = {h: set(pattern(into[h], out[h], g, q)) for h in into}
    while True:
        forest = Forest()
        for pairs in block.values():
            for x, y in pairs:
                forest.join(x, y)
        if forest.parts() == 1:
            return {edge_between(x, y, n) for pairs in block.values() for x, y in pairs}
        swap = None
        for h in sorted(block):
            pairs = sorted(block[h])
            for x2, y2 in pairs[1:]:
                if forest.root(x2) != forest.root(pairs[0][0]):
                    swap = (h, pairs[0], (x2, y2))
                    break
            if swap:
                break
        need(swap is not None, "no exchange although the set is disconnected")
        h, (x1, y1), (x2, y2) = swap
        need((x1, y2) not in block[h] and (x2, y1) not in block[h], "new edges are new")
        block[h] -= {(x1, y1), (x2, y2)}
        block[h] |= {(x1, y2), (x2, y1)}


def few_pairs(r, c):
    """Section 6, j = 2: a balanced connected set of c ordered pairs of elements of Z/r."""
    if c <= r:
        return {(x, (x + 1) % c) for x in range(c)}
    k, a = (c - 1) // r, (c - 1) % r + 1
    pairs = {(x, (x + i) % r) for x in range(r) for i in range(1, k + 1)}
    return pairs | {(x, x) for x in range(a)}


STORE = {}


def trail_set(q, n, j, m, h):
    """Theorem 2: a balanced connected set of m edges of Q_j with holonomy h."""
    h %= n
    key = (q, n, j, m, h)
    if key not in STORE:
        STORE[key] = two_letters(q, n, m, h) if j == 2 else longer(q, n, j, m, h)
    return STORE[key]


def two_letters(q, n, m, h):
    r = q // n
    k, c = (m - 1) // r ** 2, (m - 1) % r ** 2 + 1
    T = few_pairs(r, c)
    need(len(T) == c, "size of T_c")
    labels = {p: set(range(k + (p in T))) for p in product(range(r), repeat=2)}
    free = next((p for p in sorted(labels) if 0 < len(labels[p]) < n), None)
    need(free is not None, "a pair with a free choice")
    while sum(sum(v) for v in labels.values()) % n != h:
        z = next(z for z in sorted(labels[free]) if (z + 1) % n not in labels[free])
        labels[free].remove(z)
        labels[free].add((z + 1) % n)
    return {(n * x, n * y + z) for (x, y), v in labels.items() for z in v}


def longer(q, n, j, m, h):
    E = edge_classes(q, n, j - 1)
    N, D = len(E), full_holonomy(q, n, j - 1)
    k, c = divmod(m, N)
    binary_even = q == 2 and h == 0 and j >= 5
    one = tuple(i % 2 for i in range(j - 1))                # differences 11...1
    zero = (0,) * (j - 1)                                   # differences 00...0
    alternating = {tuple((0, 0, 1, 1)[i % 4] for i in range(j - 1)),
                   tuple((0, 1, 1, 0)[i % 4] for i in range(j - 1))}
    if binary_even and m == N - 2:                          # Section 7
        g = {e: 1 for e in E}
        for e in alternating | {zero}:
            g[e] -= 1
        g[one] += 1
        return realise(q, n, g)
    if k == 0:                                              # step (1)
        trail = circuit(trail_set(q, n, j - 1, m, h), n)
        return {edge_between(trail[i], trail[(i + 1) % m], n) for i in range(m)}
    g = {e: k for e in E}
    rest = (h - k * D) % n
    if c == 0 and rest:                                     # step (3)
        g[tuple((rest * i) % n for i in range(j - 1))] += 1
        g[zero] -= 1
    elif binary_even and c == 2:                            # Section 7
        for e in alternating | {one}:
            g[e] += 1
        g[zero] -= 1
    elif c:                                                 # step (2)
        for e in trail_set(q, n, j - 1, c, rest):
            g[e] += 1
    return realise(q, n, g)


def circuit(Y, n):
    """An Eulerian circuit of a balanced connected edge set (Hierholzer)."""
    out = {}
    for w in sorted(Y):
        out.setdefault(tail(w, n), []).append(w)
    stack, done = [(tail(min(Y), n), None)], []
    while stack:
        v, e = stack[-1]
        if out.get(v):
            w = out[v].pop()
            stack.append((head(w, n), w))
        else:
            stack.pop()
            if e is not None:
                done.append(e)
    return done[::-1]


def lift(trail, n):
    """Lemma 2: follow representatives n times around the trail and note the first letters."""
    m, w, letters = len(trail), trail[0], []
    for i in range(1, n * m + 1):
        letters.append(w[0])
        e = trail[i % m]
        nxt = turn(e, w[1] - e[0], n)
        need(nxt[:-1] == w[1:], "representatives fit")
        w = nxt
    need(w == trail[0], "the lifted trail closes")
    return letters


def verified(q, n, j, m, h):
    """Build the trail and test it.  For a unit h test the clock from the definition."""
    try:
        Y = trail_set(q, n, j, m, h)
        trail = circuit(Y, n)
        if len(Y) != m or len(set(trail)) != m or len(trail) != m:
            return False
        if any(head(trail[i - 1], n) != tail(trail[i], n) for i in range(m)):
            return False
        if sum(label(w, n) for w in trail) % n != h % n:
            return False
        if gcd(h, n) > 1:
            return True
        s = lift(trail, n)
        P = n * m
        shifted = all(s[(i + m) % P] == turn((s[i],), h, n)[0] for i in range(P))
        return len(s) == P and shifted and len(set(windows(s, j))) == P
    except (Broken, KeyError, IndexError, StopIteration):
        return False


def part_3():
    plan = [(2, 2, 8), (4, 2, 4), (6, 2, 3), (8, 2, 3), (10, 2, 2), (14, 2, 2), (3, 3, 4), (6, 3, 3),
            (9, 3, 2), (4, 4, 4), (8, 4, 2), (5, 5, 3), (6, 6, 3), (12, 6, 2)]
    for q, n, jmax in plan:
        for j in range(2, jmax + 1):
            tally = Tally()
            top = q ** j // n
            for m in range(1, top):
                for h in range(n):
                    if h or m not in exceptional_lengths(q, j):
                        tally.add(verified(q, n, j, m, h), (m, h))
            tally.report("Theorem 2, q=%d n=%d j=%d: a trail built for every length < %d and holonomy"
                         % (q, n, j, top), (top - 1) * n - len(exceptional_lengths(q, j)))
    for q in (2, 6, 10, 14):
        E = set(edge_classes(q, 2, 2))
        s = lift(circuit(E, 2), 2)
        check("q=%d n=2 j=2: an Eulerian circuit of all edges gives a clock with q^2 ticks" % q,
              (len(s), len(set(windows(s, 2))), all(s[(i + q * q // 2) % (q * q)] == s[i] ^ 1
                                                    for i in range(q * q))), (q * q, q * q, True))
    ticks = (2, 4, 64, 66, 2046, 2048, 2050, 4092, 4094)
    check("q=64 n=2 j=2: clocks with 2, 4, 64, 66, 2046, 2048, 2050, 4092, 4094 ticks",
          [P for P in ticks if verified(64, 2, 2, P // 2, 1)], list(ticks))


# ------------------------------------------------------------------ part 4: the lemmas

def part_4():
    tally = Tally()
    cases = [(2, 2, 6), (4, 2, 4), (6, 2, 3), (3, 3, 4), (6, 3, 3), (4, 4, 4), (5, 5, 3), (6, 6, 3)]
    for q, n, jmax in cases:
        for j in range(2, jmax + 1):
            E = edge_classes(q, n, j)
            tally.add(len(E) == q ** j // n
                      and sum(label(w, n) for w in E) % n == full_holonomy(q, n, j), (q, n, j))
    tally.report("Lemma 3: number of edges and holonomy D_j of the full set", 22)

    tally = Tally()
    for q, n, jmax in cases:
        for j in range(3, jmax + 1):
            E = sorted((tail(w, n), head(w, n), label(w, n)) for w in edge_classes(q, n, j))
            H = edge_classes(q, n, j - 1)
            L = sorted((e, f, label(e, n)) for e in H for f in H if head(e, n) == tail(f, n))
            tally.add(E == L, (q, n, j))
    tally.report("Lemma 4: Q_j is the line digraph of Q_(j-1), with labels", 14)

    tally = Tally()
    for d in range(2, 10):
        for k in range(d):
            for a in range(d + 1):
                g = {("row", i): k + (i < a) for i in range(d)}
                g.update({("column", i): k + (i < a) for i in range(d)})
                rows, cols = [e for e in g if e[0] == "row"], [e for e in g if e[0] == "column"]
                tally.add(works(rows, cols, g, d), (d, k, a))
    tally.report("Lemma 6 (P1): the pattern for every d<=9, k, number of larger values", 328)

    tally = Tally()
    for d in range(3, 13):
        for k in range(1, d):
            g = {"big": k + 1, "small": k - 1}
            rows = ["big", "small"] + [("row", i) for i in range(d - 2)]
            cols = ["big", "small"] + [("column", i) for i in range(d - 2)]
            g.update({e: k for e in rows[2:] + cols[2:]})
            tally.add(works(rows, cols, g, d), (d, k))
    tally.report("Lemma 6 (P2): the pattern for every 3<=d<=12 and k", 65)

    tally = Tally()
    for q, n, jmax in cases:
        for j in range(2, jmax + 1):
            loops = [w for w in edge_classes(q, n, j) if tail(w, n) == head(w, n)]
            for c in range(n):
                tally.add(sorted(w for w in loops if label(w, n) == c)
                          == sorted(loops_with_label(q, n, j, c)), (q, n, j, c))
    tally.report("Section 8: the r loops of Q_j with each label", 69)

    tally = Tally()
    for q, n, jmax in cases:
        for j in range(2, jmax + 1):
            V = vertex_classes(q, n, j)
            number = {v: i for i, v in enumerate(V)}
            after = [[number[head(v + (x,), n)] for x in range(q)] for v in V]
            for v in range(len(V)):
                row = [int(i == v) for i in range(len(V))]
                for _ in range(j - 1):
                    new = [0] * len(V)
                    for i, value in enumerate(row):
                        for i2 in after[i]:
                            new[i2] += value
                    row = new
                tally.add(row == [n] * len(V), (q, n, j, v))
    tally.report("Section 8: exactly n walks of j-1 edges between any two vertices", 155)


def works(rows, cols, g, d):
    try:
        pattern(rows, cols, g, d)
        return True
    except Broken:
        return False


# ------------------------------------------------------------------ part 5: counting

def circuits_by_search(q, n, j, dropped):
    """The number of Eulerian circuits of Q_j without the edge `dropped`, by backtracking."""
    E = [w for w in edge_classes(q, n, j) if w != dropped]
    out = {}
    for i, w in enumerate(E):
        out.setdefault(tail(w, n), []).append((i, head(w, n)))
    used = [False] * len(E)
    start = tail(E[0], n)

    def extend(v, left):
        if left == 0:
            return int(v == start)
        total = 0
        for i, v2 in out[v]:
            if not used[i]:
                used[i] = True
                total += extend(v2, left - 1)
                used[i] = False
        return total

    used[0] = True
    return extend(head(E[0], n), len(E) - 1)


def spanning_trees(q, n, j, dropped):
    """The reduced Laplacian determinant of Q_j without the edge `dropped`, exactly."""
    number = {v: i for i, v in enumerate(vertex_classes(q, n, j))}
    V = len(number)
    L = [[Fraction(0)] * V for _ in range(V)]
    for w in edge_classes(q, n, j):
        if w != dropped:
            a, b = number[tail(w, n)], number[head(w, n)]
            L[a][a] += 1
            L[a][b] -= 1
    A = [row[1:] for row in L[1:]]
    det = Fraction(1)
    for c in range(V - 1):
        p = next((i for i in range(c, V - 1) if A[i][c]), None)
        if p is None:
            return 0
        if p != c:
            A[p], A[c] = A[c], A[p]
            det = -det
        det *= A[c][c]
        for i in range(c + 1, V - 1):
            if A[i][c]:
                f = A[i][c] / A[c][c]
                A[i] = [x - f * y if y else x for x, y in zip(A[i], A[c])]
    return det


def loops_with_label(q, n, j, c):
    return [tuple(n * b + (c * i) % n for i in range(j)) for b in range(q // n)]


def part_5():
    for q, n, j in [(2, 2, 2), (2, 2, 3), (2, 2, 4), (2, 2, 5), (3, 3, 2), (3, 3, 3), (4, 4, 2),
                    (4, 2, 2), (5, 5, 2), (6, 6, 2)]:
        totals = []
        for u in range(1, n):
            if gcd(u, n) == 1:
                c = (full_holonomy(q, n, j) - u) % n
                dropped = [None] if reaches_all_words(q, n, j) else loops_with_label(q, n, j, c)
                totals.append(sum(circuits_by_search(q, n, j, e) for e in dropped))
        check("Theorem 1(3), q=%d n=%d j=%d: circuits by search, one total for each unit" % (q, n, j),
              totals, [claimed_longest(q, n, j)] * len(totals))
    for q, n, j in [(2, 2, 6), (2, 2, 7), (4, 2, 3), (4, 4, 3), (4, 2, 4), (6, 2, 2), (6, 3, 2),
                    (6, 2, 3), (6, 3, 3), (8, 2, 2), (8, 4, 3), (10, 2, 2), (12, 2, 2), (3, 3, 4),
                    (5, 5, 3), (64, 2, 2)]:
        V = q ** (j - 1) // n
        every = reaches_all_words(q, n, j)
        trees = [spanning_trees(q, n, j, e)
                 for e in ([None] if every else [None, loops_with_label(q, n, j, n - 1)[0]])]
        degrees = factorial(q - 1) ** V
        total = trees[0] * degrees
        if not every:
            total = q // n * trees[1] * (degrees // (q - 1))       # one vertex has lost a loop
        same = [t * V == q ** (V - 1) for t in trees]
        # the number itself can have thousands of digits, so a failure prints digit counts only
        got = "agrees" if total == claimed_longest(q, n, j) else "differs, %d digits" % len(str(total))
        check("Theorem 1(3), q=%d n=%d j=%d: q^(V-1)/V spanning trees for V=%d, a count of %d digits"
              % (q, n, j, V, len(str(claimed_longest(q, n, j)))),
              (same, got), ([True] * len(trees), "agrees"))


# ------------------------------------------------------------------ part 6: examples

def binary_lengths(k, parity):
    """Lengths m of binary cyclic sequences with different k-windows and this parity of ones."""
    lengths = set()
    for m in range(1, 2 ** k + 1):
        for word in range(2 ** (m - 1) + 1):                # up to a shift the last bit is 0, or all are 1
            s = [word >> i & 1 for i in range(m)] if word < 2 ** (m - 1) else [1] * m
            if sum(s) % 2 == parity and len(set(windows(s, k))) == m:
                lengths.add(m)
                break
    return sorted(lengths)


def part_6():
    for k in (2, 3, 4):
        top = 2 ** k
        check("Corollary 8, windows of length %d: lengths with an even number of ones" % k,
              binary_lengths(k, 0), [m for m in range(1, top + 1) if m not in (2, top - 2)])
        check("Corollary 8, windows of length %d: lengths with an odd number of ones" % k,
              binary_lengths(k, 1), list(range(1, top)))

    tally = Tally()
    for n in range(2, 9):
        for r in range(1, 9):
            for j in range(1, 5):
                q = n * r
                whole = j == 1 or (n == 2 and q ** j // n % 4 == 2)
                tally.add(n * half(q, n, j) == (q ** j if whole else q ** j - n), (q, n, j))
    tally.report("n R_j equals the maximum in Theorem C of twisted-ring-clock-periods.md", 224)

    tally = Tally()
    for q, n in [(2, 2), (4, 2), (3, 3), (6, 6), (12, 6), (4, 4), (12, 12)]:
        for j in (1, 2, 3):
            for M in range(1, 400):
                least = 1
                for p in (2, 3):
                    while n % p == 0 and M % (least * p) == 0:
                        least *= p
                tally.add(bool(claimed_periods(q, n, j, M)) == (least <= half(q, n, j)), (q, n, j, M))
    tally.report("rings with a clock: the n-part of M is at most R_j", 8379)

    def clocks(q, n, M, j, P):
        kappa = [turn((x,), 1, n)[0] for x in range(q)]
        return [s for s in orbits(q, kappa, M) if len(s) == P == len(set(windows(s, j)))]

    check("q=2 j=3 M=3: 000111 is the only clock with 6 ticks", clocks(2, 2, 3, 3, 6), [[0, 0, 0, 1, 1, 1]])
    check("q=2 j=2 M=2: 0011 reads all four pairs", clocks(2, 2, 2, 2, 4), [[0, 0, 1, 1]])
    s = clocks(3, 3, 2, 2, 6)
    check("q=n=3 j=2 M=2: 001122 is the only clock with 6 ticks", s, [[0, 0, 1, 1, 2, 2]])
    check("... and it misses 02, 10, 21",
          sorted(set(product(range(3), repeat=2)) - set(windows(s[0], 2))), [(0, 2), (1, 0), (2, 1)])
    s = clocks(3, 3, 4, 2, 6)
    check("q=n=3 j=2 M=4: 002211 is the only clock with 6 ticks", s, [[0, 0, 2, 2, 1, 1]])
    check("q=4 n=2 j=2 M=7: 48 clocks with 14 ticks", len(clocks(4, 2, 7, 2, 14)), 48)
    check("q=6 n=2 j=2: 36 ticks, first ring 18, 20736000 clocks",
          (2 * half(6, 2, 2), half(6, 2, 2), claimed_longest(6, 2, 2)), (36, 18, 20736000))
    check("q=64 n=2: 64 ticks for one letter, 4094 for two, first rings 32 and 2047",
          [(2 * half(64, 2, j), half(64, 2, j)) for j in (1, 2)], [(64, 32), (4094, 2047)])
    check("q=2: the longest clocks are as many as binary de Bruijn sequences of order j-1, 3<=j<=12",
          [claimed_longest(2, 2, j) for j in range(3, 13)],
          [2 ** (2 ** (j - 2) - (j - 1)) for j in range(3, 13)])


def main():
    part_1()
    part_2()
    part_3()
    part_4()
    part_5()
    part_6()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
