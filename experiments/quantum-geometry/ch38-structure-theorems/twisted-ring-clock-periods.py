#!/usr/bin/env python3
"""Finite checks for the periods of relational clocks on a twisted ring
(section 38.56 of Geometric Intuition for Quantum Computing).

A state of the ring of length M is a word (s_0, ..., s_{M-1}) over a finite
alphabet A with a permutation kappa.  One step gives (s_1, ..., s_{M-1},
kappa(s_0)).  Equivalently, a state is a two-sided sequence with
s_{i+M} = kappa(s_i), and one step is the shift.  An orbit is j-timed if its
readings (s_i, ..., s_{i+j-1}) are different at different phases.

The program tests the statements of twisted-ring-clock-periods.md: by complete
enumeration of small rings, by running the constructions of the proofs and
verifying each resulting sequence letter by letter, by enumerating all
successor rules, and by exact determinants.  All arithmetic is exact.

Run from the repository root:
    python3 experiments/quantum-geometry/ch38-structure-theorems/twisted-ring-clock-periods.py
"""
import itertools
import sys
from fractions import Fraction
from math import factorial, gcd, lcm, prod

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


# ---------------------------------------------------------------------------
# Permutations of the alphabet, words, readings
# ---------------------------------------------------------------------------

def permutation(lengths):
    """The permutation with the given cycle lengths; letters are 0, 1, 2, ..."""
    k, a = [], 0
    for n in lengths:
        k += [a + (i + 1) % n for i in range(n)]
        a += n
    return k


def involution(q, f):
    """f fixed letters 0..f-1, then the pairs (f, f+1), (f+2, f+3), ..."""
    return permutation([1] * f + [2] * ((q - f) // 2))


def powers(k):
    """[identity, k, k^2, ..., k^(n-1)] with n the order of k."""
    one = list(range(len(k)))
    out, p = [one], list(k)
    while p != one:
        out.append(p)
        p = [k[x] for x in p]
    return out


def act(k, w):
    return tuple(k[x] for x in w)


def readings(s, j):
    p = len(s)
    return [tuple(s[(i + d) % p] for d in range(j)) for i in range(p)]


def is_clock(s, k, m, j):
    """One period s: shift by m equals k, and all len(s) readings are different."""
    p = len(s)
    return (all(s[(i + m) % p] == k[s[i]] for i in range(p))
            and len(set(readings(s, j))) == p)


def divisors(n):
    return [m for m in range(1, n + 1) if n % m == 0]


def falling(x, m):
    return prod(x - i for i in range(m))


def bound(q, f, j):
    """R_j of Theorem A: the moving j-timed periods are 2m with 1 <= m <= R_j."""
    if f >= 1 or j == 1 or (j == 2 and (q // 2) % 2 == 1):
        return (q ** j - f ** j) // 2
    return q ** j // 2 - 1


# ---------------------------------------------------------------------------
# Complete enumeration of small rings
# ---------------------------------------------------------------------------

def orbits(k, M):
    """One letter sequence (s_0 along one period) for every orbit of the ring."""
    seen = set()
    for s in itertools.product(range(len(k)), repeat=M):
        if s in seen:
            continue
        x, seq = s, []
        while True:
            seen.add(x)
            seq.append(x[0])
            x = x[1:] + (k[x[0]],)
            if x == s:
                break
        yield seq


RING_COUNTS = {}


def small_rings():
    families = [(2, 0, 14, 4), (3, 1, 8, 3), (4, 0, 7, 3), (4, 2, 7, 3), (5, 1, 6, 2), (5, 3, 6, 2),
                (6, 0, 5, 2), (6, 2, 5, 2), (6, 4, 5, 2), (7, 1, 4, 2), (7, 3, 4, 2), (7, 5, 4, 2),
                (8, 0, 4, 2), (8, 2, 4, 2), (8, 4, 4, 2), (8, 6, 4, 2)]
    for q, f, top, jmax in families:
        k, r = involution(q, f), (q - f) // 2
        periods, expected, states, formula, bad = {}, {}, [], [], [0, 0, 0]
        for M in range(1, top + 1):
            timed_states = 0
            found = {(j, kind): set() for j in range(1, jmax + 1) for kind in ("moving", "fixed")}
            for s in orbits(k, M):
                p = len(s)
                fixed = all(k[a] == a for a in s)
                m = p // 2
                bad[0] += (M % p == 0) != fixed
                bad[0] += not fixed and not (p % 2 == 0 and M % m == 0 and M // m % 2 == 1)
                for j in range(1, jmax + 1):
                    w = readings(s, j)
                    timed = len(set(w)) == p
                    following = {}
                    single = all(following.setdefault(w[i], s[(i + j) % p]) == s[(i + j) % p] for i in range(p))
                    bad[1] += single != timed
                    if timed:
                        found[j, "fixed" if fixed else "moving"].add(p)
                        timed_states += p if j == 1 else 0
                        if not fixed:
                            bad[2] += any(act(k, x) == x for x in w)
                            key = (q, f, j, M, p)
                            RING_COUNTS[key] = RING_COUNTS.get(key, 0) + 1
            odd = [m for m in divisors(M) if M // m % 2 == 1]
            for j in range(1, jmax + 1):
                periods[M, j] = (found[j, "moving"], found[j, "fixed"])
                expected[M, j] = ({2 * m for m in odd if m <= bound(q, f, j)},
                                  {m for m in divisors(M) if m <= f ** j})
            states.append(timed_states)
            formula.append(sum(2 ** m * falling(r, m) for m in odd) + sum(falling(f, m) for m in divisors(M)))
        name = "q=%d, f=%d, all states for M<=%d: " % (q, f, top)
        check(name + "no counterexample to Lemma 2, to Lemma 1, or to 'no fixed reading' in Theorem A(2)",
              bad, [0, 0, 0])
        check(name + "moving and fixed j-timed periods for j<=%d (Theorem A) and the number of 1-timed "
              "states (Proposition D)" % jmax, (periods, states), (expected, formula))


# ---------------------------------------------------------------------------
# Successor rules (Lemma 4)
# ---------------------------------------------------------------------------

def successor(X, k):
    """Lemma 4(a), (b) for an invariant balanced set X of words with trivial stabiliser.

    Returns (rule, mu, twist, classes).  The rule is a bijection of X that commutes
    with k and maps w to a word beginning with w_2...w_j.  Its cycles on X/<k> are
    merged as far as possible; classes is their final number.  If classes == 1, then
    mu = |X|/n and rule^mu = k^twist.
    """
    pw = powers(k)
    n = len(pw)

    def orbit(w):
        return [act(p, w) for p in pw]

    into, out = {}, {}
    for w in sorted(X):
        into.setdefault(w[1:], []).append(w)
        out.setdefault(w[:-1], []).append(w)
    if {u: len(v) for u, v in into.items()} != {u: len(v) for u, v in out.items()}:
        raise ValueError("the set is not balanced")
    rule, done = {}, set()
    for u in sorted(into):
        if u in done:
            continue
        images = orbit(u)
        done.update(images)
        stabiliser = [pw[e] for e in range(n) if images[e] == u]

        def representatives(words):
            covered, reps = set(), []
            for w in words:
                if w not in covered:
                    reps.append(w)
                    covered.update(act(p, w) for p in stabiliser)
            return reps

        for x, y in zip(representatives(into[u]), representatives(out[u])):
            rule.update(zip(orbit(x), orbit(y)))
    label, members = {}, {}
    for w in sorted(X):
        if w in label:
            continue
        name, stack, found = len(members), [w], []
        label[w] = name
        while stack:
            x = stack.pop()
            found.append(x)
            for y in (rule[x], act(k, x)):
                if y not in label:
                    label[y] = name
                    stack.append(y)
        members[name] = found
    for u in sorted(into):
        e = into[u][0]
        for e2 in into[u][1:]:
            if label[e] != label[e2]:
                for a, b in zip(orbit(e), orbit(e2)):
                    rule[a], rule[b] = rule[b], rule[a]
                big, small = sorted((label[e], label[e2]), key=lambda c: -len(members[c]))
                for x in members[small]:
                    label[x] = big
                members[big] += members.pop(small)
    mu = len(X) // n
    if len(members) > 1:
        return rule, mu, None, len(members)
    e = x = min(X)
    for _ in range(mu):
        x = rule[x]
    return rule, mu, orbit(e).index(x), 1


def adjust(rule, k, twist, target):
    """Lemma 4(c): change the twist to the target through stabilisers of vertices."""
    pw = powers(k)
    n = len(pw)
    shifts = {}
    for w in sorted(rule):
        for c in range(1, n):
            if c not in shifts and act(pw[c], w[1:]) == w[1:]:
                shifts[c] = w
    reach, front = {twist % n: []}, [twist % n]
    while front and target % n not in reach:
        new = []
        for a in front:
            for c in shifts:
                b = (a + c) % n
                if b not in reach:
                    reach[b] = reach[a] + [c]
                    new.append(b)
        front = new
    if target % n not in reach:
        return False
    for c in reach[target % n]:
        e = [act(p, shifts[c]) for p in pw]
        old = [rule[x] for x in e]
        for i, x in enumerate(e):
            rule[x] = old[(i + c) % n]
    return True


def letters_along(rule):
    """The first letters along the cycle of the rule through its least word."""
    start = x = min(rule)
    s = []
    while True:
        s.append(x[0])
        x = rule[x]
        if x == start:
            return s


# ---------------------------------------------------------------------------
# The constructions of sections 5 to 7: blocks, matchings, swaps
# ---------------------------------------------------------------------------

def matchings(tails, heads, parallel, partial, count):
    """The first `count` further perfect matchings of statement (M).

    partial maps a tail to (head, number of the parallel edge).  All matchings
    returned avoid a perfect matching M_0 that contains the partial one.
    """
    used = {h for h, _ in partial.values()}
    free = [h for h in heads if h not in used]
    base = {t: partial[t] if t in partial else (free.pop(), 0) for t in tails}
    order, a = [base[t][0] for t in tails], len(tails)
    out = [{t: (base[t][0], 1 - base[t][1]) for t in tails}] if parallel == 2 else []
    out += [{t: (order[(x + i) % a], c) for x, t in enumerate(tails)}
            for i in range(1, a) for c in range(parallel)]
    if count > len(out):
        raise ValueError("not enough matchings")
    return out[:count]


class Graph:
    """Edge classes of words of length j modulo an involution, or modulo nothing."""

    def __init__(self, q, k):
        self.q, self.k = q, k
        self.trivial = k == list(range(q))

    def cls(self, w):
        return min(w, act(self.k, w))

    def is_edge(self, w):
        return self.trivial or act(self.k, w) != w

    def components(self, Y):
        parent = {}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for w in Y:
            a, b = self.cls(w[:-1]), self.cls(w[1:])
            parent.setdefault(a, a)
            parent.setdefault(b, b)
            parent[find(a)] = find(b)
        return {x: find(x) for x in parent}

    def connect(self, Y):
        """Lemma 5: exchange heads inside a block until the edge set is connected."""
        Y = set(Y)
        while True:
            comp = self.components(Y)
            if len(set(comp.values())) == 1:
                return Y
            blocks = {}
            for w in sorted(Y):
                u = self.cls(w[1:-1])
                blocks.setdefault(u, []).append(w if w[1:-1] == u else act(self.k, w))
            swap = None
            for words in blocks.values():
                parts = {}
                for w in words:
                    parts.setdefault(comp[self.cls(w[:-1])], []).append(w)
                for left, right in itertools.combinations(parts.values(), 2):
                    for e, g in itertools.product(left, right):
                        a, b = e[:-1] + g[-1:], g[:-1] + e[-1:]
                        if self.is_edge(a) and self.is_edge(b):
                            swap = (e, g, a, b)
                            break
                    if swap:
                        break
                if swap:
                    break
            if swap is None:
                raise ValueError("no swappable pair although the set is not connected")
            e, g, a, b = map(self.cls, swap)
            Y -= {e, g}
            Y |= {a, b}

    def rule(self, Y, target):
        """Connect Y and return a successor with a single class cycle and the wanted twist."""
        Y = self.connect(Y)
        X = Y if self.trivial else Y | {act(self.k, w) for w in Y}
        rule, _, twist, classes = successor(X, self.k)
        if classes != 1 or not (twist == target or adjust(rule, self.k, twist, target)):
            raise ValueError("the wanted twist is not reached")
        return rule


MEMO = {}


def closed_sequence(a, j, L):
    """Theorem 8: a cyclic sequence of length L <= a^j with different j-readings."""
    key = ("closed", a, j, L)
    if key not in MEMO:
        if L <= a:
            s = list(range(L))
        elif L <= a ** (j - 1):
            s = closed_sequence(a, j - 1, L)
        else:
            c = (L - 1) % a ** (j - 1) + 1
            times = (L - c) // a ** (j - 1)
            Y = set(readings(closed_sequence(a, j - 1, c), j))
            inside = {}
            for w in Y:
                inside.setdefault(w[1:-1], {})[w[0]] = (w[-1], 0)
            for u in itertools.product(range(a), repeat=j - 2):
                for match in matchings(range(a), range(a), 1, inside.get(u, {}), times):
                    Y |= {(x,) + u + (y,) for x, (y, _) in match.items()}
            s = letters_along(Graph(a, list(range(a))).rule(Y, 0))
        MEMO[key] = s
    return MEMO[key]


def moving_clock(q, f, j, m):
    """Proposition 7 (f >= 1, or j = 1): period 2m, half turn kappa, different j-readings."""
    key = ("clock", q, f, j, m)
    if key in MEMO:
        return MEMO[key]
    k, r = involution(q, f), (q - f) // 2
    if j == 1:
        a = [f + 2 * i for i in range(m)]
        return a + [k[x] for x in a]
    N1 = (q ** (j - 1) - f ** (j - 1)) // 2
    if m <= N1:
        return moving_clock(q, f, j - 1, m)
    graph, step = Graph(q, k), r * f ** (j - 2)
    if m <= 2 * N1 + 1:
        times, l, c = 1, 0, m - N1 - 1                         # Family 1
    else:
        times = l = 1                                          # Family 2
        while m > (times + 1) * N1 + l * step:
            if times == l or l == f:
                times += 1
            else:
                l += 1
        c = m - times * N1 - l * step
    Y = {graph.cls(w) for w in readings(moving_clock(q, f, j - 1, c), j)[:c]} if c else set()
    letters, inside = [f + 2 * i for i in range(r)], {}
    for w in Y:
        u = graph.cls(w[1:-1])
        inside.setdefault(u, []).append(w if w[1:-1] == u else act(k, w))
    for u in sorted({graph.cls(v) for v in itertools.product(range(q), repeat=j - 2)}):
        words = inside.get(u, [])
        if act(k, u) != u:
            for match in matchings(range(q), range(q), 1, {w[0]: (w[-1], 0) for w in words}, times):
                Y |= {graph.cls((x,) + u + (y,)) for x, (y, _) in match.items()}
            continue
        partial = {}
        for w in words:
            w = w if w[0] in letters else act(k, w)
            partial[w[0]] = (w[-1], 0) if w[-1] in letters else (k[w[-1]], 1)
        new = [(x,) + u + (k[y] if c2 else y,)
               for match in matchings(letters, letters, 2, partial, times - l) for x, (y, c2) in match.items()]
        if l == 0 and u == (0,) * (j - 2):
            e = new.pop()
            new += [e[:-1] + (0,), (0,) + e[1:]]
        for x in range(f):
            if l and (x + sum(u)) % f < l:
                new += [(x,) + u + (y,) for y in letters] + [(y,) + u + (x,) for y in letters]
        Y |= {graph.cls(w) for w in new}
    if len(Y) != m:
        raise ValueError("wrong size")
    MEMO[key] = letters_along(graph.rule(Y, 1))
    return MEMO[key]


def parity_rule(q, j, m, parity):
    """Section 7 (f = 0, j >= 2, 1 <= m < q^j/2): successor on 2m words with the given twist."""
    key = ("parity", q, j, m, parity)
    if key in MEMO:
        return MEMO[key]
    k, r = involution(q, 0), q // 2
    graph = Graph(q, k)
    if j == 2:
        T = set(readings(closed_sequence(r, 2, m if m <= r * r else m - r * r), 2))
        if m <= r * r:
            single, Y = sorted(T), set()
        else:
            single = sorted(set(itertools.product(range(r), repeat=2)) - T)
            Y = {(2 * x, 2 * y + c) for x, y in T for c in (0, 1)}
        flip = (parity + (len(T) if Y else 0)) % 2
        Y |= {(2 * x, 2 * y + (flip if i == 0 else 0)) for i, (x, y) in enumerate(single)}
        Y = {graph.cls(w) for w in Y}
    else:
        N1 = q ** (j - 1) // 2
        times, c = divmod(m, N1)
        total = times * (q ** (j - 1) // 4) % 2
        middle = sorted({graph.cls(v) for v in itertools.product(range(q), repeat=j - 2)})
        Y, inside = set(), {}
        if c:
            low = parity_rule(q, j - 1, c, (parity + total) % 2)
            Y = {graph.cls(w + low[w][-1:]) for w in low}
            for w in Y:
                u = graph.cls(w[1:-1])
                w = w if w[1:-1] == u else act(k, w)
                inside.setdefault(u, {})[w[0]] = (w[-1], 0)
            for u in middle:
                for match in matchings(range(q), range(q), 1, inside.get(u, {}), times):
                    Y |= {graph.cls((x,) + u + (y,)) for x, (y, _) in match.items()}
        else:
            alt, con = graph.cls(tuple(i % 2 for i in range(j))), (0,) * j
            for u in middle:
                # the matchings x + y = t partition the block
                match = [{graph.cls((x,) + u + ((t - x) % q,)) for x in range(q)} for t in range(q)]
                if total != parity:
                    match.sort(key=lambda e: (alt in e, con not in e))
                    match[:times] = [e - {con} for e in match[:times]]
                Y = Y.union(*match[:times])
            if total != parity:
                Y.add(alt)
    if len(Y) != m:
        raise ValueError("wrong size")
    MEMO[key] = graph.rule(Y, parity)
    return MEMO[key]


def realised(q, f, j, values):
    """The m in values for which the construction gives a verified clock of period 2m."""
    k, out = involution(q, f), []
    for m in values:
        try:
            s = moving_clock(q, f, j, m) if f or j == 1 else letters_along(parity_rule(q, j, m, 1))
        except ValueError:
            continue
        if len(s) == 2 * m and is_clock(s, k, m, j):
            out.append(m)
    return out


def constructions():
    good = all(len(s) == L and len(set(readings(s, j))) == L
               for a, j in [(1, 1), (2, 1), (2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (4, 2), (4, 3), (5, 2)]
               for L in range(1, a ** j + 1) for s in [closed_sequence(a, j, L)])
    check("Theorem 8: closed sequences with different j-readings built for every length <= a^j, ten pairs (a,j)",
          good, True)
    for q, f, j in [(3, 1, 2), (3, 1, 3), (3, 1, 4), (4, 2, 2), (4, 2, 3), (5, 1, 2), (5, 1, 3), (5, 3, 2),
                    (5, 3, 3), (6, 2, 2), (6, 4, 2), (6, 4, 3), (7, 3, 2), (7, 5, 2), (8, 2, 2), (8, 6, 2),
                    (10, 8, 2)]:
        everything = list(range(1, bound(q, f, j) + 1))
        check("q=%d, f=%d, j=%d: the construction gives a clock of period 2m for every m<=%d"
              % (q, f, j, len(everything)), realised(q, f, j, everything), everything)
    for q, j in [(2, 2), (2, 3), (2, 4), (2, 5), (2, 6), (4, 2), (4, 3), (4, 4), (6, 2), (6, 3), (8, 2),
                 (8, 3), (10, 2)]:
        half = q ** j // 2
        below = list(range(1, half))
        k = involution(q, 0)
        rule, _, twist, classes = successor(list(itertools.product(range(q), repeat=j)), k)
        top = twist == 1 and is_clock(letters_along(rule), k, half, j)
        check("q=%d, f=0, j=%d: clocks for every m<%d; m=%d has twist %d and is %s"
              % (q, j, half, half, q ** j // 4 % 2, "possible" if bound(q, 0, j) == half else "impossible"),
              (realised(q, 0, j, below), classes, twist, top),
              (below, 1, q ** j // 4 % 2, bound(q, 0, j) == half))


# ---------------------------------------------------------------------------
# Theorem B: the number of longest clocks
# ---------------------------------------------------------------------------

def longest_clocks(q, f, j):
    r, N0 = (q - f) // 2, f ** (j - 1)
    top = factorial(q) ** ((q ** (j - 1) - N0) // 2) * (2 ** r * factorial(r)) ** N0
    return Fraction(top, q ** (j - 1) * (q - f))


def all_successors(q, f, j):
    """(number of successors on E_j, single cycles, single cycles modulo kappa)."""
    k = involution(q, f)
    E = [w for w in itertools.product(range(q), repeat=j) if act(k, w) != w]
    index = {w: i for i, w in enumerate(E)}
    twin = [index[act(k, w)] for w in E]
    into, out = {}, {}
    for i, w in enumerate(E):
        into.setdefault(w[1:], []).append(i)
        out.setdefault(w[:-1], []).append(i)
    options, done = [], set()
    for u in into:
        if u in done:
            continue
        done |= {u, act(k, u)}
        if act(k, u) != u:
            choices = [list(zip(into[u], p)) for p in itertools.permutations(out[u])]
        else:
            left = [i for i in into[u] if i < twin[i]]
            right = [i for i in out[u] if i < twin[i]]
            choices = [[(x, twin[y] if turn else y) for x, y, turn in zip(left, p, turns)]
                       for p in itertools.permutations(right)
                       for turns in itertools.product((0, 1), repeat=len(left))]
        options.append([[z for x, y in choice for z in ((x, y), (twin[x], twin[y]))] for choice in choices])
    rule, total, single, modulo = [0] * len(E), 0, 0, 0
    for choice in itertools.product(*options):
        for pairs in choice:
            for x, y in pairs:
                rule[x] = y
        x, n, first = rule[0], 1, None
        while x:
            if first is None and x == twin[0]:
                first = n
            x = rule[x]
            n += 1
        total += 1
        single += n == len(E)
        modulo += 2 * (first or n) == len(E)
    return total, single, modulo


def determinant(M):
    """Fraction-free elimination."""
    M, sign, last = [row[:] for row in M], 1, 1
    for i in range(len(M) - 1):
        if M[i][i] == 0:
            p = next((a for a in range(i + 1, len(M)) if M[a][i]), None)
            if p is None:
                return 0
            M[i], M[p], sign = M[p], M[i], -sign
        for a in range(i + 1, len(M)):
            for b in range(i + 1, len(M)):
                M[a][b] = (M[a][b] * M[i][i] - M[a][i] * M[i][b]) // last
        last = M[i][i]
    return sign * M[-1][-1] if M else 1


def spanning_fraction(q, f, j):
    """t / prod(deg v) for the quotient graph; t is the number of spanning trees."""
    graph = Graph(q, involution(q, f))
    vertices = sorted({graph.cls(v) for v in itertools.product(range(q), repeat=j - 1)})
    index = {v: i for i, v in enumerate(vertices)}
    L, degree = [[0] * len(vertices) for _ in vertices], [0] * len(vertices)
    for w in itertools.product(range(q), repeat=j):
        if graph.is_edge(w) and graph.cls(w) == w:
            a, b = index[graph.cls(w[:-1])], index[graph.cls(w[1:])]
            degree[a] += 1
            L[a][a] += 1
            L[a][b] -= 1
    return Fraction(determinant([row[1:] for row in L[1:]]), prod(degree))


def counting():
    for q, f, j in [(3, 1, 1), (5, 1, 1), (7, 3, 1), (3, 1, 2), (4, 2, 2), (5, 3, 2), (6, 4, 2), (3, 1, 3)]:
        total, single, modulo = all_successors(q, f, j)
        check("q=%d, f=%d, j=%d: %d successor rules, %d single cycles, probability 1/%d (Theorem B)"
              % (q, f, j, total, single, q ** (j - 1) * (q - f)),
              (single, Fraction(single, total), modulo),
              (longest_clocks(q, f, j), Fraction(1, q ** (j - 1) * (q - f)), 2 * single))
    for q, j in [(2, 2), (2, 3), (2, 4), (4, 2)]:
        total, single, modulo = all_successors(q, 0, j)
        possible = j == 2 and q // 2 % 2 == 1
        check("q=%d, f=0, j=%d: a class cycle has probability 2/q^j, and it is a clock iff j=2 and q/2 is odd"
              % (q, j), (Fraction(modulo, total), single), (Fraction(2, q ** j), modulo if possible else 0))
    cases = [(3, 1, 2), (3, 1, 3), (3, 1, 4), (4, 2, 2), (4, 2, 3), (5, 1, 2), (5, 1, 3), (5, 3, 2), (5, 3, 3),
             (6, 2, 2), (6, 2, 3), (6, 4, 3), (7, 3, 2), (8, 2, 2), (64, 8, 2)]
    check("spanning trees divided by the product of degrees equals 2/(q^(j-1)(q-f)), 15 cases with f>=1 "
          "including (64,8,2)", [spanning_fraction(*c) for c in cases],
          [Fraction(2, q ** (j - 1) * (q - f)) for q, f, j in cases])
    check("the same fraction for f=0 is 2/q^j, cases (2,3), (4,2), (4,3), (6,2)",
          [spanning_fraction(q, 0, j) for q, j in [(2, 3), (4, 2), (4, 3), (6, 2)]],
          [Fraction(2, q ** j) for q, j in [(2, 3), (4, 2), (4, 3), (6, 2)]])
    got, expected = {}, {}
    for (q, f, j, M, p), number in RING_COUNTS.items():
        if p == q ** j - f ** j and (f or j == 1):
            got[q, f, j, M], expected[q, f, j, M] = number, longest_clocks(q, f, j)
    check("number of longest clocks in the %d enumerated cases (q,f,j,M) that have one, f>=1 or j=1 (Theorem B)" % len(got),
          got, expected)
    check("among them 2 orbits for (q,f,j)=(3,1,2) and 12 for (4,2,2)",
          (got.get((3, 1, 2, 4)), got.get((4, 2, 2, 6))), (2, 12))


# ---------------------------------------------------------------------------
# Theorem C: cyclic groups
# ---------------------------------------------------------------------------

def free_words(lengths, j):
    size = [n for n in lengths for _ in range(n)]
    n = lcm(*lengths)
    return [w for w in itertools.product(range(len(size)), repeat=j) if lcm(*(size[x] for x in w)) == n]


def longest(lengths, j, P):
    """L of Theorem C."""
    n, d = lcm(*lengths), gcd(*lengths)
    return P if j == 1 or d == 1 or (d == 2 and P // n % 4 == 2) else P - n


def mobius(n):
    primes = [p for p in range(2, n + 1) if n % p == 0 and all(p % a for a in range(2, p))]
    return 0 if any(n % (p * p) == 0 for p in primes) else (-1) ** len(primes)


def exists(k, j, m, t):
    """Exhaustive search for a sequence with shift by m equal to k^t and nm different readings."""
    pw = powers(k)
    n, turn = len(pw), pw[t % len(pw)]
    s, used = [], set()

    def extend():
        if len(s) == m:
            e = list(s)
            while len(e) < n * m:
                e.append(turn[e[-m]])
            return is_clock(e, turn, m, j)
        for a in range(len(k)):
            s.append(a)
            new = [act(p, s[-j:]) for p in pw] if len(s) >= j else []
            if not new or (new[0] not in used and len(set(new)) == n):
                used.update(new)
                if extend():
                    return True
                used.difference_update(new)
            s.pop()
        return False

    return extend()


def cyclic_groups():
    # complete enumeration of rings
    got, expected = {}, {}
    for lengths, j, top in [((3,), 1, 7), ((3,), 2, 8), ((3, 1), 1, 6), ((3, 1), 2, 6), ((4,), 1, 6), ((4,), 2, 6),
                            ((4, 2), 1, 4), ((4, 1), 1, 5), ((5,), 1, 5), ((5,), 2, 5), ((6,), 1, 4), ((6, 1), 1, 4)]:
        k, pw = permutation(lengths), powers(permutation(lengths))
        n, L = len(pw), longest(lengths, j, len(free_words(lengths, j)))
        for M in range(1, top + 1):
            best = 0
            for s in orbits(k, M):
                p = len(s)
                if p > best and p // gcd(p, M) == n and len(set(readings(s, j))) == p:
                    best = p
            got[lengths, j, M] = (best == L, best <= L)
            expected[lengths, j, M] = (M % (L // n) == 0 and gcd(M // (L // n), n) == 1, True)
    check("Theorem C on %d completely enumerated rings, 12 pairs of cycle type and j: the longest faithful "
          "timed period is at most L, and equals L iff M = tL/n with gcd(t,n)=1" % len(got), got, expected)
    # exhaustive search over all twists: nothing longer than L
    cases = [((3,), 1), ((3,), 2), ((3,), 3), ((3, 1), 2), ((3, 3), 1), ((4,), 2), ((4, 1), 2), ((4, 2), 2),
             ((5,), 2), ((5, 1), 2), ((2,), 2), ((2,), 3), ((2,), 4), ((2, 2), 2), ((2, 1), 3), ((6,), 2),
             ((6, 1), 1), ((2, 2, 2), 2)]
    got, expected = {}, {}
    for lengths, j in cases:
        k, P = permutation(lengths), len(free_words(lengths, j))
        n, L = lcm(*lengths), longest(lengths, j, P)
        for m in range(L // n, P // n + 1):
            for t in [t for t in range(1, n) if gcd(t, n) == 1]:
                got[lengths, j, m, t] = exists(k, j, m, t)
                expected[lengths, j, m, t] = n * m == L
    check("Theorem C: exhaustive search over all twists in 18 cases finds period L and nothing longer",
          got, expected)
    # larger cases through the construction of the proof
    cases = [((3,), 4), ((3, 3), 2), ((3, 3, 1), 2), ((4,), 3), ((4, 2), 3), ((4, 2, 1), 2), ((4, 4), 2), ((6,), 2),
             ((6, 2), 2), ((6, 3), 2), ((6, 2, 3), 2), ((6, 6), 2), ((6,), 3), ((6, 4, 12), 2), ((12,), 2),
             ((5, 5), 2), ((9, 3), 2), ((9, 3, 1), 2), ((10, 2), 2), ((8, 2), 2), ((2, 2, 2), 3), ((7,), 3),
             ((2, 1, 1), 4)]
    count, values, clocks = [], [], []
    for lengths, j in cases:
        k, E = permutation(lengths), free_words(lengths, j)
        pw = powers(k)
        n, d, P = len(pw), gcd(*lengths), len(E)
        L = longest(lengths, j, P)
        count.append(P == sum(mobius(a) * sum(pw[n // a % n][x] == x for x in range(len(k))) ** j
                              for a in divisors(n)))
        k0 = P // (n * d) * (d * (d - 1) // 2) % d
        rule, mu, twist, classes = successor(E, k)
        values.append(classes == 1 and (twist - k0) % d == 0
                      and (L == P) == any(gcd(k0 + d * i, n) == 1 for i in range(n // d)))
        for t in [t for t in range(1, n) if gcd(t, n) == 1]:
            inverse = pow(t, -1, n)
            if L == P:
                X = E
            else:
                b = next(x for x in range(len(k)) if len({p[x] for p in pw}) == n)
                w = tuple(pw[(k0 - inverse) * i % n][b] for i in range(j))
                X = set(E) - {act(p, w) for p in pw}
            rule, mu, twist, classes = successor(X, k)
            fine = classes == 1 and (twist == inverse or adjust(rule, k, twist, inverse))
            s = letters_along(rule) if fine else []
            clocks.append(len(s) == L and is_clock(s, k, t * mu, j))
    check("number of words with trivial stabiliser from Moebius inversion, 23 larger cases", count, [True] * 23)
    check("the possible twists form the coset k_0 + dZ, and it contains a unit iff L = P_j, same cases",
          values, [True] * 23)
    check("a faithful clock of period L built and verified for every twist t prime to n, %d pairs (case, t)"
          % len(clocks), clocks, [True] * len(clocks))


def counterexample():
    lengths = (1, 2, 3, 5)
    k, E = permutation(lengths), free_words(lengths, 3)
    check("cycle type (1,2,3,5), j=3: 180 words with trivial stabiliser, in two components",
          (len(E), successor(E, k)[3]), (180, 2))
    s = []
    for i in range(90):
        s.append((1, 3, 6)[i] if i < 3 else k[s[i - 3]])
    check("the sequence (1,3,6) on the ring M=3 is a 3-timed clock of period 90", is_clock(s, k, 3, 3), True)
    kind = [n for n in lengths for _ in range(n)]
    order = {(2, 3, 5), (3, 5, 2), (5, 2, 3)}
    cyclic = {w for w in E if tuple(kind[x] for x in w) in order}
    closed = all((w[1:] + (x,) in cyclic) == (w in cyclic) for w in E for x in range(11) if w[1:] + (x,) in set(E))
    check("each cyclic order of the three types gives 90 words, and no step changes the order",
          (len(cyclic), closed), (90, True))


# ---------------------------------------------------------------------------
# The ring of section 38.56
# ---------------------------------------------------------------------------

def kappa6(s):
    out = 0
    for i in range(3):
        g, p = s >> (2 * i + 1) & 1, s >> (2 * i) & 1
        out |= (1 - p) << (2 * i + 1) | (1 - g) << (2 * i)
    return out


def book():
    k = [kappa6(s) for s in range(64)]
    check("kappa_6 is an involution with the 8 fixed addresses of (38.56.3)",
          (all(k[k[s]] == s for s in range(64)), [s for s in range(64) if k[s] == s]),
          (True, [21, 22, 25, 26, 37, 38, 41, 42]))
    for j, m in ((1, 28), (2, 2016)):
        X = [w for w in itertools.product(range(64), repeat=j) if act(k, w) != w]
        rule, mu, twist, classes = successor(X, k)
        fine = classes == 1 and (twist == 1 or adjust(rule, k, twist, 1))
        s = letters_along(rule) if fine else []
        check("kappa_6, %d-shell reading: a longest clock of period %d on the ring M=%d, built and verified"
              % (j, 2 * m, m), (mu, len(s), is_clock(s, k, m, j)), (m, 2 * m, True))
    some = [1, 28, 29, 30, 57, 58, 500, 1008, 1500, 2015, 2016]
    check("q=64, f=8, j=2: clocks of period 2m for m = 1, 28, 29, 30, 57, 58, 500, 1008, 1500, 2015, 2016",
          realised(64, 8, 2, some), some)
    x, path = (0, 1, 2, 43), []
    while not path or x != path[0]:
        path.append(x)
        x = x[1:] + (k[x[0]],)
    check("the orbit of 0xAC2040 has period 8 and the readings 0,1,2,43,63,61,62,40",
          (sum(a << 6 * i for i, a in enumerate(path[0])), [y[0] for y in path]),
          (0xAC2040, [0, 1, 2, 43, 63, 61, 62, 40]))

    def states(M):
        return (sum(2 ** m * falling(28, m) for m in divisors(M) if M // m % 2 == 1),
                sum(falling(8, m) for m in divisors(M)))

    def best(M, j):
        return max([2 * m for m in divisors(M) if M // m % 2 == 1 and m <= bound(64, 8, j)], default=0)

    check("M=4: 7862400 moving and 1744 fixed states on one-shell-timed orbits", states(4), (7862400, 1744))
    check("M=4: the only period of a moving timed orbit is 8, for one shell and for two",
          [best(4, 1), best(4, 2)], [8, 8])
    check("one shell: no moving clock iff 32 divides M, period 56 iff M is an odd multiple of 28 (M<=1000)",
          ([M for M in range(1, 1001) if best(M, 1) == 0], [M for M in range(1, 1001) if best(M, 1) == 56]),
          (list(range(32, 1001, 32)), list(range(28, 1001, 56))))
    check("two shells: no moving clock iff 2048 divides M, period 4032 iff M is an odd multiple of 2016 (M<=7000)",
          ([M for M in range(1, 7001) if best(M, 2) == 0], [M for M in range(1, 7001) if best(M, 2) == 4032]),
          ([2048, 4096, 6144], [2016, 6048]))
    one, two = longest_clocks(64, 8, 1), longest_clocks(64, 8, 2)
    check("number of longest clocks: 2^28 28!/56 for one shell, a number with 2795 digits for two",
          (one, two.denominator, 10 ** 2794 <= two < 10 ** 2795),
          (Fraction(2 ** 28 * factorial(28), 56), 1, True))


def main():
    small_rings()
    constructions()
    counting()
    cyclic_groups()
    counterexample()
    book()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
