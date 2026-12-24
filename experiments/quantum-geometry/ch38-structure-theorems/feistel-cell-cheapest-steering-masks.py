#!/usr/bin/env python3
"""Finite checks for the cheapest masks that steer a Feistel cell
(sections 38.53 and 38.54 of Geometric Intuition for Quantum Computing).

A cell on a ring of d axes has positions p, n (d bits each, p the previous one) and a
private word u of d digits in {0,1,2,3}.  Axis k reads 0, 1, n_{k+1}, 1 + n_{k+1} n_{k+2}
for the digit 0, 1, 2, 3, and F(n,u) collects these bits.  One tick with field E and
mask D sends (p, n, u) to (n, p + F(n,u) + E, R(u + D)), where R moves each digit
0 -> 1 -> 3 -> 0 and fixes 2.  The cost of a mask is its number of 1-bits.  For d = 3
this is the 12-bit cell of section 38.53.

Words are stored as integers: bit k of a position is axis k, and bits 2k, 2k+1 of a
private word or mask are the digit of axis k.  Tables of F and R are built from the
definition.  Brute force runs the tick itself.  The predictions use only the formulas of
feistel-cell-cheapest-steering-masks.md.  "Sample" marks inputs drawn from a pseudo-random
generator with a fixed seed.

Run from the repository root:
    python3 experiments/quantum-geometry/ch38-structure-theorems/feistel-cell-cheapest-steering-masks.py
"""
import itertools
import random
import sys
from collections import Counter
from operator import itemgetter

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
# The cell, from the definition
# ---------------------------------------------------------------------------

MU = (0, 2, 3, 1)
NEXT = tuple(MU[m ^ 2] ^ 2 for m in range(4))          # r_2 of (38.53.3)
BACK = tuple(NEXT.index(m) for m in range(4))


def gate(y, z, m):                                      # (38.53.2)
    return (0, 1, y, 1 ^ (y & z))[m]


def bit(x, k):
    return x >> k & 1


def digit(u, k):
    return u >> 2 * k & 3


def word(digits):
    return sum(m << 2 * k for k, m in enumerate(digits))


def wt(x):
    return bin(x).count("1")


class Cell:
    """The cell on d axes.  Axis k reads the bits first[k] and second[k] (ring: k+1, k+2)."""

    def __init__(self, d, first=None, second=None):
        self.d, self.positions, self.words = d, 1 << d, 1 << 2 * d
        self.first = first or [(k + 1) % d for k in range(d)]
        self.second = second or [(k + 2) % d for k in range(d)]
        self.F = [[sum(gate(bit(n, self.first[k]), bit(n, self.second[k]), digit(u, k)) << k
                       for k in range(d)) for u in range(self.words)] for n in range(self.positions)]
        self.R = [word(NEXT[digit(u, k)] for k in range(d)) for u in range(self.words)]
        self.weight = [wt(x) for x in range(self.words)]
        self.by_weight = sorted(range(self.words), key=lambda x: (self.weight[x], x))
        self.flip = [itemgetter(*(v ^ (1 << b) for v in range(self.words))) for b in range(2 * d)]
        self.load = itemgetter(*self.R)

    def tick(self, state, field, mask):                 # (38.53.4)
        p, n, u = state
        return n, p ^ self.F[n][u] ^ field, self.R[u ^ mask]

    def run(self, state, fields, masks):
        """Positions after ticks 1, 2, ...; one tick per field, missing masks are 0."""
        out = []
        for j, field in enumerate(fields):
            state = self.tick(state, field, masks[j] if j < len(masks) else 0)
            out.append(state[1])
        return out

    def state_with(self, x1, c, u, n=0, field=0):
        """A state with word u, position x1 after tick 1 (field given) and c = n + second field."""
        return (x1 ^ self.F[n][u] ^ field, n, u), (field, n ^ c)

    # least cost of masks for ticks 1..T, for every state and one target, by backward search
    def last_layer(self, q, field=0):
        size = range(self.positions)
        return [[[0 if p ^ f ^ field == q else 99 for f in self.F[n]] for n in size] for p in size]

    def layer_before(self, value, field=0):
        size = range(self.positions)
        relaxed = [[None] * self.positions for _ in size]
        for n in size:
            for n2 in size:
                a = self.load(value[n][n2])
                for swap in self.flip:
                    a = tuple([x if x <= y else y + 1 for x, y in zip(a, swap(a))])
                relaxed[n][n2] = a
        return [[[relaxed[n][p ^ f ^ field][u] for u, f in enumerate(self.F[n])] for n in size] for p in size]


def ring_tick(d, state, field, mask):
    """One tick on a ring of any length, without tables."""
    p, n, u = state
    out = sum(gate(bit(n, (k + 1) % d), bit(n, (k + 2) % d), digit(u, k)) << k for k in range(d))
    return n, p ^ out ^ field, word(NEXT[digit(u ^ mask, k)] for k in range(d))


CELLS = {d: Cell(d) for d in (1, 2, 3, 4)}
C3 = CELLS[3]
REST = (0, 0, 42)


# ---------------------------------------------------------------------------
# Formulas of the note
# ---------------------------------------------------------------------------

def h(y, z, m):
    """Lemma 2: output of the next tick when the digit m is loaded and the neighbours are y, z."""
    if y == 0:
        return 1 ^ (m >> 1)
    return 1 ^ (m & 1) if z == 1 else 1 ^ (m & (m >> 1))


def neighbours(cell, x, k):
    return bit(x, cell.first[k]), bit(x, cell.second[k])


def biased(cell, x):
    return [k for k in range(cell.d) if neighbours(cell, x, k) == (1, 0)]


def theorem_a(cell, x1, u, c):
    """Position without mask, and per target (fibre size, least cost, sorted cheapest masks)."""
    pairs = [neighbours(cell, x1, k) for k in range(cell.d)]
    free = c ^ sum(h(*pairs[k], digit(u, k)) << k for k in range(cell.d))
    table = []
    for q in range(cell.positions):
        size, cost, options = 1, 0, []
        for k, (y, z) in enumerate(pairs):
            special, t, m = (y, z) == (1, 0), bit(q ^ free, k), digit(u, k)
            size *= 2 if not special else 3 if bit(q, k) != bit(c, k) else 1
            if not t:
                options.append((0,))
            elif not special:
                options.append((2,) if y == 0 else (1,))
            else:
                options.append((1, 2) if m == 3 else (m ^ 3,))
            cost += t + (t and special and m == 0)
        table.append((size, cost, sorted(word(w) for w in itertools.product(*options))))
    return free, table


def allowed(cell, path, fields, j, k):
    """S_{j,k} of Theorem B; path[i] is the position after tick i-1 (path[0] = p), fields[i] is E^{i+1}."""
    y, z = neighbours(cell, path[j + 1], k)
    value = bit(path[j + 2] ^ path[j] ^ fields[j], k)
    return [m for m in range(4) if h(y, z, m) == value]


def axis_paths(cell, u, path, fields, k):
    """(number of digit sequences, least cost, number of cheapest ones) for axis k by dynamic programming."""
    T = len(path) - 3
    count, layer = 1, None
    for j in range(1, T + 1):
        nodes = allowed(cell, path, fields, j, k)
        count *= len(nodes)
        new = {}
        for m in nodes:
            steps = ([(wt(digit(u, k) ^ m), 1)] if j == 1 else
                     [(cost + wt(NEXT[a] ^ m), ways) for a, (cost, ways) in layer.items()])
            low = min(s[0] for s in steps)
            new[m] = (low, sum(s[1] for s in steps if s[0] == low))
        layer = new
    low = min(cost for cost, _ in layer.values())
    return count, low, sum(ways for cost, ways in layer.values() if cost == low)


def theorem_b(cell, state, fields, later):
    p, n, u = state
    path = [p, n, p ^ cell.F[n][u] ^ fields[0], *later]
    count, cost, ways = 1, 0, 1
    for k in range(cell.d):
        a, b, w = axis_paths(cell, u, path, fields, k)
        count, cost, ways = count * a, cost + b, ways * w
    return count, cost, ways


def split_axes(cell, u, s):
    """The sets U and L of Theorem D(3)."""
    forced = [k for k in range(cell.d) if (digit(u, k), bit(s, k)) in ((1, 1), (3, 0))]
    return forced, [k for k in range(cell.d) if digit(u, k) in (0, 2)]


# ---------------------------------------------------------------------------
# Definitions and Lemma 2
# ---------------------------------------------------------------------------

def definitions():
    check("r_2 moves the digits 0 -> 1 -> 3 -> 0 and fixes 2, and r_2(m) = mu(m) + 1 with mu additive",
          (NEXT, all(NEXT[m] == MU[m] ^ 1 for m in range(4)),
           all(MU[a ^ b] == MU[a] ^ MU[b] for a in range(4) for b in range(4))), ((1, 3, 2, 0), True, True))
    check("R on 64 words has the single fixed point 42, R^3 is the identity, and 2688 = (0,0,42) is a rest state",
          ([u for u in range(64) if C3.R[u] == u], all(C3.R[C3.R[C3.R[u]]] == u for u in range(64)),
           C3.tick(REST, 0, 0)), ([42], True, REST))
    check("Lemma 2: gate(y,z,r_2(m)) is 1+m_1, 1+m_0 or 1+m_0m_1, all 16 cases",
          all(gate(y, z, NEXT[m]) == h(y, z, m) for y in (0, 1) for z in (0, 1) for m in range(4)), True)
    check("Lemma 2: a loaded digit 0 gives output 1 and a loaded digit 3 gives output 0 for all neighbours",
          {(h(y, z, 0), h(y, z, 3)) for y in (0, 1) for z in (0, 1)}, {(1, 0)})


# ---------------------------------------------------------------------------
# Theorem A
# ---------------------------------------------------------------------------

def survey(cell, state, fields, second=0):
    """Brute force over all first masks: (x^1, positions after tick 2 by mask, per target (size, cost, masks))."""
    size, cost, best = [0] * cell.positions, [None] * cell.positions, [[] for _ in range(cell.positions)]
    values, firsts = [0] * cell.words, set()
    for mask in cell.by_weight:
        middle = cell.tick(state, fields[0], mask)
        q = cell.tick(middle, fields[1], second)[1]
        firsts.add(middle[1])
        values[mask] = q
        size[q] += 1
        if cost[q] is None:
            cost[q] = cell.weight[mask]
        if cost[q] == cell.weight[mask]:
            best[q].append(mask)
    return firsts, values, list(zip(size, cost, best))


def is_affine(values):
    steps = [0] * len(values)
    for x in range(1, len(values)):
        low = x & -x
        steps[x] = steps[x ^ low] ^ values[low] ^ values[0]
        if values[x] != values[0] ^ steps[x]:
            return False
    return True


def cases(cell, rng):
    """(state, fields) in the ranges named in the labels."""
    d, K, W = cell.d, cell.positions, cell.words
    if d <= 2:
        for p, n, u, e1, e2 in itertools.product(range(K), range(K), range(W), range(K), range(K)):
            yield (p, n, u), (e1, e2)
    elif d == 3:
        for p, n, u in itertools.product(range(K), range(K), range(W)):
            yield (p, n, u), (0, 0)
            yield (p, n, u), (rng.randrange(K), rng.randrange(K))
    else:
        words = range(W) if d == 4 else sorted(rng.sample(range(W), 24))
        for x1, u in itertools.product(range(K), words):
            yield cell.state_with(x1, rng.randrange(K), u, rng.randrange(K), rng.randrange(K))


def theorem_a_checks():
    rng = random.Random(38)
    ranges = {1: "all states and fields", 2: "all states and fields",
              3: "all 4096 states, zero fields and one sampled field pair each",
              4: "all (x^1,u), sampled n and fields", 5: "all x^1, 24 sampled words u, sampled n and fields"}
    for d in (1, 2, 3, 4, 5):
        cell = CELLS.get(d) or Cell(d)
        law = affine = hamming = unique = steady = True
        for state, fields in cases(cell, rng):
            p, n, u = state
            x1 = p ^ cell.F[n][u] ^ fields[0]
            firsts, values, brute = survey(cell, state, fields, rng.randrange(cell.words))
            free, table = theorem_a(cell, x1, u, n ^ fields[1])
            steady &= firsts == {x1}
            law &= values[0] == free and brute == table
            special = biased(cell, x1)
            affine &= is_affine(values) == (x1 in (0, cell.positions - 1))
            hamming &= (all(b[1] == wt(q ^ values[0]) for q, b in enumerate(brute))
                        == all(digit(u, k) != 0 for k in special))
            unique &= all(len(b[2]) == 1 for b in brute) == all(digit(u, k) != 3 for k in special)
        check("Theorem A(1)-(3), d=%d: x^1 ignores the mask; fibre sizes, least costs and sets of cheapest "
              "masks (%s; sampled tick-2 mask)" % (d, ranges[d]), (steady, law), (True, True))
        check("Theorem A(1),(4), d=%d: affine iff x^1 is constant; cost = Hamming distance iff no biased digit "
              "is 0; one cheapest mask per target iff no biased digit is 3" % d,
              (affine, hamming, unique), (True, True, True))
    counts = {d: Counter(len([k for k in range(d) if bit(x, (k + 1) % d) and not bit(x, (k + 2) % d)])
                         for x in range(1 << d)) for d in range(1, 13)}
    check("Lemma 3 for d=1..12: only the 2 constant positions have no biased axis, and the maximum is floor(d/2)",
          all(c[0] == 2 and max(c) == d // 2 for d, c in counts.items()), True)
    good = True
    for first, second in itertools.product(itertools.product((0, 1), repeat=2), repeat=2):
        cell = Cell(2, first, second)
        for p, n, u in itertools.product(range(4), range(4), range(16)):
            _, values, brute = survey(cell, (p, n, u), (0, 0))
            good &= (values[0], brute) == theorem_a(cell, p ^ cell.F[n][u], u, n)
    check("Theorem A for all 16 wirings of two axes (any two neighbour maps), all states, zero fields", good, True)


# ---------------------------------------------------------------------------
# Three axes: Corollary 1 and the examples of the book
# ---------------------------------------------------------------------------

def three_axes():
    tally, sizes, closed = Counter(), {}, True
    for x1, u in itertools.product(range(8), range(64)):
        state, fields = C3.state_with(x1, 0, u)
        _, values, brute = survey(C3, state, fields)
        special = biased(C3, x1)
        sizes.setdefault(x1 in (0, 7), set()).add(tuple(sorted(b[0] for b in brute)))
        if x1 in (0, 7):
            tally["constant"] += 1
            shift = 1 if x1 == 0 else 0
            closed &= all(brute[q][2] == [sum(bit(q ^ values[0], k) << 2 * k + shift for k in range(3))]
                          for q in range(8))
        else:
            tally[len(special), {0: "0", 3: "3"}.get(digit(u, special[0]), "1 or 2")] += 1
    check("Corollary 1: fibre sizes 8,...,8 for x^1 in {0,7}, otherwise four times 4 and four times 12",
          sizes, {True: {(8,) * 8}, False: {(4,) * 4 + (12,) * 4}})
    check("Corollary 1: the unique cheapest mask is sum t_k 2^(2k+1) for x^1=0 and sum t_k 4^k for x^1=7, all u and q",
          closed, True)
    check("Of the 512 pairs (x^1,u) 128 have constant x^1; the one biased digit is 0, 3, or 1 or 2 in 96, 96, 192 pairs",
          dict(tally), {"constant": 128, (1, "0"): 96, (1, "3"): 96, (1, "1 or 2"): 192})
    _, values, brute = survey(C3, REST, (0, 0))
    check("Rest state (0,0,42): cheapest masks for q=0..7 are 0,2,8,10,32,34,40,42 with costs wt(q)",
          ([b[2] for b in brute], [b[1] for b in brute]),
          ([[0], [2], [8], [10], [32], [34], [40], [42]], [0, 1, 1, 2, 1, 2, 2, 3]))
    fibre = [m for m in range(64) if values[m] == 7]
    check("Rest state: the masks that reach q=7 are 42,43,46,47,58,59,62,63, of weights 3,4,4,4,5,5,5,6",
          (fibre, sorted(map(wt, fibre))), ([42, 43, 46, 47, 58, 59, 62, 63], [3, 4, 4, 4, 5, 5, 5, 6]))
    first, values, brute = survey(C3, (7, 0, 42), (0, 0))
    check("State (7,0,42): x^1=7, no mask leads to 7, and the only cheapest mask for the opposite corner 0 is 21",
          (first, values[0], brute[0]), ({7}, 7, (8, 3, [21])))
    first, values, brute = survey(C3, (0, 0, 1), (0, 0))
    check("State 64=(0,0,1): fibres 4,4,4,4,12,12,12,12; mask 0 leads to 7, mask 42 to 4; target 3 costs 2 (mask 48 only)",
          (first, [b[0] for b in brute], values[0], values[42], brute[3][1:]),
          ({1}, [4] * 4 + [12] * 4, 7, 4, (2, [48])))
    check("States 2712=(0,3,42) and 2714=(2,3,42): fibres 4,4,4,4,12,12,12,12 and 8,...,8",
          [[b[0] for b in survey(C3, s, (0, 0))[2]] for s in ((0, 3, 42), (2, 3, 42))],
          [[4] * 4 + [12] * 4, [8] * 8])
    small, large = True, True
    for x1, u in itertools.product(range(8), range(64)):
        free, table = theorem_a(C3, x1, u, 0)
        law = all(digit(u, k) != 0 for k in biased(C3, x1))
        for B in range(61):
            same = all(B // (1 + table[q][1]) == B // (1 + wt(q ^ free)) for q in range(8))
            if B < 2:
                small &= same
            else:
                large &= same == law
    check("Corollary 2: for B=2..60 the list floor(B/(1+cost)) can be read from Hamming distances iff the biased "
          "digit is not 0; for B=0,1 always", (small, large), (True, True))


# ---------------------------------------------------------------------------
# Theorem B, Proposition 1 and Theorem C
# ---------------------------------------------------------------------------

def enumerate_paths(cell, state, fields, T):
    """All mask sequences of T ticks: path (x^2,...,x^{T+1}) -> [count, least cost, number of cheapest]."""
    found = {}

    def descend(state, j, cost, path):
        if j == T:
            key = path + (cell.tick(state, fields[T], 0)[1],)
            entry = found.get(key)
            if entry is None:
                found[key] = [1, cost, 1]
                return
            entry[0] += 1
            if cost < entry[1]:
                entry[1:] = [cost, 1]
            elif cost == entry[1]:
                entry[2] += 1
            return
        p, n, u = state
        after = p ^ cell.F[n][u] ^ fields[j]
        path = path + (after,) if j else ()
        for mask in range(cell.words):
            descend((n, after, cell.R[u ^ mask]), j + 1, cost + cell.weight[mask], path)

    descend(state, 0, 0, ())
    return found


def random_state(cell, rng):
    return rng.randrange(cell.positions), rng.randrange(cell.positions), rng.randrange(cell.words)


def theorem_b_checks():
    rng = random.Random(777)
    for d, T, samples in ((1, 5, 24), (2, 2, 128), (2, 3, 24), (3, 2, 48), (3, 3, 3), (4, 2, 2)):
        cell = CELLS[d]
        good = True
        for _ in range(samples):
            state = random_state(cell, rng)
            fields = [rng.randrange(cell.positions) for _ in range(T + 1)]
            found = enumerate_paths(cell, state, fields, T)
            good &= len(found) == cell.positions ** T
            good &= all(tuple(entry) == theorem_b(cell, state, fields, path) for path, entry in found.items())
        check("Theorem B, d=%d, T=%d: all %d mask sequences from each of %d sampled states; every path occurs, "
              "with the predicted count, least cost and number of cheapest sequences"
              % (d, T, cell.words ** T, samples), good, True)
    start = (3, 0, 32)
    hits = sorted((wt(a) + wt(b), a, b) for a in range(64) for b in range(64)
                  if C3.run(start, (0, 0, 0), (a, b)) == [3, 1, 2])
    check("Proposition 1: from (3,0,32) the path x^2=1, x^3=2 costs 3, only with the masks (56,0)",
          (hits[0], hits[1][0] > 3), ((3, 56, 0), True))
    first = survey(C3, start, (0, 0))[2][1]
    middle = C3.tick(start, 0, 24)
    second = survey(C3, middle, (0, 0))[2][2]
    check("Proposition 1: tick by tick the first mask is 24 (cost 2, unique), the word becomes 9, and the next step costs 2",
          (first[1:], middle[2], second[1]), ((2, [24]), 9, 2))


def theorem_c_checks():
    rng = random.Random(4242)
    for d, samples in ((1, None), (2, None), (3, 6)):
        cell = CELLS[d]
        K, W = cell.positions, cell.words
        starts = (list(itertools.product(range(K), range(K), range(W))) if samples is None
                  else [random_state(cell, rng) for _ in range(samples)])
        good = True
        for state in starts:
            e = [rng.randrange(K), rng.randrange(K)]
            x1 = cell.tick(state, e[0], 0)[1]
            ends = {cell.tick(cell.tick(state, e[0], a), e[1], b) for a in range(W) for b in range(W)}
            good &= ends == set(itertools.product((x1,), range(K), range(W)))
        check("Theorem C, d=%d: two ticks reach exactly the %d states with p*=x^1 (%s)"
              % (d, K * W, "every start, sampled fields" if samples is None else "%d sampled starts" % samples),
              good, True)
    for d, samples in ((1, 64), (2, 48), (3, 2)):
        cell = CELLS[d]
        good = True
        for _ in range(samples):
            state = random_state(cell, rng)
            p, n, u = state
            e = [rng.randrange(cell.positions) for _ in range(3)]
            found = {}
            for a in range(cell.words):
                one = cell.tick(state, e[0], a)
                for b in range(cell.words):
                    two = cell.tick(one, e[1], b)
                    q, m, v = two[1], two[0] ^ cell.F[two[1]][two[2]] ^ e[2], two[2]
                    cost = cell.weight[a] + cell.weight[b]
                    for c in range(cell.words):
                        key = (q, m, cell.R[v ^ c])
                        total = cost + cell.weight[c]
                        old = found.get(key)
                        found[key] = (1, total) if old is None else (old[0] + 1, min(old[1], total))
            good &= len(found) == cell.positions ** 2 * cell.words
            x1 = p ^ cell.F[n][u] ^ e[0]
            for ps, ns in itertools.product(range(cell.positions), repeat=2):
                path = [p, n, x1, ps, ns]
                sets = [[allowed(cell, path, e, j, k) for j in (1, 2)] for k in range(d)]
                number = 1
                for one, two in sets:
                    number *= len(one) * len(two)
                table = [[min(wt(digit(u, k) ^ a) + wt(NEXT[a] ^ b) + wt(NEXT[b] ^ BACK[last])
                              for a in sets[k][0] for b in sets[k][1]) for last in range(4)] for k in range(d)]
                good &= all(found[ps, ns, us] == (number, sum(table[k][digit(us, k)] for k in range(d)))
                            for us in range(cell.words))
        check("Theorem C, d=%d: three ticks reach every state, with the predicted number of mask triples and least "
              "cost (all %d triples from %d sampled starts)" % (d, cell.words ** 3, samples),
              good, True)


# ---------------------------------------------------------------------------
# Theorem D
# ---------------------------------------------------------------------------

def transfer_value(d, T, state, fields, q):
    """Theorem D(1): least closed walk around the ring; no tables of size 4^d are built."""
    p, n, u = state
    ring = [(k + 1) % d for k in range(d)]
    x1 = ring_tick(d, state, fields[0], 0)[1]
    histories = list(itertools.product((0, 1), repeat=T - 1))
    columns = [{X: (bit(n, k), bit(x1, k), *X, bit(q, k)) for X in histories} for k in range(d)]

    def v(k, X0, X1, X2):
        me, one, two = columns[k][X0], columns[ring[k]][X1], columns[ring[ring[k]]][X2]
        layer = None
        for j in range(1, T + 1):
            value = me[j + 1] ^ me[j - 1] ^ bit(fields[j], k)
            nodes = [m for m in range(4) if h(one[j], two[j], m) == value]
            layer = {m: wt(digit(u, k) ^ m) if j == 1 else min(c + wt(NEXT[a] ^ m) for a, c in layer.items())
                     for m in nodes}
        return min(layer.values())

    weight = [{key: v(k, *key) for key in itertools.product(histories, repeat=3)} for k in range(d)]
    best = 99
    for start in itertools.product(histories, repeat=2):
        reach = {start: 0}
        for k in range(d):
            new = {}
            for (a, b), c in reach.items():
                for e in histories:
                    total = c + weight[k][a, b, e]
                    if total < new.get((b, e), 99):
                        new[b, e] = total
            reach = new
        best = min(best, reach.get(start, 99))
    return best


def two_masks(cell, x1, u, field, q):
    """The construction of Theorem D(3): masks for ticks 1 and 2, written down before tick 2."""
    s = q ^ x1 ^ field
    forced, _ = split_axes(cell, u, s)
    first = word(2 if k in forced else 0 for k in range(cell.d))
    second = 0
    for k in range(cell.d):
        loaded = NEXT[digit(u ^ first, k)]
        second |= (loaded ^ (0 if bit(s, k) else 3)) << 2 * k
    return first, second


def theorem_d_checks():
    rng = random.Random(99)
    for d, T, tasks, targets in ((1, 3, 2, 2), (2, 3, 3, 4), (3, 2, 5, 8), (3, 3, 2, 8), (4, 2, 3, 4)):
        cell, good = CELLS[d], True
        for _ in range(tasks):
            fields = [rng.randrange(cell.positions) for _ in range(T + 1)]
            for q in rng.sample(range(cell.positions), targets):
                value = cell.last_layer(q, fields[T])
                for j in range(T - 1, -1, -1):
                    value = cell.layer_before(value, fields[j])
                p, n, u = state = random_state(cell, rng)
                good &= transfer_value(d, T, state, fields, q) == value[p][n][u]
        check("Theorem D(1), d=%d, T=%d: closed walks around the ring agree with search over all states "
              "(%d sampled cases)" % (d, T, tasks * targets), good, True)
    good, odd, values = True, True, set()
    for _ in range(12):
        d = 24
        n, p, q, u = (rng.getrandbits(b) for b in (d, d, d, 2 * d))
        u_odd = u | int("01" * d, 2)
        fields = [rng.getrandbits(d) for _ in range(3)]
        for w in (u, u_odd):
            x1 = ring_tick(d, (p, n, w), fields[0], 0)[1]
            s = q ^ x1 ^ fields[2]
            U = sum((digit(w, k), bit(s, k)) in ((1, 1), (3, 0)) for k in range(d))
            L = sum(digit(w, k) in (0, 2) for k in range(d))
            value = transfer_value(d, 2, (p, n, w), fields, q)
            good &= U <= value <= U + L
            odd &= w is u or value == U
            values.add(value)
    check("Theorem D(1),(3) on 24 axes, T=2, 24 sampled cases: |U| <= cost <= |U|+|L|, and cost = |U| for odd digits",
          (good, odd), (True, True))

    worst, bounds, exact = {}, True, True
    for d in (1, 2, 3, 4):
        cell = CELLS[d]
        K = cell.positions
        high = Counter()
        for q in range(K):
            value = cell.last_layer(q)
            for T in (1, 2, 3):
                value = cell.layer_before(value)
                high[T] = max(high[T], max(max(max(row) for row in block) for block in value))
                if T != 2:
                    continue
                for u in range(cell.words):
                    odd = all(digit(u, k) in (1, 3) for k in range(d))
                    limits = [(len(a), len(a) + len(b)) for a, b in (split_axes(cell, u, s) for s in range(K))]
                    for p, n in itertools.product(range(K), repeat=2):
                        low, top = limits[q ^ p ^ cell.F[n][u]]
                        bounds &= low <= value[p][n][u] <= top
                        exact &= not odd or value[p][n][u] == low
        worst[d] = [high[T] for T in (1, 2, 3)]
    check("Theorem D(2): largest cost for T=1 and T=2 over all states and targets, zero fields, is d+floor(d/2) and d "
          "for d=1..4", {d: w[:2] for d, w in worst.items()}, {d: [d + d // 2, d] for d in (1, 2, 3, 4)})
    check("Theorem D(2): largest cost for T=3 over all states and targets, zero fields, is d for d=1..4",
          [w[2] for w in worst.values()], [1, 2, 3, 4])
    check("Theorem D(3): |U| <= cost <= |U|+|L| at T=2, with equality on the left if all digits are odd, for all "
          "states and targets, d=1..4", (bounds, exact), (True, True))
    good = True
    for d in (1, 2, 3):
        cell = CELLS[d]
        for p, n, u, q in itertools.product(range(cell.positions), range(cell.positions), range(cell.words),
                                            range(cell.positions)):
            fields = [rng.randrange(cell.positions) for _ in range(3)]
            x1 = p ^ cell.F[n][u] ^ fields[0]
            a, b = two_masks(cell, x1, u, fields[2], q)
            forced, even = split_axes(cell, u, q ^ x1 ^ fields[2])
            good &= cell.run((p, n, u), fields, (a, b))[-1] == q and wt(a) + wt(b) <= len(forced) + len(even)
    check("Theorem D(3): the two masks written down from x^1, E^3, u, q arrive at q and cost at most |U|+|L| "
          "(all states and targets, d=1,2,3, sampled fields)", good, True)
    good = True
    for first, second in itertools.product(itertools.product((0, 1), repeat=2), repeat=2):
        cell = Cell(2, first, second)
        for q in range(4):
            value = cell.layer_before(cell.layer_before(cell.last_layer(q)))
            for p, n, u in itertools.product(range(4), range(4), range(16)):
                forced, even = split_axes(cell, u, q ^ p ^ cell.F[n][u])
                good &= len(forced) <= value[p][n][u] <= len(forced) + len(even)
    check("Theorem D(3) for all 16 wirings of two axes, all states and targets, zero fields", good, True)

    layers = [C3.last_layer(q) for q in range(8)]
    series = []
    for T in range(1, 25):
        layers = [C3.layer_before(value) for value in layers]
        series.append(max(max(max(row) for row in block) for value in layers for block in value))
    check("Computed: d=3 with zero fields, largest cost for T=1..24 is 4,3,3,3,3,3,2,2,...,2",
          series, [4] + [3] * 5 + [2] * 18)
    tops = []
    for middle in range(8):
        top = 0
        for q in range(8):
            value = C3.layer_before(C3.last_layer(q))
            for field in (middle, 0):
                value = C3.layer_before(value, field)
            top = max(top, max(max(max(row) for row in block) for block in value))
        tops.append(top)
    check("Computed: d=3, T=3, largest cost is 3 for each of the 8 fields E^3 (the other fields only relabel p, n, q)",
          tops, [3] * 8)


def zeta(back):
    """Digit that sits untouched in the rest frame `back` ticks before a critical tick."""
    m = 1
    for _ in range(back % 3):
        m = BACK[m]
    return m


def rest_frame(d, T):
    """State, fields and target of the rest frame of Section 9 for T masks."""
    ones = (1 << d) - 1
    return (0, 0, word([zeta(T)] * d)), [ones * h(0, 0, zeta(T + 1 - j)) for j in range(T + 1)], ones


def theorem_d_rest_frame():
    """Theorem D(2) and D(4): fields that keep an untouched cell at the position 0."""
    horizon = {1: 80, 2: 80, 3: 80, 4: 30}
    for d in (1, 2, 3, 4):
        cell = CELLS[d]
        ones = cell.positions - 1
        held = all(cell.run(rest_frame(d, T)[0], rest_frame(d, T)[1], ()) == [0] * (T + 1) for T in range(1, 13))
        value, costs = cell.last_layer(ones, ones * h(0, 0, zeta(1))), []
        for T in range(1, horizon[d] + 1):
            value = cell.layer_before(value, ones * h(0, 0, zeta(T + 1)))
            costs.append(value[0][0][word([zeta(T)] * d)])
        if d <= 3:
            check("Theorem D(4), d=%d: the rest frame stays at 0 without masks, and the corner 1...1 costs exactly %d "
                  "for every T=1..80" % (d, d), (held, costs), (True, [d] * 80))
        else:
            check("Theorem D(2), d=4: the same frame gives cost 4 for T=1,2,3.  Computed: 3 for T=4..21 and 2 for "
                  "T=22..30", (held, costs), (True, [4] * 3 + [3] * 18 + [2] * 9))
    check("Theorem D(2): cost d in the rest frame at T=2 and T=3 for d=5..12, by closed walks around the ring",
          [transfer_value(d, T, *rest_frame(d, T)) for d in range(5, 13) for T in (2, 3)],
          [d for d in range(5, 13) for T in (2, 3)])
    top = []
    layers = [CELLS[4].last_layer(q) for q in (0, 1, 3, 5, 7, 15)]
    for T in range(1, 8):
        layers = [CELLS[4].layer_before(value) for value in layers]
        top.append(max(max(max(row) for row in block) for value in layers for block in value))
    check("Computed: d=4 with zero fields, largest cost for T=1..7 is 6,4,4,4,4,4,3 (one target from each rotation class)",
          top, [6, 4, 4, 4, 4, 4, 3])
    fields = (0, 0, 0, 15, 0, 0, 0, 0)
    value = CELLS[4].last_layer(15, fields[7])
    for field in reversed(fields[:7]):
        value = CELLS[4].layer_before(value, field)
    worst = [(cost, p, n, u) for p, block in enumerate(value) for n, row in enumerate(block)
             for u, cost in enumerate(row) if cost >= 4]
    check("Computed: d=4, T=7, E^4=1111 and all other fields 0: exactly one state, (1111,1111,(3,3,3,3)), needs cost 4 "
          "to arrive at 1111", worst, [(4, 15, 15, 255)])


def invariant_steps():
    """The case analysis in the proof of Theorem D(4): b = axis c+2 flipped once, axis a = c+1 arbitrary."""
    follow = {0: 1, 1: 3, 3: 0}
    kinds = {"+": lambda m: NEXT[m], "-": lambda m: BACK[m], "2": lambda m: 2}

    def name(kind, c, b):
        if c == (0, 0):
            return "A" if b in ({(0, 1), (1, 0)} if kind == "2" else {(0, 0), (1, 1)}) else None
        if c == (0, 1):
            return "B" if b[1] == 0 else None
        if c == (1, 0):
            return "C" if b[0] == (0 if kind == "2" else 1) else None
        return None

    def step(kind, m, c, b, a):
        out_c = h(a, b[1], m) ^ h(0, 0, m)
        out_b = h(c[1], a, kinds[kind](m)) ^ h(0, 0, m)
        return follow[m], (c[1], c[0] ^ out_c), (b[1], b[0] ^ out_b)

    moves, starts, harmless = Counter(), Counter(), True
    for kind, c, b in itertools.product("+-2", itertools.product((0, 1), repeat=2), itertools.product((0, 1), repeat=2)):
        now = name(kind, c, b)
        if now is None:
            continue
        harmless &= c[1] * b[1] == 0
        for track in itertools.product((0, 1), repeat=3):
            m, c2, b2 = 1, c, b
            for a in track:
                m, c2, b2 = step(kind, m, c2, b2, a)
            moves[now, track[0] & b[1], name(kind, c2, b2)] += 1
    for m0, change in itertools.product((0, 1, 3), (1, 2)):
        kind = next(s for s in "+-2" if kinds[s](m0) == m0 ^ change)
        for track in itertools.product((0, 1), repeat=2):
            m, c, b, j = m0, (0, 0), (0, 0), 0
            while m != 1:
                m, c, b = step(kind, m, c, b, track[j])
                j += 1
            starts[name(kind, c, b)] += 1
    check("Theorem D(4), proof: from (A) to A or B, from (B) to C, from (C) to B or A as pi = 0 or 1; every start is (A)",
          (harmless, {key[:2]: key[2] for key in moves}, len(moves), dict(starts)),
          (True, {("A", 0): "A", ("A", 1): "B", ("B", 0): "C", ("C", 0): "B", ("C", 1): "A"}, 5, {"A": 24}))


# ---------------------------------------------------------------------------
# Theorem E: the rest state
# ---------------------------------------------------------------------------

def theorem_e_checks():
    for d in (1, 2, 3):
        cell = CELLS[d]
        rest = word([2] * d)
        got, wanted = [], []
        for q in range(cell.positions):
            value = cell.last_layer(q)
            for T in range(1, 13):
                value = cell.layer_before(value)
                got.append(value[0][0][rest])
                wanted.append(0 if q == 0 else max(1, wt(q) + 1 - T))
        check("Theorem E, d=%d: cost max(1, wt(q)+1-T) from the all-2 word, zero fields, all q != 0, T=1..12" % d,
              got, wanted)
    good = True
    for d in range(2, 11):
        for k, high in itertools.product(range(d), (0, 1)):
            state, seen = (0, 0, word([2] * d)), []
            for j in range(5):
                state = ring_tick(d, state, 0, (1 << 2 * k + high) if j == 0 else 0)
                seen.append(state[1])
            e = [1 << (k - i) % d for i in range(3)]
            wave = [0, e[0], e[0] | e[1]] + ([e[0] | e[1] | e[2]] if d >= 3 else [])
            if not high:
                wave = [0] + wave
            good &= seen[:len(wave)] == wave
    check("Theorem E, one flip on axis k at tick i, d=2..10: high bit gives 0, e_k, e_k+e_(k-1), e_k+e_(k-1)+e_(k-2) at "
          "ticks i..i+3 (last entry for d>=3); low bit the same one tick later", good, True)
    check("Theorem E: from the rest state the masks (2,0,0) give the positions 0,1,5,7",
          C3.run(REST, (0,) * 4, (2,)), [0, 1, 5, 7])
    flips = [(j, 1 << b) for j in range(3) for b in range(6)]
    hits = [f for f in flips if C3.run(REST, (0,) * 4, [f[1] if i == f[0] else 0 for i in range(3)])[-1] == 7]
    check("Theorem E: for q=7 at T=3 the cheapest sequences are the single flips 2, 8, 32 at tick 1",
          hits, [(0, 2), (0, 8), (0, 32)])
    pairs = sorted((a, b) for a in range(64) for b in range(64)
                   if wt(a) + wt(b) <= 2 and C3.run(REST, (0,) * 3, (a, b))[-1] == 7)
    check("Computed: for q=7 at T=2 there are nine cheapest pairs of masks, each of cost 2",
          pairs, [(2, 8), (6, 0), (8, 32), (10, 0), (24, 0), (32, 2), (33, 0), (34, 0), (40, 0)])
    reach = {}
    for d in range(3, 9):
        ends = set()
        for j, b in itertools.product(range(3), range(2 * d)):
            state = (0, 0, word([2] * d))
            for i in range(4):
                state = ring_tick(d, state, 0, 1 << b if i == j else 0)
            ends.add(state[1])
        reach[d] = 5 in ends
    check("Theorem E: one flip reaches e_0+e_2 at T=3 for d=3 and for none of d=4..8, so the formula stops at three axes",
          reach, {3: True, 4: False, 5: False, 6: False, 7: False, 8: False})
    rows = {}
    for q in (1, 3, 5, 7, 15):
        value, row = CELLS[4].last_layer(q), []
        for T in range(1, 9):
            value = CELLS[4].layer_before(value)
            row.append(value[0][0][170])
        rows[q] = row
    check("Computed: d=4 from the all-2 word, costs for T=1..8 of the targets 1000, 1100, 1010, 1110, 1111",
          rows, {1: [1] * 8, 3: [2] + [1] * 7, 5: [2] * 6 + [1] * 2, 7: [3, 2] + [1] * 6,
                 15: [4, 2, 2, 2, 1, 1, 1, 1]})


def main():
    definitions()
    theorem_a_checks()
    three_axes()
    theorem_b_checks()
    theorem_c_checks()
    theorem_d_checks()
    theorem_d_rest_frame()
    invariant_steps()
    theorem_e_checks()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
