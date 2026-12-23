#!/usr/bin/env python3
"""Finite checks for the observability of the private word of a masked Feistel cell
(sections 38.53 and 38.54 of Geometric Intuition for Quantum Computing).

A cell on a ring of d axes has public words p, n (d bits each) and a private word
u of d codes in {0,1,2,3}.  Axis k reads 0, 1, n_{k+1}, 1 + n_{k+1} n_{k+2} for the
code 0, 1, 2, 3, and F(n,u) collects these bits.  One tick with flux E sends
(p, n, u) to (n, p + F(n,u) + E, R u), where R moves each code 0 -> 1 -> 3 -> 0 and
fixes 2.  An outside observer sees (p, n) at every tick.  For d = 3 this is the
12-bit cell of section 38.53.

Words are stored as integers: bit k of n is axis k, and bits 2k, 2k+1 of u are the
code of axis k.  The program tests the statements of
feistel-cell-private-word-observability.md on finite ranges.  Entropies are kept
exactly as pairs (x, y) meaning x - y log2(3).

Run from the repository root:
    python3 experiments/quantum-geometry/ch38-structure-theorems/feistel-cell-private-word-observability.py
"""
import itertools
import sys
from collections import Counter
from fractions import Fraction
from math import comb, log2, prod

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
# The cell
# ---------------------------------------------------------------------------

NEXT = (1, 3, 2, 0)                    # code after one tick
PHASE_CODE = (0, 3, 1)                 # c_a: the cyclic code that is 0 at times t = a (mod 3)


def gate(m, y, z):
    return (0, 1, y, 1 - (y & z))[m]


def code(u, k):
    return u >> 2 * k & 3


def bit(x, k):
    return x >> k & 1


def F(d, n, u):
    return sum(gate(code(u, k), bit(n, (k + 1) % d), bit(n, (k + 2) % d)) << k for k in range(d))


def R(d, u):
    return sum(NEXT[code(u, k)] << 2 * k for k in range(d))


TABLES = {}


def tables(d):
    if d not in TABLES:
        TABLES[d] = ([[F(d, n, u) for u in range(4 ** d)] for n in range(2 ** d)],
                     [R(d, u) for u in range(4 ** d)])
    return TABLES[d]


def tick(d, state, E):
    p, n, u = state
    return n, p ^ F(d, n, u) ^ E, R(d, u)


def word(bits):
    """'100' -> the word with n_0 = 1, n_1 = n_2 = 0."""
    return sum(int(b) << k for k, b in enumerate(bits))


def rotations(d, x):
    return {(x << s | x >> (d - s)) & (2 ** d - 1) for s in range(d)}


def representatives(d):
    return [x for x in range(2 ** d) if x == min(rotations(d, x))]


# ---------------------------------------------------------------------------
# Theorem A
# ---------------------------------------------------------------------------

def pair_histogram(d):
    """Ticks needed to separate two private words with the same public word n."""
    f, r = tables(d)
    column = [tuple(f[n][u] for n in range(2 ** d)) for u in range(4 ** d)]
    out = Counter()
    for n in range(2 ** d):
        for u, v in itertools.combinations(range(4 ** d), 2):
            out[1 if f[n][u] != f[n][v] else 2 if column[r[u]] != column[r[v]] else "later"] += 1
    return dict(out)


def moore_classes(states, inputs, step, output):
    """Partition refinement; returns a dict state -> class number."""
    label = {s: output(s) for s in states}
    size = len(set(label.values()))
    while True:
        names = {}
        label = {s: names.setdefault((label[s],) + tuple(label[step(s, e)] for e in inputs), len(names))
                 for s in states}
        if len(names) == size:
            return label
        size = len(names)


def general_cells():
    """All Feistel cells with V = Z/2 and three private states, R any map."""
    maps = list(itertools.product((0, 1), repeat=2))
    states = list(itertools.product((0, 1), (0, 1), range(3)))
    wrong_criterion = wrong_minimal = cells = 0
    for f in itertools.product(maps, repeat=3):
        for r in itertools.product(range(3), repeat=3):
            cells += 1
            label = moore_classes(states, (0, 1), lambda s, e: (s[1], (s[0] + f[s[2]][s[1]] + e) % 2, r[s[2]]),
                                  lambda s: s[:2])

            def futures(u, start):
                out = []
                for t in range(10):
                    if t >= start:
                        out.append(f[u])
                    u = r[u]
                return out

            for (p, n, u), (p2, n2, v) in itertools.combinations(states, 2):
                same = (p, n) == (p2, n2) and f[u][n] == f[v][n] and futures(u, 1) == futures(v, 1)
                wrong_criterion += same != (label[p, n, u] == label[p2, n2, v])
            if len(set(r)) == 3:
                minimal = len(set(label.values())) == len(states)
                wrong_minimal += minimal != (len({tuple(futures(u, 0)) for u in range(3)}) == 3)
    return cells, wrong_criterion, wrong_minimal


def theorem_a():
    f, r = tables(3)
    check("the update of private words has the single fixed point 42 and period 3",
          ([u for u in range(64) if r[u] == u], all(r[r[r[u]]] == u for u in range(64))), ([42], True))
    check("Theorem A, d=2: pairs of private words separate after 1 tick (368) or 2 ticks (112)",
          pair_histogram(2), {1: 368, 2: 112})
    check("Theorem A, d=3: pairs of private words separate after 1 tick (13952) or 2 ticks (2176)",
          pair_histogram(3), {1: 13952, 2: 2176})
    check("Theorem A(1): criterion against partition refinement for all 1728 cells with V=Z/2, three private "
          "states and any map R; no mismatch in the relation or in minimality",
          general_cells(), (1728, 0, 0))


# ---------------------------------------------------------------------------
# Theorem B
# ---------------------------------------------------------------------------

def resolution(d, n, letters):
    """Number of public records of all 4^d private words; p = 0, last letter 0."""
    f, r = tables(d)
    records = set()
    for u in range(4 ** d):
        a, b, record = 0, n, 0
        for e in letters + (0,):
            a, b, u = b, a ^ f[b][u] ^ e, r[u]
            record = record << d | b
        records.add(record)
    return len(records)


def adaptive(d, words, n, ticks):
    """Can flux chosen from the public past separate all words in the given number of ticks?"""
    f, r = tables(d)
    if len(words) == 1:
        return True
    parts = {}
    for u in words:
        parts.setdefault(f[n][u], []).append(r[u])
    if ticks == 1:
        return len(parts) == len(words)
    return any(all(adaptive(d, part, c ^ g, ticks - 1) for g, part in parts.items()) for c in range(2 ** d))


def least(test):
    return next(L for L in itertools.count(1) if test(L))


def policy(d, n0):
    """Records of the explicit adaptive policy of the proof (p = 0, four ticks)."""
    f, r = tables(d)
    records = set()
    for u in range(4 ** d):
        n1 = f[n0][u]
        u1 = r[u]
        n2 = n0 ^ f[n1][u1]
        u2 = r[u1]
        e = 0
        for k in range(d):
            j = (k + 1) % d
            seen = bit(n0, j), bit(n1, j), bit(n2, j)
            if seen == (1, 1, 0) or (seen == (1, 0, 1) and bit(n2, (k + 2) % d)):
                e |= 1 << j
        n3 = n1 ^ f[n2][u2] ^ e
        records.add((n1, n2, n3, n2 ^ f[n3][r[u2]]))
    return len(records)


def preset_four(d, n0, complete):
    """Best number of records of a preset four-tick word (p = 0).

    With complete=False the search stops at the first word that separates everything.
    """
    f, r = tables(d)
    size, best = 2 ** d, 0
    for e0, e1 in itertools.product(range(size), repeat=2):
        groups = {}
        for u in range(4 ** d):
            n1 = f[n0][u] ^ e0
            n2 = n0 ^ f[n1][r[u]] ^ e1
            groups.setdefault((n1, n2, f[n2][r[r[u]]]), []).append(u)        # R^3 = 1
        single = sum(len(g) == 1 for g in groups.values())
        rest = [(n1 ^ g, words) for (n1, _, g), words in groups.items() if len(words) > 1]
        for e2 in range(size):
            total = single
            for x, words in rest:
                row = f[x ^ e2]
                total += len({row[u] for u in words})
            best = max(best, total)
            if best == 4 ** d and not complete:
                return best
    return best


def theorem_b():
    zero = word("000")
    best = {L: [max(resolution(3, n, w) for w in itertools.product(range(8), repeat=L - 1)) for n in range(8)]
            for L in (2, 3)}
    weight = [bin(n).count("1") for n in range(8)]
    check("d=3, preset flux: best resolution after 2 ticks is 39, 36, 39, 52 for wt(n) = 0, 1, 2, 3",
          best[2], [(39, 36, 39, 52)[w] for w in weight])
    check("d=3, preset flux: best resolution after 3 ticks is 64, 59, 58, 58 for wt(n) = 0, 1, 2, 3",
          best[3], [(64, 59, 58, 58)[w] for w in weight])
    check("d=3, n=000: with p=000 the only preset word that works in 3 ticks is (111, 111, *)",
          [w for w in itertools.product(range(8), repeat=2) if resolution(3, zero, w) == 64], [(7, 7)])
    check("the word (p, 0, n, *) separates all private words in 4 ticks for d=2, 3 and all n",
          [resolution(d, n, (0, 0, n)) == 4 ** d for d in (2, 3) for n in range(2 ** d)], [True] * 12)
    check("the word (p, 0, n, 0, *) separates all private words in 5 ticks for d=2,...,6 and all n",
          [resolution(d, n, (0, 0, n, 0)) == 4 ** d for d in range(2, 7) for n in range(2 ** d)], [True] * 124)
    check("the explicit adaptive policy separates all private words in 4 ticks for d=2,...,6 and all n",
          [policy(d, n) == 4 ** d for d in range(2, 7) for n in range(2 ** d)], [True] * 124)
    check("least number of ticks with adaptive flux, exhaustive: d=2 gives 3,4,4,2 for n=00,10,01,11",
          [least(lambda L: adaptive(2, range(16), n, L)) for n in range(4)], [3, 4, 4, 2])
    check("least number of ticks with adaptive flux, exhaustive: d=3 gives 3 for n=000 and 4 otherwise",
          [least(lambda L: adaptive(3, range(64), n, L)) for n in range(8)], [3] + [4] * 7)
    check("no adaptive flux works in 3 ticks for d=4 and d=5, one n from each rotation class",
          [adaptive(d, range(4 ** d), n, 3) for d in (4, 5) for n in representatives(d)], [False] * 14)
    check("d=2, preset flux: least number of ticks 3,4,4,2 for n=00,10,01,11",
          [least(lambda L: any(resolution(2, n, w) == 16 for w in itertools.product(range(4), repeat=L - 1)))
           for n in range(4)], [3, 4, 4, 2])
    check("d=4, preset flux: 4 ticks are enough for every n, one n from each rotation class",
          [preset_four(4, n, False) for n in representatives(4)], [256] * 6)
    need_five = {word(b) for b in ("10000", "11000", "11100")}
    check("d=5, preset flux: 4 ticks are enough except for the rotations of 10000, 11000, 11100",
          [n for n in representatives(5) if preset_four(5, n, n == word("10000")) < 1024], sorted(need_five))
    check("d=5, n=10000: the best preset word separates 1022 of 1024 private words in 4 ticks",
          preset_four(5, word("10000"), True), 1022)


# ---------------------------------------------------------------------------
# Theorem C: constant flux
# ---------------------------------------------------------------------------

def successors(d, E):
    """States are numbered (p * 2^d + n) * 4^d + u."""
    f, r = tables(d)
    size = 2 ** d
    return [((n << d | (p ^ f[n][u] ^ E)) << 2 * d) + r[u]
            for p in range(size) for n in range(size) for u in range(4 ** d)]


def refine(label, step):
    names = {}
    return [names.setdefault((label[s], label[step[s]]), len(names)) for s in range(len(label))], names


def classes_by_ticks(d, step):
    """Class labels under the constant flux and the number of ticks to the final partition."""
    label = [s >> 2 * d for s in range(len(step))]
    size, ticks = 4 ** d, 0
    while True:
        label, names = refine(label, step)
        if len(names) == size:
            return label, size, ticks
        size, ticks = len(names), ticks + 1


def classes_by_doubling(d, step):
    """The same final partition, doubling the time horizon in each step."""
    label, size, jump = [s >> 2 * d for s in range(len(step))], 4 ** d, step
    while True:
        label, names = refine(label, jump)
        if len(names) == size:
            return label, size
        size, jump = len(names), [jump[s] for s in jump]


def predicted(d, step):
    """The set A(s) with phases, from the public orbit and the codes.

    Returns (list of (A(s), representative), number of states for which the two public
    conditions hold on some axis outside A(s)).
    """
    out, seen, loose = [None] * len(step), bytearray(len(step)), 0
    mask, codes = 2 ** d - 1, 4 ** d - 1
    for s0 in range(len(step)):
        if seen[s0]:
            continue
        cycle, s = [], s0
        while not seen[s]:
            seen[s] = 1
            cycle.append(s)
            s = step[s]
        found, extra = [], False
        if len(cycle) % 3 == 0:
            some, every = [0, 0, 0], [mask, mask, mask]
            for i, s in enumerate(cycle):
                n = s >> 2 * d & mask
                some[i % 3] |= n
                every[i % 3] &= n
            for k in range(d):
                y, z = (k + 1) % d, (k + 2) % d
                for a in range(3):
                    if (not bit(some[a], y) and bit(every[(a + 1) % 3], y) and bit(every[(a + 2) % 3], y)
                            and not bit(some[(a + 2) % 3], z)):
                        if code(s0 & codes, k) in (2, PHASE_CODE[a]):
                            found.append((k, a))
                        else:
                            extra = True
        loose += len(cycle) * extra
        axes = tuple(k for k, _ in found)
        for i, s in enumerate(cycle):
            rep = s
            for k in axes:
                rep = rep & ~(3 << 2 * k) | 2 << 2 * k
            out[s] = axes, rep, tuple((k, (a - i) % 3) for k, a in found)
    return out, loose


def compare(d, step, label, number):
    """Errors of Theorem C(1): classes, independence of A(s); histogram of |A(s)|."""
    shape, loose = predicted(d, step)
    errors = sum(label[s] != label[rep] for s, (_, rep, _) in enumerate(shape))
    errors += len({rep for _, rep, _ in shape}) != number
    size = Counter(label)
    errors += sum(size[label[s]] != 2 ** len(axes) for s, (axes, _, _) in enumerate(shape))
    errors += sum((k + 1) % d in axes for axes, _, _ in shape for k in axes)
    return errors, Counter(len(axes) for axes, _, _ in shape), loose, shape


PAIRS = {(0, 0, 0): 7, (0, 0, 1): 3, (1, 0, 0): 4, (1, 0, 1): 0,
         (0, 1, 0): 3, (0, 1, 1): 3, (1, 1, 0): 0, (1, 1, 1): 0}


def explicit_pair(d, E):
    """Section 8.1: two states with one public orbit for a flux with a zero on axis k."""
    k = next(k for k in range(d) if not bit(E, k))

    def public(t):
        w = int(t % 3 != 0)
        return sum((w if j == (k + 1) % d else 1 - w) << j for j in range(d))

    u = sum((2 if bit(E, j) or j == k else 0) << 2 * j for j in range(d))
    one = start = (public(-1), public(0), u)
    two = other = (public(-1), public(0), u - (2 << 2 * k))
    for t in range(3):
        if one[:2] != two[:2] or one[:2] != (public(t - 1), public(t)) or one[2] == two[2]:
            return False
        one, two = tick(d, one, E), tick(d, two, E)
    return one == start and two == other


def last_survivor(d):
    """Flux 1^d: how long axis 0 can keep n_1 = w_0 and n_2 = 0 at times 2 (mod 3)."""
    f, r = tables(d)
    size, ones = 2 ** d, 2 ** d - 1
    alive = [(p, n, u) for p in range(size) if bit(p, 1) and not bit(p, 2 % d)
             for n in range(size) if not bit(n, 1) for u in range(2, 4 ** d, 4)]
    t = 0
    while alive:
        t += 1
        new = []
        for p, n, u in alive:
            p, n, u = n, p ^ f[n][u] ^ ones, r[u]
            if bit(n, 1) == (t % 3 != 0) and not (t % 3 == 2 and bit(n, 2 % d)):
                new.append((p, n, u))
        alive = new
        if t > 1000:
            return None
    return t


def theorem_c():
    number, ticks, errors, pairs, loose = [], [], 0, [], []
    for E in range(8):
        step = successors(3, E)
        label, size, last = classes_by_ticks(3, step)
        number.append(size)
        ticks.append(last)
        wrong, sizes, unused, shape = compare(3, step, label, size)
        errors += wrong
        loose.append(unused)
        table = Counter(phase[0] for _, _, phase in shape if phase)
        pairs.append({key: value // 2 for key, value in table.items()})
    weight = [bin(E).count("1") for E in range(8)]
    check("d=3, constant flux: 4033, 4066, 4087, 4096 classes for wt(E) = 0, 1, 2, 3",
          number, [(4033, 4066, 4087, 4096)[w] for w in weight])
    check("d=3: the final partition is reached after 12, 15, 15, 12 ticks for wt(E) = 0, 1, 2, 3",
          ticks, [(12, 15, 15, 12)[w] for w in weight])
    check("d=3, all 8 fluxes: no error in 'the class of s arises by exchanging 2 and c_a on subsets of A(s)'",
          errors, 0)
    expected = [{(k, a): v for k in range(3) for a in range(3)
                 for v in [PAIRS[bit(E, k), bit(E, (k + 1) % 3), bit(E, (k + 2) % 3)]] if v} for E in range(8)]
    check("d=3: number of pairs for each flux, axis and phase as in the table N", pairs, expected)
    check("d=3: the public conditions alone hold on an axis outside A(s) for 102 states if E=000 and for 9 "
          "states if E=111", (loose[0], loose[7]), (102, 9))
    s, orbit = (word("101"), word("011"), 0 + 4 * 1 + 16 * 3), []
    for _ in range(4):
        orbit.append(s)
        s = tick(3, s, 0)
    expected = [(word("101"), word("011"), 52), (word("011"), word("110"), 1 + 4 * 3),
                (word("110"), word("101"), 3 + 16 * 1), (word("101"), word("011"), 52)]
    check("d=3, E=000: the orbit of (101, 011, codes 0,1,3) has period 3 and its public part satisfies the "
          "conditions on all axes", orbit, expected)

    number, errors, sizes = {}, 0, {}
    for d, fluxes in ((2, range(4)), (4, range(16))):
        for E in fluxes:
            step = successors(d, E)
            label, size = classes_by_doubling(d, step)
            wrong, histogram, _, _ = compare(d, step, label, size)
            errors += wrong
            number[d, E], sizes[d, E] = size, max(histogram)
    check("d=2, constant flux: 250, 253, 253, 256 classes for E = 00, 10, 01, 11",
          [number[2, E] for E in range(4)], [250, 253, 253, 256])
    table = {"0000": 64426, "1000": 65110, "1100": 65422, "1010": 65347, "1110": 65494, "1111": 65536}
    check("d=4, constant flux: 64426 (0000), 65110 (1000), 65422 (1100), 65347 (1010), 65494 (1110), "
          "65536 (1111) classes, all 16 fluxes", {E: number[4, E] for E in range(16)},
          {E: size for b, size in table.items() for E in rotations(4, word(b))})
    check("d=2 and d=4, all fluxes: no error in the description of classes by A(s), and no A(s) has "
          "adjacent axes", errors, 0)
    check("largest class: 2 states for d=2 and E=00, 4 states for d=4 and E=0000",
          (2 ** sizes[2, 0], 2 ** sizes[4, 0]), (2, 4))
    check("d=2,...,7: an explicit pair of states with one public orbit for every constant flux E != 1^d",
          [explicit_pair(d, E) for d in range(2, 8) for E in range(2 ** d - 1)], [True] * 246)
    last = [last_survivor(d) for d in range(2, 7)]
    check("d=2,...,6: under the flux 1^d no axis meets the conditions of A(s) forever; last candidate leaves "
          "at tick %s" % last, None in last, False)


# ---------------------------------------------------------------------------
# Theorem D: masks and information
# ---------------------------------------------------------------------------

def entropy(counts):
    """Entropy of a law with weights 2^i 3^j and a total of the same form, as (x, y) = x - y log2(3)."""
    counts = list(counts)
    total = sum(counts)

    def exponents(c):
        i = j = 0
        while c % 2 == 0:
            c, i = c // 2, i + 1
        while c % 3 == 0:
            c, j = c // 3, j + 1
        if c != 1:
            raise ValueError("not of the form 2^i 3^j")
        return i, j

    i0, j0 = exponents(total)
    x = y = Fraction(0)
    for c in counts:
        i, j = exponents(c)
        x += Fraction(c, total) * (i0 - i)
        y += Fraction(c, total) * (j - j0)
    return x, y


def blocks(d, n):
    """Number of cyclic blocks 10 in n."""
    return sum(bit(n, k) and not bit(n, (k + 1) % d) for k in range(d))


def fan_out(d, state, E, E2):
    """Multiplicities of the second public step over all masks of the first tick."""
    f, r = tables(d)
    p, n, u = state
    n1 = p ^ f[n][u] ^ E
    return n1, Counter(n ^ f[n1][r[u ^ mask]] ^ E2 for mask in range(4 ** d))


def posterior(d, ticks, starts, flux):
    """Every public record leaves exactly the product of the fibres of F as private histories."""
    f, r = tables(d)
    for p0, n0 in starts:
        records, size = Counter(), {}
        for history in itertools.product(range(4 ** d), repeat=ticks):
            p, n, u, record, fibres = p0, n0, history[0], [], 1
            for t in range(ticks):
                g = f[n][u]
                fibres *= FIBRE[d][n][g]
                record.append(g)
                p, n = n, p ^ g ^ flux(t, p, n)
                if t + 1 < ticks:
                    u = r[u ^ history[t + 1]]
            record = tuple(record)
            records[record] += 1
            size[record] = fibres
        if records != size:
            return False
    return True


FIBRE = {}


def theorem_d():
    chiral, uniform = [4] * 4 + [12] * 4, [8] * 8
    spectra = Counter()
    for p, n, u in itertools.product(range(8), range(8), range(64)):
        n1, counts = fan_out(3, (p, n, u), 0, 0)
        spectra[n1 in (0, 7), tuple(sorted(counts.values()))] += 1
    check("d=3, all 4096 states: 64 masks give multiplicities 8^8 if n' is 000 or 111, otherwise 4^4 12^4",
          spectra, {(True, tuple(uniform)): 1024, (False, tuple(chiral)): 3072})
    check("the two examples of section 38.53: states 2712 and 2714 give 4,4,4,4,12,12,12,12 and 8,...,8",
          [[fan_out(3, (h % 8, h // 8 % 8, h // 64), 0, 0)[1][q] for q in range(8)] for h in (2712, 2714)],
          [chiral, uniform])
    good, leaks, census, mean = [], [], [], []
    for d in range(2, 7):
        f, _ = tables(d)
        FIBRE[d] = [Counter(row) for row in f]
        for n in range(2 ** d):
            b = blocks(d, n)
            expected = {2 ** (d - b) * 3 ** (b - i): 2 ** (d - b) * comb(b, i) for i in range(b + 1)}
            good.append(Counter(FIBRE[d][n].values()) == expected)
            leaks.append(entropy(FIBRE[d][n].values()) == (d + b, Fraction(3 * b, 4)))
        number = Counter(blocks(d, n) for n in range(2 ** d))
        census.append(all(number[b] == 2 * comb(d, 2 * b) for b in range(d + 1)))
        mean.append(Fraction(sum(b * c for b, c in number.items()), 2 ** d) == Fraction(d, 4))
    check("d=2,...,6, all n: F(n,u) has the multiplicities 2^(d-b) 3^(b-i) with frequencies 2^(d-b) C(b,i)",
          good, [True] * 124)
    check("d=2,...,6, all n: the entropy of F(n,u) is d - b(1 - H(1/4)) = d + b - (3b/4) log2(3)",
          leaks, [True] * 124)
    check("d=2,...,6: 2 C(d,2b) words have b blocks 10, and the mean of b is d/4", (census, mean),
          ([True] * 5, [True] * 5))
    check("d=2, four ticks, all 16 public starts, flux depending on the public past: every record leaves "
          "exactly the product of fibres as histories of private words",
          posterior(2, 4, itertools.product(range(4), repeat=2), lambda t, p, n: (p * 3 + n * n + t) % 4), True)
    check("d=3, two ticks, all 64 public starts: the same statement",
          posterior(3, 2, itertools.product(range(8), repeat=2), lambda t, p, n: (p * n + 5 * t + 3) % 8), True)
    f, _ = tables(3)
    kernel = Counter((p, n, n, p ^ f[n][u]) for p in range(8) for n in range(8) for u in range(64))
    column = Counter()
    for (_, _, a, b), c in kernel.items():
        column[a, b] += c
    check("d=3: the chain of public pairs has 64 states, each with total incoming probability 1",
          (len(column), set(column.values())), (64, {64}))
    average = [sum((entropy(FIBRE[3][n].values())[i] for n in range(8)), Fraction(0)) / 8 for i in (0, 1)]
    check("d=3: mean leak under the uniform law is 15/4 - (9/16) log2(3) = %.6f bits per tick"
          % (15 / 4 - 9 / 16 * log2(3)), average, [Fraction(15, 4), Fraction(9, 16)])
    known = [Fraction(0), Fraction(0)]
    previous = [NEXT.index(m) for m in range(4)]
    for y, z, y2, z2 in itertools.product((0, 1), repeat=4):
        for g, g2 in itertools.product((0, 1), repeat=2):
            now = [m for m in range(4) if gate(m, y, z) == g]
            later = [previous[m] for m in range(4) if gate(m, y2, z2) == g2]
            law = Counter(a ^ b for a in now for b in later)
            x, y3 = entropy(law.values())
            weight = Fraction(len(now) * len(later), 256)
            known[0] += weight * (2 - x)
            known[1] -= weight * y3
    check("one mask in the steady state: (214 - 93 log2(3))/256 bits per axis, %.4f of 6 bits for d=3"
          % (3 * (214 - 93 * log2(3)) / 256), known, [Fraction(214, 256), Fraction(93, 256)])


# ---------------------------------------------------------------------------
# Theorem E: the cube of section 38.54
# ---------------------------------------------------------------------------

def cube_flux(n, i):
    """Equation (38.54.1)."""
    x, y, z = ([bit(n[i ^ s], k) for k in range(3)] for s in (1, 2, 4))
    a, b, c = (x[1], x[0], x[2]), (y[0], y[2], y[1]), (z[2], z[0], z[1])
    return sum((a[k] ^ b[k] ^ c[k]) << k for k in range(3))


def theorem_e():
    records, periodic = set(), True
    for choice in itertools.product((37, 38), repeat=8):
        world = start = [(0, 2, u) for u in choice]
        record = []
        for _ in range(3):
            n = [cell[1] for cell in world]
            record.append(tuple(cell[:2] for cell in world))
            world = [tick(3, world[i], cube_flux(n, i)) for i in range(8)]
        periodic &= world == start
        records.add(tuple(record))
    check("Theorem E: the 256 world states with cells (0,2,37) or (0,2,38) have period 3 and one public record",
          (periodic, len(records)), (True, 1))


def main():
    theorem_a()
    theorem_b()
    theorem_c()
    theorem_d()
    theorem_e()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
