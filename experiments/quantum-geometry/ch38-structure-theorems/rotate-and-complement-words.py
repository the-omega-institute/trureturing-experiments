"""Finite checks for rotate-and-complement-words.md: words that are turned by one slot and
then complemented, and the same question for other twists, other steps and other letter maps.

A word with m slots of b bits is stored as an integer w < 2^(bm); slot k holds the bits
bk, ..., bk+b-1.  rho is the rotation left by b bits.

  Part 1  Theorem 1: Z(w) = rho(w) xor 11...1
  Part 2  Theorem 2: Z_t(w) = rho(w) xor t for every twist t
  Part 3  Theorem 3: rotation by any number of bits, then complement
  Part 4  Theorem 4 and Corollary 5: arbitrary letter maps on a permuted index set
  Part 5  the 60-bit window and the 64-bit operator of the book, and large parameters

In parts 1 to 4 the left-hand side is brute force: full tables of the map, walks along its
orbits, and explicit enumeration of all words.  In part 5 fixed words are counted by exact
elimination over F_2 on the 60-bit or 64-bit words themselves.  "sample" marks cases drawn
from a fixed pseudo-random generator.  Standard library only, exact integer arithmetic, no
input files.

Run:
    python3 experiments/quantum-geometry/ch38-structure-theorems/rotate-and-complement-words.py
"""

import sys
from itertools import permutations, product
from math import gcd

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


class Rng:
    """splitmix64; fixed seeds make every sample reproducible on every platform."""

    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF

    def below(self, n):
        self.s = (self.s + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = self.s
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        return (z ^ (z >> 31)) % n


# ---------------------------------------------------------------- arithmetic functions

def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def moebius(n):
    result, p = 1, 2
    while n > 1:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            result = -result
        p += 1
    return result


def phi(n):
    return sum(1 for k in range(1, n + 1) if gcd(k, n) == 1)


def v2(n):
    """2-adic valuation; None stands for infinity."""
    return None if n == 0 else (n & -n).bit_length() - 1


def M(q, e):
    return sum(moebius(e // c) * q ** c for c in divisors(e))


# ---------------------------------------------------------------- words and tables

def rotl(w, r, n):
    r %= n
    return ((w << r) | (w >> (n - r))) & ((1 << n) - 1)


def slot_sum(t, b, m):
    s = 0
    for k in range(m):
        s ^= (t >> (b * k)) & ((1 << b) - 1)
    return s


def alternating(s, b, m):
    """slots s, not s, s, not s, ... with slot 0 lowest"""
    full = (1 << b) - 1
    return sum((s if k % 2 == 0 else s ^ full) << (b * k) for k in range(m))


def periods(f):
    """least periods of all points of the permutation x -> f[x], by walking the orbits"""
    per = [0] * len(f)
    for x in range(len(f)):
        if per[x]:
            continue
        orbit, y = [x], f[x]
        while y != x:
            if len(orbit) > len(f):
                raise ValueError("not a permutation")
            orbit.append(y)
            y = f[y]
        for y in orbit:
            per[y] = len(orbit)
    return per


def histogram(values):
    h = {}
    for v in values:
        h[v] = h.get(v, 0) + 1
    return h


# ---------------------------------------------------------------- the formulas of the note

def fixed_count(b, m, d, tau):
    """Theorem 2 (1)"""
    g = gcd(d, m)
    return 2 ** (b * g) if tau == 0 or (d // g) % 2 == 0 else 0


def spectrum(b, m, tau):
    """Theorem 2 (3), (4): {period: number of words}"""
    if tau == 0:
        return {e: M(2 ** b, e) for e in divisors(m)}
    s = v2(m)
    return {2 ** (s + 1) * e: M(2 ** (b * 2 ** s), e) for e in divisors(m >> s)}


def orbit_count(b, m, tau):
    """Theorem 1 (5) and Theorem 2 (4); None if the formula is not an integer"""
    if tau == 0:
        num, den = sum(phi(m // e) * 2 ** (b * e) for e in divisors(m)), m
    else:
        num, den = sum(phi(c) * 2 ** (b * m // c) for c in divisors(m) if c % 2), 2 * m
    return num // den if num % den == 0 else None


# ---------------------------------------------------------------- part 1

def part1():
    pairs = [(b, m) for b in range(1, 17) for m in range(1, 17) if b * m <= 16]
    closed, order, count, fixed, multiple, none = [Tally() for _ in range(6)]
    normal, group, word, spec, orbits, modular = [Tally() for _ in range(6)]
    for b, m in pairs:
        n = b * m
        size, full = 1 << n, (1 << n) - 1
        f = [rotl(w, b, n) ^ full for w in range(size)]
        per = periods(f)
        hist = histogram(per)
        where = (b, m)

        for w in range(size):
            modular.add((f[w] + 2 ** b * w) % full == 0, (b, m, w))
        if n <= 12:
            for w in range(size):
                x = w
                for d in range(2 * m + 1):
                    closed.add(x == rotl(w, b * d, n) ^ (full if d % 2 else 0), (b, m, w, d))
                    x = f[x]

        common = 1
        for p in hist:
            common = common * p // gcd(common, p)
        order.add(common == (m if m % 2 == 0 else 2 * m), where)
        for d in range(2 * m + 1):
            brute = size if d == 0 else sum(c for p, c in hist.items() if d % p == 0)
            count.add(brute == (2 ** (b * gcd(d, m)) if d * m % 2 == 0 else 0), (b, m, d))

        fix = [w for w in range(size) if f[w] == w]
        if m % 2 == 0:
            K, rest = divmod(full, 2 ** b + 1)
            fixed.add(fix == sorted(alternating(s, b, m) for s in range(2 ** b)), where)
            multiple.add(rest == 0 and fix == [j * K for j in range(1, 2 ** b + 1)]
                         and all(alternating(s, b, m) == (2 ** b - s) * K
                                 for s in range(2 ** b)), where)
            for a in (fix if n <= 8 else fix[:1] + fix[-1:]):
                normal.add(all(f[a ^ u] == a ^ rotl(u, b, n) for u in range(size)), (b, m, a))
        else:
            none.add(fix == [], where)
            zm = list(range(size))
            for _ in range(m):
                zm = [f[x] for x in zm]
            group.add(zm == [w ^ full for w in range(size)]
                      and [f[x] for x in zm] == [rotl(w, b, n) for w in range(size)], where)

        if n <= 12:
            a = fix[0] if m % 2 == 0 else 0
            for w in range(size):
                r = next(p for p in divisors(m) if rotl(w ^ a, b * p, n) == w ^ a)
                word.add(per[w] == (r if m % 2 == 0 else 2 * r), (b, m, w))
        factor = 1 if m % 2 == 0 else 2
        spec.add(hist == {factor * e: M(2 ** b, e) for e in divisors(m)}
                 and min(hist.values()) > 0, where)
        total = sum(phi(m // e) * 2 ** (b * e) for e in divisors(m))
        orbits.add(total == factor * m * sum(c // p for p, c in hist.items()), where)

    closed.report("Theorem 1 (1): Z^d w = rho^d w + (d mod 2) 1 for every word, bm <= 12 and "
                  "0 <= d <= 2m", 376646)
    order.report("Theorem 1 (1): the order of Z is lcm(2,m), all (b,m) with bm <= 16", 50)
    count.report("Theorem 1 (2): number of words with Z^d w = w is 2^(b gcd(d,m)) for dm even and "
                 "0 for dm odd, 0 <= d <= 2m, bm <= 16", 490)
    fixed.report("Theorem 1 (3): for even m the unchanged words are the 2^b alternating words", 20)
    multiple.report("Theorem 1 (3): they are the first 2^b positive multiples of "
                    "K = (2^(bm)-1)/(2^b+1), and W_s = (2^b - s) K", 20)
    none.report("Theorem 1 (3): for odd m no word is unchanged", 30)
    normal.report("Theorem 1 (4): Z(a+u) = a + rho u for even m, every u, and every unchanged a if "
                  "bm <= 8 or the least and the greatest a if 8 < bm <= 16", 64)
    group.report("Theorem 1 (4): Z^m = complement and Z^(m+1) = rho for odd m", 30)
    word.report("Theorem 1 (5): the period of every single word, bm <= 12", 35978)
    spec.report("Theorem 1 (5): the periods and the number of words with each period", 50)
    orbits.report("Theorem 1 (5): the number of orbits", 50)
    modular.report("Section 6: Z(w) = -2^b w modulo 2^(bm)-1 for every word", 576650)


# ---------------------------------------------------------------- part 2

def swap_map(x, y, b):
    """the linear involution v -> v + (c.v)(x+y) with c.x = c.y = 1 that exchanges x and y"""
    if x == y:
        return lambda v: v
    c = next(c for c in range(1 << b)
             if bin(c & x).count("1") % 2 == 1 and bin(c & y).count("1") % 2 == 1)
    return lambda v: v ^ ((x ^ y) if bin(c & v).count("1") % 2 else 0)


def part2():
    pairs = [(b, m) for b in range(1, 10) for m in range(1, 10) if b * m <= 9]
    count, coset, crit, once, half = [Tally() for _ in range(5)]
    order, spec, orbits, turn = [Tally() for _ in range(4)]
    for b, m in pairs:
        n = b * m
        size, low = 1 << n, (1 << b) - 1
        hits, solvable = [0] * size, 0
        rho_fixed = [[w for w in range(size) if rotl(w, b * d, n) == w] for d in range(2 * m + 1)]
        for t in range(size):
            tau = slot_sum(t, b, m)
            f = [rotl(w, b, n) ^ t for w in range(size)]
            per = periods(f)
            hist = histogram(per)
            for d in range(2 * m + 1):
                brute = size if d == 0 else sum(c for p, c in hist.items() if d % p == 0)
                count.add(brute == fixed_count(b, m, d, tau), (b, m, t, d))
                if n <= 8 and brute:
                    fix = [w for w in range(size) if d == 0 or d % per[w] == 0]
                    coset.add(sorted(fix[0] ^ u for u in rho_fixed[d]) == fix, (b, m, t, d))
            fix = [w for w in range(size) if f[w] == w]
            crit.add(bool(fix) == (tau == 0), (b, m, t))
            solvable += bool(fix)
            for w in fix:
                hits[w] += 1
            common = 1
            for p in hist:
                common = common * p // gcd(common, p)
            order.add(common == (m if tau == 0 else 2 * m), (b, m, t))
            if tau:
                x = list(range(size))
                for _ in range(m):
                    x = [f[y] for y in x]
                shift = sum(tau << (b * k) for k in range(m))
                turn.add(x == [w ^ shift for w in range(size)], (b, m, t))
            spec.add(hist == spectrum(b, m, tau) and min(hist.values()) > 0, (b, m, t))
            orbits.add(orbit_count(b, m, tau) == sum(c // p for p, c in hist.items()), (b, m, t))
        once.add(hits == [1] * size, (b, m))
        half.add(solvable == 2 ** (b * (m - 1)), (b, m))

    count.report("Theorem 2 (1): number of words with Z_t^d w = w for every twist t, bm <= 9 and "
                 "0 <= d <= 2m", 28486)
    coset.report("Theorem 2 (1): a nonempty set of such words is a coset of the words with "
                 "rho^d w = w, every t, bm <= 8", 7914)
    crit.report("Theorem 2 (2): Z_t has an unchanged word exactly when the slot sum of t is 0", 3210)
    half.report("Theorem 2 (2): this holds for 2^(b(m-1)) twists", 23)
    once.report("Theorem 2 (2): every word is unchanged under exactly one twist", 23)
    turn.report("Theorem 2 (4): if the slot sum tau is not 0, Z_t^m adds tau to every slot", 2519)
    order.report("Theorem 2 (3), (4): the order is m for slot sum 0 and 2m otherwise", 3210)
    spec.report("Theorem 2 (3), (4): the periods and the number of words with each period", 3210)
    orbits.report("Theorem 2 (3), (4): the number of orbits", 3210)

    trans, affine, types, ring = [Tally() for _ in range(4)]
    for b, m in pairs:
        n = b * m
        if n > 6:
            continue
        size, low = 1 << n, (1 << b) - 1
        table = [[rotl(w, b, n) ^ t for w in range(size)] for t in range(size)]
        tau = [slot_sum(t, b, m) for t in range(size)]
        index = {tuple(f): t for t, f in enumerate(table)}
        reached = [set() for _ in range(size)]
        for t in range(size):
            for a in range(size):
                reached[t].add(index.get(tuple(table[t][w ^ a] ^ a for w in range(size))))
        for t in range(size):
            for u in range(size):
                trans.add((u in reached[t]) == (tau[t] == tau[u]), (b, m, t, u))
        step = {}
        for a in range(size):
            step.setdefault(a ^ rotl(a, b, n), a)
        type_of = [histogram(periods(f)) for f in table]
        for t in range(size):
            for u in range(size):
                same = (tau[t] == 0) == (tau[u] == 0)
                types.add((type_of[t] == type_of[u]) == same, (b, m, t, u))
                if tau[t] and tau[u]:
                    L = swap_map(tau[t], tau[u], b)

                    def Lw(w):
                        return sum(L((w >> (b * k)) & low) << (b * k) for k in range(m))

                    a = step.get(Lw(t) ^ u)
                    image = [Lw(w) for w in range(size)]
                    affine.add(a is not None and sorted(image) == list(range(size)) and all(
                        image[table[t][w]] ^ a == table[u][image[w] ^ a]
                        for w in range(size)), (b, m, t, u))
        # the ring with one seam: s_i <- s_{i+1}, and s_{m-1} <- s_0 + tau
        for t in range(size):
            T = [0] * m
            for k in range(1, m):
                T[k] = T[k - 1] ^ ((t >> (b * k)) & low)

            def to_ring(w):
                v = [((w >> (b * k)) & low) ^ T[k] for k in range(m)]
                return tuple(reversed(v))

            good = True
            for w in range(size):
                s = to_ring(w)
                good &= to_ring(table[t][w]) == s[1:] + (s[0] ^ tau[t],)
            ring.add(good, (b, m, t))
    trans.report("Theorem 2 (5): Z_t and Z_t' are conjugate by a translation exactly when the slot "
                 "sums agree, bm <= 6", 19364)
    types.report("Theorem 2 (5): equal cycle type exactly when both slot sums are 0 or both are "
                 "not, bm <= 6", 19364)
    affine.report("Theorem 2 (5): an explicit affine conjugation for every pair of nonzero slot "
                  "sums, bm <= 6", 12162)
    ring.report("Section 5: a change of letters turns Z_t into the ring with one seam, bm <= 6", 394)

    f = [rotl(w, 1, 2) ^ 1 for w in range(4)]
    check("Example after Theorem 2: for b = 1, m = 2 and t = (1,0) the four words form one orbit, "
          "so Z_t^2 leaves no word unchanged although dm = 4 is even",
          (periods(f), sum(f[f[w]] == w for w in range(4))), ([4, 4, 4, 4], 0))


# ---------------------------------------------------------------- part 3

def part3():
    spec, crit, fixed, only_g, conj = [Tally() for _ in range(5)]
    for n in range(1, 14):
        full, size = (1 << n) - 1, 1 << n
        by_gcd = {}
        steps = range(n) if n > 9 else range(-n - 1, 2 * n + 2)
        for r in steps:
            g = gcd(n, r)
            N = n // g
            f = [rotl(w, r, n) ^ full for w in range(size)]
            spec.add(histogram(periods(f)) == spectrum(g, N, slot_sum(full, g, N)), (n, r))
            fix = [w for w in range(size) if f[w] == w]
            even = r != 0 and v2(r) < v2(n)
            crit.add(bool(fix) == even and even == (N % 2 == 0), (n, r))
            if even:
                K = full // (2 ** g + 1)
                fixed.add(fix == [j * K for j in range(1, 2 ** g + 1)], (n, r))
            only_g.add(by_gcd.setdefault(g, fix) == fix, (n, r))
            if n <= 10:
                # bit j of slot k is bit j + kr of the word
                place = [(j + k * r) % n for k in range(N) for j in range(g)]

                def regroup(w):
                    return sum(((w >> p) & 1) << i for i, p in enumerate(place))

                conj.add(sorted(place) == list(range(n)) and all(
                    regroup(f[w]) == rotl(regroup(w), g, n) ^ full for w in range(size)), (n, r))
    label = "n <= 13, every step r mod n, and for n <= 9 also every r from -n-1 to 2n+1"
    spec.report("Theorem 3 (1): periods and numbers of words, " + label, 208)
    conj.report("Theorem 3 (1): the regrouping of bits conjugates the map to Z with slot width "
                "gcd(n,r), n <= 10", 172)
    crit.report("Theorem 3 (2): an unchanged word exists exactly when v_2(r) < v_2(n)", 208)
    fixed.report("Theorem 3 (2): the unchanged words are the first 2^g multiples of "
                 "(2^n-1)/(2^g+1)", 64)
    only_g.report("Theorem 3 (2): they depend on r only through g = gcd(n,r)", 208)


# ---------------------------------------------------------------- part 4

def compose(f, g):
    """f after g"""
    return tuple(f[x] for x in g)


def power(h, k):
    out = tuple(range(len(h)))
    for _ in range(k):
        out = compose(h, out)
    return out


def fixed_letters(h):
    return [x for x in range(len(h)) if h[x] == x]


def cycles_of(pi):
    seen, out = set(), []
    for i in range(len(pi)):
        if i not in seen:
            c, j = [], i
            while j not in seen:
                seen.add(j)
                c.append(j)
                j = pi[j]
            out.append(c)
    return out


def one_turn(pi, sigma, i, length, q):
    h, j = tuple(range(q)), i
    for _ in range(length):
        h, j = compose(sigma[j], h), pi[j]
    return h


def skew_case(q, pi, sigma, dmax, count, start):
    I = range(len(pi))
    cyc = cycles_of(pi)
    turns = [[one_turn(pi, sigma, i, len(c), q) for i in c] for c in cyc]
    words = list(product(range(q), repeat=len(pi)))
    image = {w: w for w in words}
    for d in range(dmax + 1):
        brute = sum(image[w] == w for w in words)
        want = 1
        for c, hs in zip(cyc, turns):
            g = gcd(d, len(c))
            sizes = {len(fixed_letters(power(h, d // g))) for h in hs}
            start.add(len(sizes) == 1, (q, pi, sigma, d))
            want *= min(sizes) ** g
        count.add(brute == want, (q, pi, sigma, d))
        for w in words:
            u, v = image[w], [0] * len(pi)
            for i in I:
                v[pi[i]] = sigma[i][u[i]]
            image[w] = tuple(v)


def part4():
    count, start = Tally(), Tally()
    for q, size, dmax in [(0, 0, 3), (2, 0, 3), (0, 1, 4), (0, 2, 4), (1, 3, 6), (2, 1, 6),
                          (2, 2, 6), (2, 3, 8), (3, 1, 7), (3, 2, 7)]:
        maps = list(product(range(q), repeat=q))
        for pi in permutations(range(size)):
            for sigma in product(maps, repeat=size):
                skew_case(q, pi, sigma, dmax, count, start)
    for pi in [(1, 2, 3, 0), (1, 0, 3, 2), (1, 2, 0, 3)]:
        for sigma in product(list(product(range(2), repeat=2)), repeat=4):
            skew_case(2, pi, sigma, 8, count, start)
    count.report("Theorem 4: number of words with F^d w = w, all letter maps, bijective or not, for "
                 "the alphabets and index sets listed in the note", 22565)
    start.report("Theorem 4: the size of Fix(h^(d/g)) is the same for every starting point of a "
                 "cycle", 36029)

    rng = Rng(38031)
    count, start = Tally(), Tally()
    for _ in range(300):
        q, size = 1 + rng.below(4), 1 + rng.below(5)
        pool, pi = list(range(size)), []
        while pool:
            pi.append(pool.pop(rng.below(len(pool))))
        sigma = tuple(tuple(rng.below(q) for _ in range(q)) for _ in range(size))
        skew_case(q, tuple(pi), sigma, 12, count, start)
    count.report("Theorem 4: 300 sample cases with up to 4 letters and 5 places, 0 <= d <= 12", 3900)

    formula, first, cyc, flip = [Tally() for _ in range(4)]
    for q in range(6):
        maps = list(product(range(q), repeat=q)) if q <= 4 else list(permutations(range(q)))
        for h in maps:
            lengths = [len(c) for c in cycles_of(h)] if len(set(h)) == q else None
            for m in range(1, 6):
                if q ** m > 256:
                    continue
                words = list(product(range(q), repeat=m))
                image = list(words)
                for d in range(1, 9):
                    image = [tuple(h[u[k - 1]] for k in range(m)) for u in image]
                    lcm = m * d // gcd(m, d)
                    formula.add(sum(u == w for u, w in zip(image, words))
                                == len(fixed_letters(power(h, lcm))) ** gcd(m, d), (h, m, d))
                fix = [w for w in words if all(w[(k + 1) % m] == h[w[k]] for k in range(m))]
                first.add(sorted(w[0] for w in fix) == fixed_letters(power(h, m)), (h, m))
                on_cycle = any(next((p for p in range(1, q + 1) if power(h, p)[x] == x), 0)
                               and m % next(p for p in range(1, q + 1) if power(h, p)[x] == x) == 0
                               for x in range(q))
                cyc.add(bool(fix) == on_cycle, (h, m))
                if lengths and len(set(lengths)) == 1:
                    p = lengths[0]
                    flip.add(len(fix) == (q if m % p == 0 else 0), (h, m))
    formula.report("Corollary 5 (1): number of words with Z_h^d w = w, all maps of at most 4 letters "
                   "and all permutations of 5, 1 <= d <= 8", 12392)
    first.report("Corollary 5 (2): w -> w_0 maps the unchanged words one-to-one onto the letters "
                 "fixed by h^m", 1549)
    cyc.report("Corollary 5 (2): an unchanged word exists exactly when h has a cycle whose length "
               "divides m", 1549)
    flip.report("Corollary 5 (3): if all cycles of h have length p, there are |A| unchanged words "
                "for p | m and none otherwise", 145)
    kappa = tuple({0: 3, 3: 0}.get(x, x) for x in range(4))
    check("Example after Corollary 5: exchanging the digits 0 and 3 in every slot leaves 2 words "
          "unchanged for m = 1, 3, 5 and 4 words for m = 2, 4",
          [sum(all(w[(k + 1) % m] == kappa[w[k]] for k in range(m))
               for w in product(range(4), repeat=m)) for m in range(1, 6)], [2, 4, 2, 4, 2])


# ---------------------------------------------------------------- part 5

MASK60 = (1 << 60) - 1


def zoom(w):
    """the 64-bit operator of the book, literally"""
    low = w & MASK60
    return (((low << 6) & MASK60) | (low >> 54)) ^ MASK60


def iterate(F, d, w):
    for _ in range(d):
        w = F(w)
    return w


def eliminate(columns):
    basis = {}
    for v in columns:
        while v:
            h = v.bit_length() - 1
            if h not in basis:
                basis[h] = v
                break
            v ^= basis[h]
    return basis


def affine_fixed(F, n):
    """number of w < 2^n with F(w) = w for an affine map F over F_2"""
    c = F(0)
    basis = eliminate([F(1 << i) ^ c ^ (1 << i) for i in range(n)])
    v = c
    while v:
        h = v.bit_length() - 1
        if h not in basis:
            return 0
        v ^= basis[h]
    return 2 ** (n - len(basis))


def part5():
    W, K = 0x0A95A95A95A95A95, (2 ** 60 - 1) // 65
    check("Section 8: K = (2^60-1)/65 = 17737253917028415, W = 0x0A95A95A95A95A95 is the "
          "alternating word with seed 21, and W = 43 K = 762701918432221845",
          (K * 65 == 2 ** 60 - 1, K, alternating(21, 6, 10), 43 * K, W),
          (True, 17737253917028415, W, W, 762701918432221845))
    check("Section 8: K, 2K, ..., 64K are unchanged by the 64-bit operator, 0 and 65K = 2^60-1 "
          "are exchanged",
          ([j for j in range(66) if zoom(j * K) != j * K], zoom(0), zoom(65 * K)),
          ([0, 65], 65 * K, 0))
    check("Corollary 6: number of 64-bit words with zoom^d w = w is 2^(6 gcd(d,10)), 1 <= d <= 60",
          [affine_fixed(lambda w: iterate(zoom, d, w), 64) for d in range(1, 61)],
          [2 ** (6 * gcd(d, 10)) for d in range(1, 61)])
    linear = [zoom(1 << i) ^ zoom(0) for i in range(64)]
    check("Corollary 6: the linear part of the 64-bit operator has rank 60 and its values stay "
          "below 2^60, so it is 16-to-1 onto the words below 2^60",
          (len(eliminate(linear)), max(linear) < 2 ** 60, zoom(0) < 2 ** 60), (60, True, True))
    check("Corollary 6: ten steps give w & (2^60-1); both sides are affine and agree at 0 and at "
          "the 64 unit words",
          [iterate(zoom, 10, w) for w in [0] + [1 << i for i in range(64)]],
          [w & MASK60 for w in [0] + [1 << i for i in range(64)]])
    spec = spectrum(6, 10, 0)
    check("Section 8: periods 1, 2, 5, 10 of the 60-bit words and the number of words with each",
          (spec, sum(spec.values()) == 2 ** 60),
          ({1: 64, 2: 4032, 5: 1073741760, 10: 1152921503533101120}, True))
    check("Section 8: number of orbits of the 60-bit words",
          (orbit_count(6, 10, 0), sum(c // p for p, c in spec.items())),
          (115292150568060544, 115292150568060544))

    def step(r):
        return lambda w: rotl(w, r, 60) ^ MASK60

    counted = Tally()
    for r in range(60):
        g = gcd(60, r)
        for d in range(1, 9):
            want = 2 ** (g * gcd(d, 60 // g)) if d * (60 // g) % 2 == 0 else 0
            counted.add(affine_fixed(lambda w: iterate(step(r), d, w), 60) == want, (r, d))
    counted.report("Theorem 3 on 60 bits: words unchanged by d steps of r bits, every r mod 60 and "
                   "1 <= d <= 8", 480)
    table = {}
    for r in range(60):
        table.setdefault(gcd(60, r), set()).add(affine_fixed(step(r), 60))
    check("Section 8, table: unchanged 60-bit words for every value of gcd(60,r)",
          {g: sorted(c) for g, c in table.items()},
          {1: [2], 2: [4], 3: [8], 5: [32], 6: [64], 10: [1024], 15: [32768], 30: [2 ** 30],
           4: [0], 12: [0], 20: [0], 60: [0]})
    check("Section 8: 45 of the 60 steps leave some word unchanged, namely those not divisible "
          "by 4", [r for r in range(60) if affine_fixed(step(r), 60)],
          [r for r in range(60) if r % 4])
    nibble = spectrum(4, 15, 15)
    check("Section 8: a step of 4 bits has the periods 2, 6, 10, 30",
          (nibble, sum(nibble.values()) == 2 ** 60),
          ({2: 16, 6: 4080, 10: 1048560, 30: 2 ** 60 - 2 ** 20 - 2 ** 12 + 2 ** 4}, True))

    keys, rng = Tally(), Rng(60)
    for i in range(200):
        t = rng.below(1 << 60)
        if i % 2:                       # change slot 0 so that the slot sum becomes 0
            t ^= slot_sum(t, 6, 10)
        elif slot_sum(t, 6, 10) == 0:
            t ^= 1
        tau = slot_sum(t, 6, 10)
        for d in range(1, 21):
            keys.add(affine_fixed(lambda w: iterate(lambda x: rotl(x, 6, 60) ^ t, d, w), 60)
                     == fixed_count(6, 10, d, tau), (t, d))
    keys.report("Section 8: words unchanged by d steps of 6 bits followed by a 60-bit key, "
                "200 sample keys, 100 of them with slot sum 0, 1 <= d <= 20", 4000)
    other = spectrum(6, 10, 1)
    # the keys with an unchanged word are the values of the linear map w -> w + rho w
    solvable = len(eliminate([(1 << i) ^ rotl(1 << i, 6, 60) for i in range(60)]))
    check("Section 8: 2^54 of the 2^60 keys, one in 64, leave some word unchanged, and any other key "
          "gives the periods 4 and 20",
          (solvable, other, sum(other.values()) == 2 ** 60),
          (54, {4: 2 ** 12, 20: 2 ** 60 - 2 ** 12}, True))

    check("Section 9: orbit counts for b = 1 and m = 1..10, slot sum 0 and 1, begin like the OEIS "
          "sequences A000031 and A000016",
          [[orbit_count(1, m, tau) for m in range(1, 11)] for tau in (0, 1)],
          [[2, 3, 4, 6, 8, 14, 20, 36, 60, 108], [1, 1, 2, 2, 4, 6, 10, 16, 30, 52]])

    big, coprime, total = Tally(), Tally(), Tally()
    for b in range(1, 11):
        for m in range(2, 31, 2):
            n = b * m
            KK, rest = divmod(2 ** n - 1, 2 ** b + 1)
            big.add(rest == 0 and all(
                alternating(s, b, m) == (2 ** b - s) * KK
                and rotl((2 ** b - s) * KK, b, n) ^ ((1 << n) - 1) == (2 ** b - s) * KK
                for s in range(2 ** b)), (b, m))
    big.report("Theorem 1 (3) for long words: W_s = (2^b - s) K is unchanged, every s, b <= 10 and "
               "even m <= 30", 150)
    for b in range(1, 41):
        for m in range(1, 41, 2):
            coprime.add(gcd(2 ** b + 1, 2 ** (b * m) - 1) == 1, (b, m))
    coprime.report("Section 6: 2^b+1 and 2^(bm)-1 are coprime for odd m, b, m <= 40", 800)
    for b in range(1, 7):
        for m in range(1, 61):
            for tau in (0, 1):
                s = spectrum(b, m, tau)
                total.add(sum(s.values()) == 2 ** (b * m) and all(c % p == 0 and c > 0
                                                                  for p, c in s.items())
                          and sum(c // p for p, c in s.items()) == orbit_count(b, m, tau),
                          (b, m, tau))
    total.report("Theorem 2 (3), (4): the word counts add up to 2^(bm), each is a positive multiple "
                 "of its period, and the orbits add up to the closed formula, b <= 6, m <= 60", 720)


if __name__ == "__main__":
    part1()
    part2()
    part3()
    part4()
    part5()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)
