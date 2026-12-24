"""Finite checks for coprime-denominator-fractran.md: FRACTRAN programs with pairwise
coprime denominators.

A program is a list of reduced fractions a/d with d >= 2.  Rule i is enabled at a positive
integer N when d_i divides N; firing it replaces N by N a_i / d_i.  States are stored as
exponent vectors over the primes S that divide the numerators and denominators.  Conway's
semantics fires the first enabled rule of the list.

  Part 0  Lemma 1: a coprime base of the numerators, denominators and input replaces the primes
  Part 1  Theorem 1: firing one rule never disables another iff the denominators are coprime
  Part 2  Theorem 2: least action, uniqueness of the halting firing vector, the iteration of F
  Part 3  Theorem 3: the base-b carry chain, its closed forms, and the program of the book
  Part 4  Theorem 4: halting on every input, pumping and ranking vectors, spectral test
  Part 5  Theorem 5: halting on a given input, selections, size bound, monotonicity, and the
          computation of the minimal non-halting inputs
  Part 6  Theorem 6: from 3-SAT to residue classes to a ring program with coprime denominators

Exact decisions used by the checks:
  * all runs from a state are explored by breadth-first search over firing vectors;
  * an infinite run is certified by two states x_s <= x_t (s < t) on one run, since the
    segment between them can then be repeated forever; for coprime denominators no run from
    the same input then halts (Theorem 2);
  * a pumping vector w >= 0, w != 0 with M w >= 0 is decided by enumerating the extreme rays
    of the pointed cone {w >= 0, M w >= 0}; a ranking vector y >= 0 with y^T M <= -1 by
    enumerating the vertices of the pointed polyhedron {y >= 0, y^T M <= -1};
  * rho(B) >= 1 for a nonnegative rational matrix B is decided by a Sturm sequence of the
    characteristic polynomial on [1, R], R above every eigenvalue modulus (Perron-Frobenius
    makes rho(B) an eigenvalue).
Everything else covers the finite ranges named in the labels.  "sample" marks programs drawn
from a fixed pseudo-random generator.  Standard library only, exact integer and rational
arithmetic, no input files.

Run:
    python3 experiments/quantum-geometry/ch38-structure-theorems/coprime-denominator-fractran.py
"""

import itertools
import sys
from fractions import Fraction
from math import gcd, prod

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


class Rng:
    """splitmix64; fixed seeds make every sample reproducible on every platform."""

    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF

    def next(self):
        self.s = (self.s + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = self.s
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        return z ^ (z >> 31)

    def below(self, n):
        return self.next() % n

    def between(self, lo, hi):
        return lo + self.below(hi - lo + 1)

    def choice(self, items):
        return items[self.below(len(items))]

    def shuffled(self, items):
        items = list(items)
        for i in range(len(items) - 1, 0, -1):
            j = self.below(i + 1)
            items[i], items[j] = items[j], items[i]
        return items


PRIMES = [n for n in range(2, 120) if all(n % q for q in range(2, n))]


def factor(n):
    f = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def leq(x, y):
    return all(a <= b for a, b in zip(x, y))


def digits(n, b):
    out = []
    while n:
        out.append(n % b)
        n //= b
    return out


def sb(n, b):
    return sum(digits(n, b))


# ---------------------------------------------------------------------------
# Programs in exponent coordinates
# ---------------------------------------------------------------------------

class Program:
    def __init__(self, fracs):
        self.fracs = [(a, d) for a, d in fracs]
        for a, d in self.fracs:
            assert a >= 1 and d >= 2 and gcd(a, d) == 1
        S = set()
        for a, d in self.fracs:
            S |= set(factor(a)) | set(factor(d))
        self.S = sorted(S)
        self.k = len(self.fracs)
        self.m = len(self.S)
        fa = [factor(a) for a, d in self.fracs]
        fd = [factor(d) for a, d in self.fracs]
        self.alpha = [tuple(f.get(q, 0) for q in self.S) for f in fa]
        self.delta = [tuple(f.get(q, 0) for q in self.S) for f in fd]
        self.mu = [tuple(self.alpha[i][t] - self.delta[i][t] for t in range(self.m))
                   for i in range(self.k)]
        self.Q = [[t for t in range(self.m) if self.delta[i][t] > 0] for i in range(self.k)]

    def coprime(self):
        ds = [d for a, d in self.fracs]
        return all(gcd(ds[i], ds[j]) == 1 for i in range(self.k) for j in range(i + 1, self.k))

    def vec(self, N):
        f = factor(N)
        return tuple(f.get(q, 0) for q in self.S)

    def num(self, x):
        return prod(q ** e for q, e in zip(self.S, x))

    def enabled(self, x, i):
        return all(x[t] >= self.delta[i][t] for t in self.Q[i])

    def fire(self, x, i):
        mu = self.mu[i]
        return tuple(x[t] + mu[t] for t in range(self.m))

    def y(self, x, u):
        return tuple(x[t] + sum(u[i] * self.mu[i][t] for i in range(self.k))
                     for t in range(self.m))

    def stabilising(self, x, u):
        yy = self.y(x, u)
        return all(any(yy[t] < self.delta[i][t] for t in self.Q[i]) for i in range(self.k))

    def F(self, x, u):
        out = []
        for i in range(self.k):
            best = None
            for t in self.Q[i]:
                tot = x[t] + sum(self.alpha[j][t] * u[j] for j in range(self.k) if j != i)
                val = tot // self.delta[i][t]
                best = val if best is None or val < best else best
            out.append(best)
        return tuple(out)

    def kleene(self, x, cap):
        """returns (limit, monotone) or (None, monotone) if not constant within cap steps."""
        u = tuple([0] * self.k)
        mono = True
        for _ in range(cap):
            v = self.F(x, u)
            if not leq(u, v):
                mono = False
            if v == u:
                return u, mono
            u = v
        return None, mono

    def explore(self, x, cap):
        """all legal firing vectors from x; returns (vectors, terminal vectors, complete)."""
        start = tuple([0] * self.k)
        seen = {start}
        frontier = [start]
        terms = []
        while frontier:
            nxt = []
            for w in frontier:
                st = self.y(x, w)
                en = [i for i in range(self.k) if self.enabled(st, i)]
                if not en:
                    terms.append(w)
                for i in en:
                    w2 = w[:i] + (w[i] + 1,) + w[i + 1:]
                    if w2 not in seen:
                        if len(seen) >= cap:
                            return seen, terms, False
                        seen.add(w2)
                        nxt.append(w2)
            frontier = nxt
        return seen, terms, True

    def conway(self, x, order, cap):
        """Conway run with priority list `order`.  Returns ('halt', state, steps, counts),
        ('loop', s, t) if states x_s <= x_t with s < t occur, or ('cap',)."""
        hist = [x]
        counts = [0] * self.k
        for step in range(cap):
            for i in order:
                if self.enabled(x, i):
                    x = self.fire(x, i)
                    counts[i] += 1
                    break
            else:
                return ("halt", x, step, tuple(counts))
            for s, old in enumerate(hist):
                if leq(old, x):
                    return ("loop", s, len(hist))
            hist.append(x)
        return ("cap",)


def random_coprime_program(rng, k, top=3):
    """k rules with pairwise coprime denominators, one or two primes each; the numerators feed
    the other rules' primes with probability 1/2 each, and sometimes a prime no rule consumes."""
    primes = rng.shuffled(PRIMES[:7])
    Q = []
    for _ in range(k):
        nq = rng.choice([1, 1, 2])
        Q.append(primes[:nq])
        primes = primes[nq:]
    fr = []
    for i in range(k):
        d = prod(q ** rng.between(1, top) for q in Q[i])
        a = 1
        for j in range(k):
            if j != i:
                for q in Q[j]:
                    if rng.below(2):
                        a *= q ** rng.between(1, top)
        if primes and rng.below(4) == 0:
            a *= primes[0] ** rng.between(1, 2)
        fr.append((a, d))
    return Program(fr)


# ---------------------------------------------------------------------------
# Part 0. Lemma 1: coprime bases replace the primes
# ---------------------------------------------------------------------------

def coprime_base(numbers):
    """pairwise coprime integers > 1 such that every input is a product of their powers;
    returns (base, number of refinement steps)."""
    L = [n for n in numbers if n > 1]
    steps = 0
    while True:
        pair = next(((i, j) for i in range(len(L)) for j in range(i + 1, len(L))
                     if gcd(L[i], L[j]) > 1), None)
        if pair is None:
            return sorted(L), steps
        i, j = pair
        g = gcd(L[i], L[j])
        new = [L[i] // g, L[j] // g, g]
        L = [L[t] for t in range(len(L)) if t not in pair] + [n for n in new if n > 1]
        steps += 1


def base_vector(n, G):
    out = []
    for g in G:
        e = 0
        while n % g == 0:
            n //= g
            e += 1
        out.append(e)
    return tuple(out) if n == 1 else None


def with_vectors(alpha, delta, S):
    P = object.__new__(Program)
    P.S, P.k, P.m = list(S), len(alpha), len(S)
    P.alpha, P.delta = [tuple(v) for v in alpha], [tuple(v) for v in delta]
    P.mu = [tuple(a - d for a, d in zip(P.alpha[i], P.delta[i])) for i in range(P.k)]
    P.Q = [[t for t in range(P.m) if P.delta[i][t] > 0] for i in range(P.k)]
    return P


def part0():
    rng = Rng(11)
    bad_base = bad_steps = bad_run = cnt = proper = 0
    composite = dict(zip(PRIMES[:7], [6, 35, 143, 323, 667, 1147, 1763]))
    for trial in range(300):
        P = random_coprime_program(rng, rng.choice([2, 3]))
        if trial % 2:       # replace the primes by pairwise coprime products of two primes
            P = Program([(prod(composite[q] ** e for q, e in zip(P.S, P.alpha[i])),
                          prod(composite[q] ** e for q, e in zip(P.S, P.delta[i])))
                         for i in range(P.k)])
        N = P.num([rng.between(0, 4) for _ in P.S])
        nums = [n for f in P.fracs for n in f] + [N]
        G, steps = coprime_base(nums)
        cnt += 1
        vecs = [base_vector(n, G) for n in nums]
        if any(v is None for v in vecs) or any(gcd(a, b) > 1
                                               for a, b in itertools.combinations(G, 2)):
            bad_base += 1
            continue
        if 2 ** steps > prod(nums):
            bad_steps += 1
        proper += any(len(factor(g)) > 1 for g in G)
        PG = with_vectors(vecs[0:-1:2], vecs[1:-1:2], G)
        r = P.conway(P.vec(N), range(P.k), cap=3000)
        rG = PG.conway(vecs[-1], range(P.k), cap=3000)
        if r[0] != rG[0] or (r[0] == "halt" and (P.num(r[1]), r[2:]) != (PG.num(rG[1]), rG[2:])):
            bad_run += 1
    check("(L1) sample of %d coprime programs with an input: refinement gives a coprime base in "
          "which all numbers factor" % cnt, bad_base, 0)
    check("(L1) the same %d cases: the number of refinement steps is at most log2 of the product "
          "of the numbers" % cnt, bad_steps, 0)
    check("(L1) the same %d cases: runs computed over the base agree with runs computed over the "
          "primes (%d bases contain a number with two prime factors)" % (cnt, proper),
          (bad_run, proper >= 50), (0, True))


# ---------------------------------------------------------------------------
# Part 1. Theorem 1
# ---------------------------------------------------------------------------

def part1():
    pool = [(a, d) for d in range(2, 21) for a in range(1, 21) if gcd(a, d) == 1]
    cop_bad = 0
    witness_bad = 0
    ncop = nnon = 0
    for (a1, d1), (a2, d2) in itertools.product(pool, repeat=2):
        g = gcd(d1, d2)
        L = d1 * d2 // g
        if g == 1:
            ncop += 1
            for m in range(1, 31):
                N = L * m
                if (N // d1 * a1) % d2 != 0:
                    cop_bad += 1
                    break
        else:
            nnon += 1
            if (L // d1 * a1) % d2 == 0:
                witness_bad += 1
    check("(1) %d ordered pairs of reduced fractions a/d, a <= 20, 2 <= d <= 20, coprime "
          "denominators: firing the first never disables the second at N = m lcm(d, d'), m <= 30"
          % ncop, cop_bad, 0)
    check("(1) %d ordered pairs with gcd(d, d') > 1: firing the first at N = lcm(d, d') "
          "disables the second" % nnon, witness_bad, 0)
    # reducedness is needed: the unreduced 4/2 never disables 1/2
    bad = sum(1 for m in range(1, 200) if (2 * m // 2 * 4) % 2 != 0)
    check("(1) the unreduced rule 4/2 never disables 1/2 (N = 2m, m < 200)", bad, 0)
    # the exact statement in exponent form, all N with exponents <= 3 on the support
    small = [(a, d) for d in [2, 3, 4, 5, 6, 9, 10, 12, 15, 25] for a in [1, 2, 3, 5, 7, 9, 21]
             if gcd(a, d) == 1]
    bad = 0
    for f1, f2 in itertools.product(small, repeat=2):
        P = Program([f1, f2])
        ever = False
        for ex in itertools.product(range(4), repeat=P.m):
            if P.enabled(ex, 0) and P.enabled(ex, 1) and not P.enabled(P.fire(ex, 0), 1):
                ever = True
                break
        if ever != (gcd(f1[1], f2[1]) > 1):
            bad += 1
    check("(1) %d ordered pairs, every N with exponents <= 3: some N disables iff the "
          "denominators share a prime" % (len(small) ** 2), bad, 0)


# ---------------------------------------------------------------------------
# Part 2. Theorem 2
# ---------------------------------------------------------------------------

def part2():
    rng = Rng(20261224)
    # stabilising <=> u >= F(u)
    bad = cases = 0
    for _ in range(300):
        P = random_coprime_program(rng, rng.between(1, 3))
        x = tuple(rng.between(0, 4) for _ in P.S)
        for u in itertools.product(range(4), repeat=P.k):
            cases += 1
            if P.stabilising(x, u) != leq(P.F(x, u), u):
                bad += 1
    check("(2a) sample of %d triples (coprime program, x, u in {0..3}^k): u is stabilising "
          "iff u >= F(u)" % cases, bad, 0)

    errs = {key: 0 for key in ["unique", "below", "kleene", "mono", "fixed", "least",
                               "conway", "down", "loop", "noterm", "nokleene", "open"]}
    H = NH = small = 0
    for _ in range(500):
        P = random_coprime_program(rng, rng.choice([2, 3]))
        orders = list(itertools.permutations(range(P.k)))
        for _ in range(3):
            x = tuple(rng.between(0, 4) for _ in P.S)
            runs = [P.conway(x, order, cap=3000) for order in orders]
            kind = runs[0][0]
            if kind == "halt":
                H += 1
                c = runs[0][3]
                final = P.y(x, c)
                if any(r[0] != "halt" or r[1] != final or r[2] != sum(c) or r[3] != c
                       for r in runs):
                    errs["conway"] += 1
                kl, mono = P.kleene(x, cap=10 ** 4)
                errs["mono"] += not mono
                errs["kleene"] += kl != c
                errs["fixed"] += P.F(x, c) != c
                for t in range(P.m):
                    if x[t] > 0:
                        cp = P.kleene(x[:t] + (x[t] - 1,) + x[t + 1:], cap=10 ** 4)[0]
                        if cp is None or not leq(cp, c):
                            errs["down"] += 1
                            break
                if prod(ci + 3 for ci in c) <= 20000:
                    small += 1
                    seen, terms, complete = P.explore(x, cap=20000)
                    errs["unique"] += not (complete and terms == [c])
                    errs["below"] += not all(leq(w, c) for w in seen)
                    errs["least"] += any(P.stabilising(x, u) and not leq(c, u) for u in
                                         itertools.product(*[range(ci + 3) for ci in c]))
            elif kind == "loop":
                NH += 1
                errs["loop"] += any(r[0] != "loop" for r in runs)
                seen, terms, complete = P.explore(x, cap=1000)
                errs["noterm"] += complete or len(terms) > 0
                kl, mono = P.kleene(x, cap=150)
                errs["mono"] += not mono
                errs["nokleene"] += kl is not None
            else:
                errs["open"] += 1
    check("(2) sample of 500 coprime programs with 2 or 3 rules, 3 inputs each: every input is "
          "decided (%d halt, %d have an infinite run)" % (H, NH),
          (errs["open"], H >= 200, NH >= 200), (0, True, True))
    check("(2) %d halting inputs, all runs explored: there is exactly one terminal firing "
          "vector c" % small, errs["unique"], 0)
    check("(2c) %d halting inputs, all runs explored: every legal firing vector is <= c"
          % small, errs["below"], 0)
    check("(2) %d halting inputs: c is the least stabilising vector in the box prod [0, c_i+2]"
          % small, errs["least"], 0)
    check("(2) %d halting inputs: c = F(c)" % H, errs["fixed"], 0)
    check("(2) %d halting inputs: the iteration u <- F(u) from 0 becomes constant at c" % H,
          errs["kleene"], 0)
    check("(2) %d inputs: the iteration u <- F(u) from 0 is nondecreasing (150 steps where it "
          "does not become constant)" % (H + NH), errs["mono"], 0)
    check("(2.1) %d halting inputs: every priority order gives the same final state, "
          "step count and rule counts" % H, errs["conway"], 0)
    check("(5.4) %d halting inputs: lowering one exponent of x by 1 keeps halting, with "
          "firing vector <= c(x)" % H, errs["down"], 0)
    check("(2) %d inputs with an infinite run: no terminal vector among 1000 explored firing "
          "vectors" % NH, errs["noterm"], 0)
    check("(2.1) %d inputs with an infinite run: under every priority order the Conway run "
          "reaches a state that dominates an earlier one, so it can be repeated forever" % NH,
          errs["loop"], 0)
    check("(2) %d inputs with an infinite run: the iteration u <- F(u) is not constant "
          "within 150 steps" % NH, errs["nokleene"], 0)

    # the hypothesis matters: two rules with the same denominator
    P = Program([(5, 2), (3, 2), (2, 3)])
    x = P.vec(2)
    seen, terms, complete = P.explore(x, cap=200)
    finals = sorted({P.num(P.y(x, w)) for w in terms})
    loop = P.conway(x, [1, 0, 2], cap=50)[0]
    check("(2) [5/2, 3/2, 2/3] from 2: a run halts at 5, and the order 3/2, 5/2, 2/3 runs "
          "forever", (finals, loop), ([5], "loop"))
    # coprimality is not necessary for the conclusion of Corollary 1
    P = Program([(3, 2), (2, 3), (3, 4)])
    bad = 0
    for a in range(7):
        for b in range(7):
            x = (a, b)
            # e2 + e3 never increases, so the reachable set is finite and BFS decides
            reach = {x}
            todo = [x]
            dead = []
            while todo:
                s = todo.pop()
                en = [i for i in range(3) if P.enabled(s, i)]
                if not en:
                    dead.append(s)
                for i in en:
                    t = P.fire(s, i)
                    if t not in reach:
                        reach.add(t)
                        todo.append(t)
            expect = [(0, 0)] if a + b == 0 else []
            if dead != expect:
                bad += 1
    check("(2) [3/2, 2/3, 3/4], all 2^a 3^b with a, b <= 6: no run halts unless a = b = 0",
          bad, 0)
    # random schedule dependence
    rng = Rng(7)
    dep_c = dep_g = 0
    ncop = 0
    for _ in range(300):
        fr = []
        for _ in range(3):
            while True:
                d = rng.choice([2, 3, 4, 5, 6, 9, 10, 15, 25, 7])
                a = rng.choice([1, 2, 3, 5, 7, 11, 9, 4, 25, 21])
                if gcd(a, d) == 1:
                    break
            fr.append((a, d))
        P = Program(fr)
        x = tuple([3] * P.m)
        terms = P.explore(x, cap=3000)[1]
        dep = len(terms) > 1 or (len(terms) == 1 and any(
            P.conway(x, order, cap=300)[0] == "loop"
            for order in itertools.permutations(range(3))))
        if P.coprime():
            ncop += 1
            dep_c += dep
        else:
            dep_g += dep
    check("(2) sample of 300 programs with 3 rules from N = (product of its primes)^3: two "
          "halting runs with different rule counts, or a halting and an infinite run, are found "
          "for none of the %d with coprime denominators and for %d of the other %d"
          % (ncop, dep_g, 300 - ncop), (dep_c, ncop >= 30, dep_g >= 100), (0, True, True))


# ---------------------------------------------------------------------------
# Part 3. Theorem 3 and the program of the book
# ---------------------------------------------------------------------------

def chain(b, k):
    ps = PRIMES[:k + 1]
    return Program([(ps[i + 1], ps[i] ** b) for i in range(k)]), ps


def part3():
    for b in [2, 3, 4]:
        for k in [1, 2, 3, 4]:
            P, ps = chain(b, k)
            bad_all = bad_ord = 0
            for n in range(41):
                x = P.vec(ps[0] ** n)
                seen, terms, complete = P.explore(x, cap=10 ** 6)
                counts = tuple(n // b ** (i + 1) for i in range(k))
                steps = sum(n // b ** i for i in range(1, k + 1))
                final = ps[k] ** (n // b ** k) * prod(ps[i] ** ((n // b ** i) % b)
                                                      for i in range(k))
                if not (complete and terms == [counts] and sum(counts) == steps
                        and P.num(P.y(x, counts)) == final):
                    bad_all += 1
                for order in itertools.permutations(range(k)):
                    r = P.conway(x, order, cap=10 ** 5)
                    if r[0] != "halt" or P.num(r[1]) != final or r[2] != steps or r[3] != counts:
                        bad_ord += 1
            check("(3) b = %d, k = %d, n <= 40: every run from p_0^n halts after T(n) steps "
                  "with the stated counts and end state" % (b, k), bad_all, 0)
            check("(3) b = %d, k = %d, n <= 40: all %d priority orders agree with the formula"
                  % (b, k, len(list(itertools.permutations(range(k))))), bad_ord, 0)
    for b in range(2, 6):
        bad_cf = bad_leg = 0
        for k in range(1, 6):
            for n in range(2001):
                T = sum(n // b ** i for i in range(1, k + 1))
                if (b - 1) * T != n - n // b ** k - sb(n % b ** k, b):
                    bad_cf += 1
                if ((b - 1) * T == n - sb(n, b)) != (n < b ** (k + 1)):
                    bad_leg += 1
        check("(3) b = %d, k <= 5, n <= 2000: (b-1) T(n) = n - floor(n/b^k) - s_b(n mod b^k)"
              % b, bad_cf, 0)
        check("(3) b = %d, k <= 5, n <= 2000: T(n) = (n - s_b(n))/(b-1) iff n < b^(k+1)" % b,
              bad_leg, 0)
    bad = 0
    for b in [2, 3, 4]:
        for k in range(1, 6):
            P, ps = chain(b, k)
            yv = [0 if q == ps[k] else 1 for q in P.S]
            if not all(sum(yv[t] * P.mu[i][t] for t in range(P.m)) <= -1 for i in range(k)):
                bad += 1
    check("(3) b <= 4, k <= 5: y = 1 on p_0..p_{k-1}, 0 on p_k is a ranking vector", bad, 0)

    # the book: [11/49, 7/25, 5/9, 3/4] from 2^17
    fr = [(11, 49), (7, 25), (5, 9), (3, 4)]
    N = 2 ** 17
    seq = [N]
    gates = [None]
    while True:
        for a, d in fr:
            if N % d == 0:
                N = N // d * a
                seq.append(N)
                gates.append("%d/%d" % (a, d))
                break
        else:
            break
    check("(3) book: the ordered run of [11/49, 7/25, 5/9, 3/4] from 2^17 has 16 states and "
          "ends at 22", (len(seq), seq[-1]), (16, 22))
    check("(3) book: 15 steps = 8 + 4 + 2 + 1 = 17 - s_2(17), since 17 = 10001 in base 2 and "
          "17 < 2^5", (len(seq) - 1, 8 + 4 + 2 + 1, 17 - sb(17, 2), digits(17, 2), 17 < 2 ** 5),
          (15, 15, 15, [1, 0, 0, 0, 1], True))
    printed = {1: (131072, None), 2: (98304, "3/4"), 3: (73728, "3/4"), 4: (40960, "5/9"),
               7: (12800, "5/9"), 8: (3584, "7/25"), 12: (840, "3/4"), 13: (630, "3/4"),
               14: (350, "5/9"), 15: (98, "7/25"), 16: (22, "11/49")}
    for m, (val, gate) in sorted(printed.items()):
        how = "reached by the gate " + gate if gate else "the start"
        check("(3) book: milestone M%d is N = %d, %s" % (m, val, how),
              (seq[m - 1], gates[m - 1]), (val, gate))
    book = Program(fr)
    exps = {4: (13, 0, 1, 0, 0), 7: (9, 0, 2, 0, 0), 8: (9, 0, 0, 1, 0), 12: (3, 1, 1, 1, 0),
            16: (1, 0, 0, 0, 1)}
    check("(3) book: exponent vectors (v_2, v_3, v_5, v_7, v_11) at M4, M7, M8, M12, M16",
          {m: book.vec(seq[m - 1]) for m in exps}, exps)
    outs = set()
    paths = set()
    for perm in itertools.permutations(range(4)):
        r = book.conway(book.vec(2 ** 17), perm, cap=100)
        outs.add((book.num(r[1]), r[2], r[3]) if r[0] == "halt" else r)
        # record the state sequence
        x = book.vec(2 ** 17)
        path = [x]
        while True:
            for i in perm:
                if book.enabled(x, i):
                    x = book.fire(x, i)
                    path.append(x)
                    break
            else:
                break
        paths.add(tuple(path))
    check("(3) book: all 24 priority orders stop at 22 after 15 steps, firing 11/49, 7/25, "
          "5/9, 3/4 exactly 1, 2, 4, 8 times", outs, {(22, 15, (1, 2, 4, 8))})
    same = [m + 1 for m in range(16) if len({path[m] for path in paths}) == 1]
    check("(3) book: the 24 orders give 4 different sequences of states; the milestones with the "
          "same value in all of them are M1, M2, M3, M14, M15, M16",
          (len(paths), same), (4, [1, 2, 3, 14, 15, 16]))
    check("(3) book: the four denominators 49, 25, 9, 4 are pairwise coprime", book.coprime(),
          True)
    N = 2 ** 17
    rev = [N]
    while any(N % d == 0 for _, d in fr):
        a, d = next((a, d) for a, d in reversed(fr) if N % d == 0)
        N = N // d * a
        rev.append(N)
    check("(3) book: the reversed order starts with eight steps of 3/4 to 2 * 3^8 = 13122, a "
          "value the printed order never takes", (rev[8], 13122 in seq, rev[-1]),
          (2 * 3 ** 8, False, 22))

    def total(a, d, N):
        return N // d * a if N % d == 0 else N
    check("(3) book: 3/4 and 5/9 do not commute as total maps (N = 12 gives 9 and 5)",
          (total(3, 4, total(5, 9, 12)), total(5, 9, total(3, 4, 12))), (9, 5))
    # contrast: Conway's multiplier of section 38.14, whose denominators are not coprime
    mult = Program([(455, 33), (11, 13), (1, 11), (3, 7), (11, 2), (1, 3)])
    tally = {}
    for perm in itertools.permutations(range(6)):
        N, steps = 36, 0
        while steps < 2000:
            f = next((mult.fracs[i] for i in perm if N % mult.fracs[i][1] == 0), None)
            if f is None:
                break
            N = N // f[1] * f[0]
            steps += 1
        key = (N, steps) if steps < 2000 else "no halt within 2000 steps"
        tally[key] = tally.get(key, 0) + 1
    check("(3) book, contrast: [455/33, 11/13, 1/11, 3/7, 11/2, 1/3] is not coprime; from 36 "
          "only 3 of its 720 orders halt at 625 after 18 steps", (mult.coprime(), tally),
          (False, {(625, 18): 3, (25, 12): 70, (1, 6): 570, "no halt within 2000 steps": 77}))


# ---------------------------------------------------------------------------
# Part 4. Theorem 4
# ---------------------------------------------------------------------------

def det(A):
    A = [[Fraction(v) for v in row] for row in A]
    n = len(A)
    d = Fraction(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if A[r][c] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != c:
            A[c], A[piv] = A[piv], A[c]
            d = -d
        d *= A[c][c]
        for r in range(c + 1, n):
            f = A[r][c] / A[c][c]
            if f:
                for cc in range(c, n):
                    A[r][cc] -= f * A[c][cc]
    return d


def solve(A, b):
    """unique solution of the square system A y = b, or None."""
    n = len(A)
    M = [[Fraction(v) for v in A[r]] + [Fraction(b[r])] for r in range(n)]
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] != 0), None)
        if piv is None:
            return None
        M[c], M[piv] = M[piv], M[c]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c] / M[c][c]
                for cc in range(c, n + 1):
                    M[r][cc] -= f * M[c][cc]
    return [M[r][n] / M[r][r] for r in range(n)]


def integer_scale(v):
    L = 1
    for z in v:
        L = L * z.denominator // gcd(L, z.denominator)
    w = [int(z * L) for z in v]
    g = 0
    for z in w:
        g = gcd(g, abs(z))
    return tuple(z // g for z in w) if g else tuple(w)


def pump(P):
    """exact: an integer v >= 0, v != 0 with M v >= 0, or None (extreme rays)."""
    k = P.k
    rows = [tuple(1 if j == i else 0 for j in range(k)) for i in range(k)]
    rows += [tuple(P.mu[i][t] for i in range(k)) for t in range(P.m)]

    def ok(v):
        return any(v) and all(sum(r[j] * v[j] for j in range(k)) >= 0 for r in rows)

    if k == 1:
        return (1,) if ok((1,)) else None
    for sub in itertools.combinations(rows, k - 1):
        ker = [(-1) ** j * det([[r[c] for c in range(k) if c != j] for r in sub])
               for j in range(k)]
        if not any(ker):
            continue
        kv = integer_scale(ker)
        for sgn in (1, -1):
            v = tuple(sgn * z for z in kv)
            if ok(v):
                return v
    return None


def ranking(P):
    """exact: an integer y >= 0 with y . mu_i <= -1 for all i, or None (vertices)."""
    m, k = P.m, P.k
    cons = [("pos", t) for t in range(m)] + [("rule", i) for i in range(k)]
    for sub in itertools.combinations(cons, m):
        A, b = [], []
        for kind, idx in sub:
            if kind == "pos":
                A.append([1 if t == idx else 0 for t in range(m)])
                b.append(0)
            else:
                A.append(list(P.mu[idx]))
                b.append(-1)
        sol = solve(A, b)
        if sol is None:
            continue
        if all(z >= 0 for z in sol) and all(sum(sol[t] * P.mu[i][t] for t in range(m)) <= -1
                                           for i in range(k)):
            L = 1
            for z in sol:
                L = L * z.denominator // gcd(L, z.denominator)
            return tuple(int(z * L) for z in sol)
    return None


def pump_replay(P, v, reps=3):
    x0 = tuple(sum(v[i] * P.delta[i][t] for i in range(P.k)) for t in range(P.m))
    st = x0
    for _ in range(reps):
        for i in range(P.k):
            for _ in range(v[i]):
                if not P.enabled(st, i):
                    return False
                st = P.fire(st, i)
        if not leq(x0, st):
            return False
    return True


def longest(P, x, memo, active):
    """longest run from x by memoised search; None signals a cycle."""
    if x in memo:
        return memo[x]
    if x in active:
        return None
    active.add(x)
    best = 0
    for i in range(P.k):
        if P.enabled(x, i):
            r = longest(P, P.fire(x, i), memo, active)
            if r is None:
                return None
            best = max(best, 1 + r)
    active.discard(x)
    memo[x] = best
    return best


def charpoly(B):
    """coefficients c_0..c_n of det(lambda I - B) (Faddeev-LeVerrier), c_n = 1."""
    n = len(B)
    B = [[Fraction(v) for v in row] for row in B]
    c = [Fraction(0)] * (n + 1)
    c[n] = Fraction(1)
    Mk = [[Fraction(0)] * n for _ in range(n)]
    for kk in range(1, n + 1):
        Mk = [[sum(B[i][t] * Mk[t][j] for t in range(n)) + (c[n - kk + 1] if i == j else 0)
               for j in range(n)] for i in range(n)]
        AM = [[sum(B[i][t] * Mk[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
        c[n - kk] = -sum(AM[i][i] for i in range(n)) / kk
    return c


def peval(p, z):
    return sum(co * z ** i for i, co in enumerate(p))


def prem(a, b):
    a = list(a)
    while len(a) >= len(b) and any(a):
        if a[-1] == 0:
            a.pop()
            continue
        f = a[-1] / b[-1]
        sh = len(a) - len(b)
        for i, co in enumerate(b):
            a[sh + i] -= f * co
        a.pop()
    while a and a[-1] == 0:
        a.pop()
    return a


def rho_at_least_one(B):
    """exact decision of rho(B) >= 1 for a nonnegative rational matrix B."""
    n = len(B)
    p = charpoly(B)
    if peval(p, Fraction(1)) == 0:
        return True
    R = Fraction(1) + max(sum(Fraction(v) for v in row) for row in B)
    seq = [p, [i * p[i] for i in range(1, len(p))]]
    while True:
        r = prem(seq[-2], seq[-1])
        if not r:
            break
        seq.append([-co for co in r])

    def changes(z):
        vals = [peval(q, z) for q in seq]
        vals = [v for v in vals if v != 0]
        return sum(1 for a, b in zip(vals, vals[1:]) if (a > 0) != (b > 0))
    return changes(Fraction(1)) - changes(R) > 0


def part4():
    rng = Rng(4242)
    primes = [2, 3, 5, 7]
    errs = dict(both=0, neither=0, replay=0, rankrun=0)
    npump = nrank = 0
    for _ in range(600):
        k = rng.between(1, 4)
        fr = []
        for _ in range(k):
            while True:
                d = 1
                for q in primes:
                    if rng.below(10) < 4:
                        d *= q ** rng.between(1, 2)
                if d > 1:
                    break
            a = 1
            for q in primes:
                if d % q and rng.below(100) < 60:
                    a *= q ** rng.between(1, 4)
            fr.append((a, d))
        P = Program(fr)
        v = pump(P)
        yv = ranking(P)
        if v is not None and yv is not None:
            errs["both"] += 1
        if v is None and yv is None:
            errs["neither"] += 1
        if v is not None:
            npump += 1
            if not pump_replay(P, v):
                errs["replay"] += 1
        if yv is not None:
            nrank += 1
            memo = {}
            for x in itertools.product(range(3), repeat=P.m):
                L = longest(P, x, memo, set())
                if L is None or L > sum(a * b for a, b in zip(yv, x)):
                    errs["rankrun"] += 1
                    break
    check("(4) sample of 600 programs with 1 to 4 rules over 2, 3, 5, 7 (denominators not "
          "necessarily coprime): each has exactly one of a pumping vector (%d programs) and a "
          "ranking vector (%d programs)" % (npump, nrank),
          (errs["both"], errs["neither"], npump >= 50, nrank >= 50), (0, 0, True, True))
    check("(4) %d pumping vectors w: the block 'rule i w_i times' can be fired three times in a "
          "row from prod d_i^w_i and never lowers a coordinate" % npump, errs["replay"], 0)
    check("(4) %d ranking vectors y: from every exponent vector in {0,1,2}^S all runs are "
          "finite and no run is longer than sum y_q x_q" % nrank, errs["rankrun"], 0)

    # (iv) under coprimality, the Conway run from N_v diverges for every order
    rng = Rng(99)
    bad = cnt = 0
    for _ in range(300):
        P = random_coprime_program(rng, rng.choice([2, 3]))
        v = pump(P)
        if v is None:
            continue
        cnt += 1
        x0 = tuple(sum(v[i] * P.delta[i][t] for i in range(P.k)) for t in range(P.m))
        for order in itertools.permutations(range(P.k)):
            if P.conway(x0, order, cap=600)[0] != "loop":
                bad += 1
    check("(4iv) sample: %d coprime programs with a pumping vector w: from prod d_i^w_i the "
          "Conway run reaches a state that dominates an earlier one under every priority order"
          % cnt, bad, 0)

    # (v) powers of distinct primes: pump <=> rho(B) >= 1, and the M-matrix minors
    rng = Rng(31337)
    bad_rho = bad_min = 0
    nprog = 0
    for _ in range(400):
        k = rng.between(1, 4)
        qs = PRIMES[:k]
        es = [rng.between(1, 3) for _ in range(k)]
        fr = []
        for i in range(k):
            a = 1
            for j in range(k):
                if j != i:
                    a *= qs[j] ** rng.choice([0, 0, 1, 2, 3])
            if rng.below(4) == 0:
                a *= PRIMES[k] ** rng.between(1, 2)
            fr.append((a, qs[i] ** es[i]))
        P = Program(fr)
        nprog += 1
        B = [[Fraction(factor(fr[j][0]).get(qs[i], 0), es[i]) for j in range(k)]
             for i in range(k)]
        has_pump = pump(P) is not None
        if rho_at_least_one(B) != has_pump:
            bad_rho += 1
        DA = [[(es[i] if i == j else 0) - factor(fr[j][0]).get(qs[i], 0) for j in range(k)]
              for i in range(k)]
        minors = all(det([row[:r] for row in DA[:r]]) > 0 for r in range(1, k + 1))
        if minors == has_pump:
            bad_min += 1
    check("(4v) sample of %d programs whose denominators are powers of distinct primes: a "
          "pumping vector exists iff rho(B) >= 1 (Sturm test)" % nprog, bad_rho, 0)
    check("(4v) same programs: rho(B) < 1 iff all leading principal minors of D - A are "
          "positive (cited M-matrix test)", bad_min, 0)

    # without distinct primes the spectral test fails
    P = Program([(3, 4), (15, 4), (2, 3)])
    y2 = (2, 3, 0)
    check("(4v) [3/4, 15/4, 2/3]: y = (2, 3, 0) on (2, 3, 5) gives y^T M = (-1, -1, -1)",
          tuple(sum(y2[t] * P.mu[i][t] for t in range(P.m)) for i in range(P.k)),
          (-1, -1, -1))
    B = [[0, 0, Fraction(1, 2)], [0, 0, Fraction(1, 2)], [1, 1, 0]]
    check("(4v) [3/4, 15/4, 2/3]: det(lambda I - B) = lambda^3 - lambda, so rho(B) = 1",
          (charpoly(B), rho_at_least_one(B)), ([0, -1, 0, 1], True))
    bad = 0
    for a, b, c in itertools.product(range(8), range(8), range(2)):
        L = longest(P, (a, b, c), {}, set())
        if L is None or L > 2 * a + 3 * b:
            bad += 1
    check("(4v) [3/4, 15/4, 2/3]: from every 2^a 3^b 5^c, a, b <= 7, c <= 1, all runs halt "
          "within 2a + 3b steps", bad, 0)
    P = Program([(27, 25), (147, 5), (10, 9), (6, 5)])
    y4 = (0, 3, 5, 0)
    B = [[0, 0, Fraction(1, 2), 0], [0, 0, 1, 0], [Fraction(3, 2), Fraction(1, 2), 0,
                                                    Fraction(1, 2)], [0, 0, 1, 0]]
    check("(4v) [27/25, 147/5, 10/9, 6/5]: y = (0, 3, 5, 0) is a ranking vector and "
          "rho(B) >= 1", (max(sum(y4[t] * P.mu[i][t] for t in range(P.m))
                              for i in range(P.k)) <= -1, rho_at_least_one(B), pump(P)),
          (True, True, None))
    # (iv) fails without coprimality
    P = Program([(1, 2), (3, 2), (2, 3)])
    halts = all(P.conway((a, b), [0, 1, 2], cap=1000)[0] == "halt"
                for a in range(12) for b in range(12))
    check("(4iv) [1/2, 3/2, 2/3]: Conway's order halts from every 2^a 3^b (a, b < 12), while "
          "w = (0, 1, 1) is a pumping vector", (halts, pump(P)), (True, (0, 1, 1)))


# ---------------------------------------------------------------------------
# Part 5. Theorem 5
# ---------------------------------------------------------------------------

def part5():
    rng = Rng(555)
    bad_sys = bad_bound = bad_none = undecided = 0
    nh = nn = 0
    worst = Fraction(0)
    for _ in range(300):
        P = random_coprime_program(rng, rng.choice([2, 3]))
        for _ in range(2):
            x = tuple(rng.between(0, 4) for _ in P.S)
            seen, terms, complete = P.explore(x, cap=4000)
            a = max([xq + 1 for xq in x] + [v for row in P.alpha for v in row]
                    + [v for row in P.delta for v in row])
            k = P.k

            def system(u):
                return any(all(P.delta[i][sig[i]] * u[i]
                               - sum(P.alpha[j][sig[i]] * u[j] for j in range(k) if j != i)
                               >= x[sig[i]] - P.delta[i][sig[i]] + 1 for i in range(k))
                           for sig in itertools.product(*P.Q))
            if complete and len(terms) == 1:
                nh += 1
                c = terms[0]
                if not system(c):
                    bad_sys += 1
                bound = 2 * k * (k * a) ** (2 * k + 1)
                if max(c) > bound:
                    bad_bound += 1
                worst = max(worst, Fraction(max(c), bound))
            elif not terms and P.conway(x, range(k), cap=3000)[0] == "loop":
                nn += 1
                if any(system(u) for u in itertools.product(range(8), repeat=k)):
                    bad_none += 1
            else:
                undecided += 1
    check("(5.1) sample: %d halting inputs, the firing vector c solves the inequality system "
          "for some choice sigma(i) in Q_i (no input of the sample is left undecided)" % nh,
          (bad_sys, undecided), (0, 0))
    check("(5.1) sample: %d inputs with an infinite run, no u in {0..7}^k solves the system "
          "for any sigma" % nn, bad_none, 0)
    check("(5.2) sample: %d halting inputs, every entry of c is at most 2k(kh)^(2k+1) "
          "(largest ratio below 1/1000)" % nh, (bad_bound, worst < Fraction(1, 1000)),
          (0, True))


def selection_program(P, sig):
    """rule i keeps only the prime sig[i] in its denominator."""
    delta = [tuple(P.delta[i][t] if t == sig[i] else 0 for t in range(P.m)) for i in range(P.k)]
    return with_vectors(P.alpha, delta, P.S)


def halts(P, x):
    r = P.conway(x, range(P.k), cap=20000)
    assert r[0] != "cap"
    return r[0] == "halt"


def lifts(P, sig, omega):
    """exact: is there w >= 0 with A_sigma w >= 1 on the rules i with sig[i] in omega, >= 0 on
    the others?  The polyhedron lies in the positive orthant, so it is nonempty iff it has a
    vertex, and all vertices are enumerated."""
    k = P.k
    rows = [([1 if j == i else 0 for j in range(k)], 0) for i in range(k)]
    for i in range(k):
        t = sig[i]
        rows.append(([P.delta[i][t] if j == i else -P.alpha[j][t] for j in range(k)],
                     1 if t in omega else 0))
    for sub in itertools.combinations(rows, k):
        w = solve([r for r, _ in sub], [b for _, b in sub])
        if w is not None and all(sum(c * z for c, z in zip(r, w)) >= b for r, b in rows):
            return True
    return False


def all_halt_below(P, v):
    """does every x <= v halt?  v has entries in N or None (no bound)."""
    omega = {t for t in range(P.m) if v[t] is None}
    v0 = tuple(0 if t in omega else v[t] for t in range(P.m))
    return any(lifts(P, sig, omega) and halts(selection_program(P, sig), v0)
               for sig in itertools.product(*P.Q))


def minimal_nonhalting(P):
    """the finite set of minimal non-halting exponent vectors, by the procedure of the note."""
    F = []
    ideals = {(None,) * P.m}
    while True:
        v = next((v for v in sorted(ideals, key=repr) if not all_halt_below(P, v)), None)
        if v is None:
            return F
        t = 0
        while halts(P, tuple(t if e is None else e for e in v)):
            t += 1
        x = [t if e is None else e for e in v]
        for q in range(P.m):
            while x[q] > 0:
                x[q] -= 1
                if halts(P, tuple(x)):
                    x[q] += 1
                    break
        F.append(tuple(x))
        new = set()
        for v in ideals:
            if all(e is None or f <= e for f, e in zip(x, v)):
                for q in range(P.m):
                    if x[q] > 0:
                        new.add(v[:q] + (x[q] - 1,) + v[q + 1:])
            else:
                new.add(v)
        ideals = new


def part5_basis():
    rng = Rng(808)
    bad_sel = bad_box = bad_min = 0
    n = inputs = 0
    sizes = {}
    while n < 200:
        P = random_coprime_program(rng, rng.choice([2, 2, 3]), top=2)
        if P.m > 4:
            continue
        n += 1
        F = minimal_nonhalting(P)
        sizes[len(F)] = sizes.get(len(F), 0) + 1
        for x in itertools.product(range(5), repeat=P.m):
            inputs += 1
            h = halts(P, x)
            if h == any(leq(f, x) for f in F):
                bad_box += 1
            if sum(x) % 3 == 0 and h != any(halts(selection_program(P, sig), x)
                                            for sig in itertools.product(*P.Q)):
                bad_sel += 1
        for f in F:
            if halts(P, f) or any(f[q] and not halts(P, f[:q] + (f[q] - 1,) + f[q + 1:])
                                  for q in range(P.m)):
                bad_min += 1
    check("(5.1) sample of %d coprime programs with at most 4 primes, inputs with exponents "
          "<= 4: P halts iff P_sigma halts for some selection sigma" % n, bad_sel, 0)
    check("(5.5) the same %d programs: the computed set E consists of minimal non-halting vectors "
          "(sizes 0 to %d, %d programs with E nonempty)"
          % (n, max(sizes), n - sizes.get(0, 0)), (bad_min, n - sizes.get(0, 0) >= 25), (0, True))
    check("(5.5) the same %d programs, all %d inputs with exponents <= 4: x does not halt iff "
          "x >= f for some f in E" % (n, inputs), bad_box, 0)
    P = Program([(3 ** 4, 2 ** 4), (2 ** 3, 3 ** 3)])
    check("(5.5) [81/16, 8/27]: the minimal non-halting inputs are the 2^a 3^b with a + b = 6",
          sorted(minimal_nonhalting(P)), [(a, 6 - a) for a in range(7)])
    P = Program([(3 ** 4, 2 ** 4), (2 ** 6, 3 ** 6)])
    check("(5.5) [81/16, 64/729]: the minimal non-halting inputs are the 2^a 3^b with a + b = 8 "
          "and a even", sorted(minimal_nonhalting(P)), [(a, 8 - a) for a in range(0, 9, 2)])


# ---------------------------------------------------------------------------
# Part 6. Theorem 6: residue classes as ring programs, formulas as residue classes
# ---------------------------------------------------------------------------

def ring_program(I, W):
    """the ring program of the note for residue classes I = [(r_i, b_i)]: primes p_i, p'_i are
    pu[i], pv[i]; rules A_0, B_0, A_1, B_1, ...; returns program, start, primes, rbar."""
    m = len(I)
    pu = [PRIMES[2 * i] for i in range(m)]
    pv = [PRIMES[2 * i + 1] for i in range(m)]
    fr = []
    for i in range(m):
        b = I[i][1]
        fr.append((pv[i] ** b, pu[i] ** b))              # A_i
        fr.append((pu[(i + 1) % m] ** W, pv[i] ** W))    # B_i
    P = Program(fr)
    rbar = [(-r) % b for r, b in I]
    start = {}
    for i in range(m):
        start[pu[i]] = rbar[i]
        start[pv[i]] = W - rbar[i]
    x = tuple(start[q] for q in P.S)
    return P, x, pu, pv, rbar


def covers(I):
    B = 1
    for r, b in I:
        B = B * b // gcd(B, b)
    return all(any(z % b == r for r, b in I) for z in range(B))


def reachable(P, x):
    reach = {x}
    todo = [x]
    dead = []
    while todo:
        s = todo.pop()
        en = [i for i in range(P.k) if P.enabled(s, i)]
        if not en:
            dead.append(s)
        for i in en:
            t = P.fire(s, i)
            if t not in reach:
                reach.add(t)
                todo.append(t)
    return reach, dead


def part6():
    W = 5
    pairs = [(r, b) for b in range(1, 5) for r in range(b)]
    bad_halt = bad_dead = bad_parikh = bad_cons = 0
    n = 0
    for m in [1, 2, 3]:
        for I in itertools.product(pairs, repeat=m):
            n += 1
            P, x, pu, pv, rbar = ring_program(I, W)
            if not P.coprime():
                bad_cons += 1
            reach, dead = reachable(P, x)
            if any(sum(s) != sum(x) for s in reach):
                bad_cons += 1
            cov = covers(I)
            if (len(dead) > 0) == cov:
                bad_halt += 1
                continue
            if cov:
                continue
            zs = next(z for z in itertools.count() if not any((W * z) % b == r for r, b in I))
            D = {}
            for i in range(m):
                D[pu[i]] = (rbar[i] + W * zs) % I[i][1]
                D[pv[i]] = W - D[pu[i]]
            Dx = tuple(D[q] for q in P.S)
            if dead != [Dx]:
                bad_dead += 1
            r = P.conway(x, range(P.k), cap=10 ** 5)
            Y = []
            for i in range(m):
                Y += [(rbar[i] + W * zs) // I[i][1], zs]
            if r[0] != "halt" or r[1] != Dx or list(r[3]) != Y:
                bad_parikh += 1
    check("(6) all %d covering instances with m <= 3 classes, moduli <= 4, W = 5: the ring "
          "program has pairwise coprime denominators and keeps its total exponent" % n,
          bad_cons, 0)
    check("(6) the same %d instances: some run of the ring program halts iff the residue "
          "classes do not cover Z (full search of the finite reachable set)" % n, bad_halt, 0)
    check("(6) instances that do not cover Z: the only reachable halting state is N_0 changed by "
          "Y_{z*}, z* the least z with W z uncovered", bad_dead, 0)
    check("(6) instances that do not cover Z: the ordered run fires B_i z* times and A_i "
          "floor((rbar_i + W z*)/b_i) times", bad_parikh, 0)
    Ip = [(0, 2), (1, 4), (3, 4)]
    Im = [(0, 2), (1, 4), (2, 4)]
    P, x, pu, pv, rbar = ring_program(Ip, 5)
    reach, dead = reachable(P, x)
    check("(6) example: for 0 mod 2, 1 mod 4, 3 mod 4 and W = 5 no reachable state is halting",
          dead, [])
    P, x, pu, pv, rbar = ring_program(Im, 5)
    reach, dead = reachable(P, x)
    order = list(P.S)
    want = {pu[0]: 1, pv[0]: 4, pu[1]: 2, pv[1]: 3, pu[2]: 1, pv[2]: 4}
    check("(6) example: for 0 mod 2, 1 mod 4, 2 mod 4 and W = 5 there are 93 reachable states, "
          "and the exponents (1, 4, 2, 3, 1, 4) of p0, p0', p1, p1', p2, p2' are the only "
          "halting one",
          (len(reach), dead), (93, [tuple(want[q] for q in order)]))
    r = P.conway(x, range(P.k), cap=1000)
    check("(6) example: A0, B0, A1, B1, A2, B2 fire 7, 3, 4, 3, 4, 3 times, 24 steps in all",
          (r[0], r[1], r[2], r[3]),
          ("halt", tuple(want[q] for q in order), 24, (7, 3, 4, 3, 4, 3)))


def falsified_class(clause):
    """clause: dict variable index -> sign (True for positive).  Its falsifying assignments are
    one residue class modulo the product of the primes of its variables."""
    b = prod(PRIMES[j] for j in clause)
    r = next(z for z in range(b) if all(z % PRIMES[j] == (0 if sign else 1)
                                        for j, sign in clause.items()))
    return (r, b)


def covering_instance(nvars, clauses):
    I = [(rho, PRIMES[j]) for j in range(nvars) for rho in range(2, PRIMES[j])]
    return I + [falsified_class(c) for c in clauses]


def part6_sat():
    nv = 3
    clauses = []
    for signs in itertools.product([None, True, False], repeat=nv):
        c = {j: sg for j, sg in enumerate(signs) if sg is not None}
        if c:
            clauses.append(c)

    def satisfiable(cs):
        return any(all(any(bits[j] == sg for j, sg in c.items()) for c in cs)
                   for bits in itertools.product([False, True], repeat=nv))
    bad = n = unsat = 0
    for size in [1, 2, 3, 4]:
        for cs in itertools.combinations(clauses, size):
            n += 1
            sat = satisfiable(cs)
            unsat += not sat
            if covers(covering_instance(nv, cs)) == sat:
                bad += 1
    check("(6) all %d sets of 1 to 4 clauses in 3 variables: satisfiable iff the classes modulo "
          "2, 3, 5 and their products do not cover Z (%d unsatisfiable)" % (n, unsat), bad, 0)
    bad = n = 0
    full = [c for c in clauses if len(c) == 3]
    tests = [[c] for c in clauses] + [full, full[1:], full[:-1]]
    tests += [[clauses[0], clauses[1]], [clauses[0], clauses[1], clauses[2]]]
    tests += [[{0: True}, {0: False, 1: True}, {1: False, 2: True}, {2: False}],
              [{0: True}, {0: False, 1: True}, {1: False, 2: True}, {2: True}]]
    unsat = 0
    for cs in tests:
        n += 1
        I = covering_instance(nv, cs)
        W = next(w for w in itertools.count(max(b for r, b in I) + 1)
                 if all(w % q for q in range(2, w)))
        P, x, pu, pv, rbar = ring_program(I, W)
        # the total exponent is constant, so a run is finite or repeats a state
        order = range(P.k)
        seen = {x}
        while True:
            i = next((i for i in order if P.enabled(x, i)), None)
            if i is None:
                halted = True
                break
            x = P.fire(x, i)
            if x in seen:
                halted = False
                break
            seen.add(x)
        sat = satisfiable(cs)
        unsat += not sat
        if halted != sat or not P.coprime():
            bad += 1
    check("(6) %d formulas in 3 variables run through both reductions: the ring program halts iff "
          "the formula is satisfiable (%d unsatisfiable)" % (n, unsat), (bad, unsat >= 3),
          (0, True))


if __name__ == "__main__":
    part0()
    part1()
    part2()
    part3()
    part4()
    part5()
    part5_basis()
    part6()
    part6_sat()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)
