#!/usr/bin/env python3
"""Finite checks for finite sets closed under complement s -> 1-s and doubling
s -> 4s(1-s), and under the other step maps S_n.

All arithmetic is exact: integers, Fractions, residues, and pairs of Fractions
for quadratic fields.  Nothing is random.  The closed sets are found by going
through all candidate subsets and are then compared with the stated lists.  The
statements and the proofs are in complement-doubling-closed-sets.md.

Run: python3 experiments/quantum-geometry/ch39-structure-theorems/complement-doubling-closed-sets.py
"""
import sys
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt

CHECKS = 0
FAILURES = 0


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


class Bad(list):
    """Collects the first few exceptions to a statement; [] means none."""

    def test(self, ok, case):
        if not ok and len(self) < 3:
            self.append(case)


Q0, Q1, Q2, Q3, Q4 = F(0), F(1, 4), F(1, 2), F(3, 4), F(1)
FIVE = (Q0, Q1, Q2, Q3, Q4)
A = frozenset({Q0, Q4})
TRIPLE = frozenset({Q0, Q2, Q4})
QUARTERS = frozenset({Q1, Q3})
OTHER = frozenset({Q1, Q2, Q3})


def step(n, s):
    """S_n(s) from the recursion S_0=0, S_1=s, S_{k+1}=2(1-2s)S_k-S_{k-1}+2s."""
    a, b = 0 * s, s
    for _ in range(n):
        a, b = b, 2 * (1 - 2 * s) * b - a + 2 * s
    return a


def cheb(n, x):
    """C_n(x) from the recursion C_0=2, C_1=x, C_{k+1}=x C_k-C_{k-1}."""
    a, b = 0 * x + 2, x
    for _ in range(n):
        a, b = b, x * b - a
    return a


def union(sets):
    return frozenset().union(*sets)


def meet(sets):
    sets = list(sets)
    return frozenset.intersection(*sets) if sets else None


def show(sets):
    return sorted(sorted(str(v) for v in t) for t in sets)


# --------------------------------------------------------------------------
# Integer polynomials, coefficient lists with the constant term first
# --------------------------------------------------------------------------

def trim(p):
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def add(p, q, k=1):
    n = max(len(p), len(q))
    return trim([(p[i] if i < len(p) else 0) + k * (q[i] if i < len(q) else 0)
                 for i in range(n)])


def mult(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return trim(r)


def compose(p, q):
    r = [0]
    for a in reversed(p):
        r = add(mult(r, q), [a])
    return r


def divide(p, q):
    """Quotient and remainder for monic q."""
    p, d = list(p), len(q) - 1
    quo = [0] * max(1, len(p) - d)
    for i in range(len(p) - 1 - d, -1, -1):
        c = p[i + d]
        quo[i] = c
        for j, b in enumerate(q):
            p[i + j] -= c * b
    return trim(quo), trim(p[:d] or [0])


def phi(n):
    r, k, p = n, n, 2
    while p * p <= k:
        if k % p == 0:
            while k % p == 0:
                k //= p
            r -= r // p
        p += 1
    return r - r // k if k > 1 else r


# --------------------------------------------------------------------------
# 1. The step maps and the coordinate x = 2-4s
# --------------------------------------------------------------------------

def check_polynomials():
    top = 40
    c, s = [[2], [0, 1]], [[0], [0, 1]]
    for n in range(1, top):
        c.append(add(mult([0, 1], c[n]), c[n - 1], -1))
        s.append(add(add(mult([2, -4], s[n]), s[n - 1], -1), [0, 2]))
    check("S_2 = 4s(1-s) and S_3 = s(3-4s)^2", (s[2], s[3]),
          ([0, 4, -4], mult([0, 1], mult([3, -4], [3, -4]))))
    check("Lemma 1(a): 2-4S_n(s) = C_n(2-4s) as polynomials, n<=40",
          [n for n in range(top + 1) if add([2], s[n], -4) != compose(c[n], [2, -4])], [])
    check("Lemma 1(b): C_n is monic of degree n and C_n(-x) = (-1)^n C_n(x), 1<=n<=40",
          [n for n in range(1, top + 1) if len(c[n]) != n + 1 or c[n][n] != 1
           or any(a and (i - n) % 2 for i, a in enumerate(c[n]))], [])
    # z^n C_n(z+1/z) = z^{2n}+1, computed with z^n (z+1/z)^i = z^{n-i} (z^2+1)^i
    bad = []
    for n in range(1, 21):
        total, power = [0], [1]
        for i, a in enumerate(c[n]):
            total = add(total, mult([0] * (n - i) + [a], power))
            power = mult(power, [1, 0, 1])
        if total != [1] + [0] * (2 * n - 1) + [1]:
            bad.append(n)
    check("Lemma 1(c): C_n(z+1/z) = z^n + z^-n, 1<=n<=20", bad, [])
    check("composition S_a(S_b(s)) = S_{ab}(s), a,b<=6",
          [(a, b) for a in range(1, 7) for b in range(1, 7) if compose(s[a], s[b]) != s[a * b]], [])
    # sin^2 of the angle of ((p+iq)/r)^n for Pythagorean triples
    bad = []
    for p, q, r in ((3, 4, 5), (4, 3, 5), (5, 12, 13), (8, 15, 17), (20, 21, 29)):
        re, im = 1, 0
        for n in range(1, 13):
            re, im = re * p - im * q, re * q + im * p
            if step(n, F(q * q, r * r)) != F(im * im, r ** (2 * n)):
                bad.append((p, q, r, n))
    check("S_n(sin^2 t) = sin^2(nt) at five rational points of the circle, n<=12", bad, [])
    bad = []
    for n in range(1, 2001):
        v = {x: cheb(n, x) for x in (-2, -1, 0, 1, 2)}
        ok = (v[2] == 2 and v[-2] == 2 * (-1) ** n
              and v[0] == (0 if n % 2 else 2 * (-1) ** (n // 2))
              and abs(v[1]) == abs(v[-1]) == (2 if n % 3 == 0 else 1))
        if not ok:
            bad.append(n)
    check("Lemma 1(d): the values of C_n at -2, -1, 0, 1, 2, n<=2000", bad, [])


# --------------------------------------------------------------------------
# 2. Rational points: denominators, growth, finite orbits
# --------------------------------------------------------------------------

def orbit_is_finite(f, x, size, limit=10 ** 12):
    """True if the orbit of x repeats, False if it passes the limit first."""
    seen = set()
    for _ in range(40):
        if x in seen:
            return True
        if size(x) > limit:
            return False
        seen.add(x)
        x = f(x)
    return None


def height(x):
    return max(abs(x.numerator), x.denominator)


def check_orbits():
    bad = Bad()
    count = 0
    for b in range(1, 61):
        for a in range(-3 * b, 3 * b + 1):
            if gcd(a, b) == 1:
                for n in range(2, 8):
                    count += 1
                    bad.test(cheb(n, F(a, b)).denominator == b ** n, (n, a, b))
    check("Lemma 2(a): C_n(a/b) has denominator b^n, b<=60, |a/b|<=3, 2<=n<=7 (%d values)" % count,
          bad, [])
    bad = Bad()
    for b in range(1, 31):
        for a in range(2 * b + 1, 6 * b + 1):
            for x in (F(a, b), F(-a, b)):
                for n in range(2, 8):
                    bad.test(abs(cheb(n, x)) > abs(x), (n, x))
    check("Lemma 2(b): |C_n(x)| > |x| for 2<|x|<=6 with denominator <=30, 2<=n<=7", bad, [])
    points = {F(p, q) for q in range(1, 101) for p in range(q + 1)}
    points |= {F(p, q) for q in range(1, 25) for p in range(-3 * q, 4 * q + 1)}
    for n in range(2, 8):
        verdict = {s: orbit_is_finite(lambda t: step(n, t), s, height) for s in points}
        check("finite orbits of S_%d among %d rationals (denominator <=100 in [0,1], <=24 in [-3,4])"
              % (n, len(points)),
              (sorted(s for s in points if verdict[s]), [s for s in points if verdict[s] is None]),
              (list(FIVE), []))
    check("orbit of 1/3 under doubling: 8/9, 32/81, 6272/6561",
          [step(2 ** k, F(1, 3)) for k in (1, 2, 3)], [F(8, 9), F(32, 81), F(6272, 6561)])


# --------------------------------------------------------------------------
# 3. Closed sets of rational numbers
# --------------------------------------------------------------------------

def fractions_up_to(b):
    return sorted({F(p, q) for q in range(1, b + 1) for p in range(q + 1)})


def closed_subsets(classes, maps):
    """All nonempty unions T of the given classes with f(T) in T for all maps f."""
    where = {s: i for i, c in enumerate(classes) for s in c}
    need = []
    for c in classes:
        m = 0
        for s in c:
            for f in maps:
                t = f(s)
                if t not in where:
                    m = None
                    break
                m |= 1 << where[t]
            if m is None:
                break
        need.append(m)
    out = []
    for mask in range(1, 1 << len(classes)):
        rest, ok = mask, True
        while rest:
            low = rest & -rest
            m = need[low.bit_length() - 1]
            if m is None or m & ~mask:
                ok = False
                break
            rest ^= low
        if ok:
            out.append(union(c for i, c in enumerate(classes) if mask >> i & 1))
    return out


def symmetric_classes(points):
    return sorted({frozenset({s, 1 - s}) for s in points}, key=min)


def predicted(sigma):
    """Unions of A, H, W from Theorem 3."""
    h = TRIPLE if any(n % 2 == 0 for n in sigma) else frozenset({Q2})
    w = A | QUARTERS if any(n % 3 == 0 for n in sigma) else QUARTERS
    return {union(c) for k in (1, 2, 3) for c in combinations((A, h, w), k)}


def check_question():
    universe = fractions_up_to(10)
    classes = symmetric_classes(universe)
    found = closed_subsets(classes, [lambda s: step(2, s)])
    five_sets = [A, TRIPLE, QUARTERS, A | QUARTERS, TRIPLE | QUARTERS]
    check("Theorem 1: closed under complement and doubling, all %d symmetric nonempty sets of the "
          "%d fractions with denominator <=10" % (2 ** len(classes) - 1, len(universe)),
          show(found), show(five_sets))
    check("Theorem 1: the closed sets with three elements", show(t for t in found if len(t) == 3),
          show([TRIPLE]))
    check("Theorem 1: the intersection of the closed sets that contain 1/2",
          meet(t for t in found if Q2 in t), TRIPLE)
    universe = fractions_up_to(7)
    found = closed_subsets([frozenset({s}) for s in universe], [lambda s: step(2, s)])
    chain1 = [frozenset(), frozenset({Q0}), A, TRIPLE]
    chain2 = [frozenset(), frozenset({Q3}), QUARTERS]
    check("Theorem 1: closed under doubling alone, all %d nonempty sets of the %d fractions with "
          "denominator <=7: the 11 stated sets" % (2 ** len(universe) - 1, len(universe)),
          (len(found), show(found)), (11, show(a | b for a in chain1 for b in chain2 if a | b)))
    check("Theorem 1: three of the eleven have three elements", show(t for t in found if len(t) == 3),
          show([TRIPLE, frozenset({Q0, Q3, Q4}), frozenset({Q0, Q1, Q3})]))


def check_families():
    universe = fractions_up_to(7)
    classes = symmetric_classes(universe)
    families = ([(n,) for n in range(2, 26)] + list(combinations(range(2, 14), 2))
                + [tuple(range(2, 14))])
    table = {(n, s): step(n, s) for n in range(2, 26) for s in universe}
    bad = Bad()
    for sigma in families:
        found = closed_subsets(classes, [lambda s, n=n: table[n, s] for n in sigma])
        bad.test(len(found) == len(set(found)) and set(found) == predicted(sigma), sigma)
    check("Theorem 3: %d sets of step numbers (2..25 alone, all pairs from 2..13, all of 2..13), each "
          "with all %d symmetric nonempty sets of denominators <=7"
          % (len(families), 2 ** len(classes) - 1), bad, [])
    # every nonempty Sigma in {2,...,13}, with the subsets of the five values
    five = symmetric_classes(FIVE)
    candidates = [union(c) for k in (1, 2, 3) for c in combinations(five, k)]
    fits = {n: {t for t in candidates if all(table[n, s] in t for s in t)} for n in range(2, 14)}
    lists, counts, triples, smallest = Bad(), {}, Bad(), Bad()
    for mask in range(1, 1 << 12):
        sigma = [n for n in range(2, 14) if mask >> (n - 2) & 1]
        found = set.intersection(*[fits[n] for n in sigma])
        lists.test(found == predicted(sigma), sigma)
        some_even = any(n % 2 == 0 for n in sigma)
        some_three = any(n % 3 == 0 for n in sigma)
        counts.setdefault((some_even, some_three), set()).add(len(found))
        three = {t for t in found if len(t) == 3}
        unique = any(gcd(n, 6) > 1 for n in sigma)
        triples.test(three == ({TRIPLE} if unique else {TRIPLE, OTHER}), sigma)
        least = meet(t for t in found if Q2 in t)
        smallest.test(least == (TRIPLE if some_even else frozenset({Q2})), sigma)
    check("Theorem 3: all 4095 nonempty sets of step numbers in {2,...,13}, subsets of the five values",
          lists, [])
    check("Theorem 3: numbers of closed sets by (some even, some divisible by 3)", counts,
          {(False, False): {7}, (True, False): {5}, (False, True): {5}, (True, True): {4}})
    check("Theorem 3: {0,1/2,1} is the only closed triple exactly if some gcd(n,6)>1, else also "
          "{1/4,1/2,3/4}", triples, [])
    check("Theorem 3: the smallest closed set containing 1/2 is {0,1/2,1} or {1/2}", smallest, [])


# --------------------------------------------------------------------------
# 4. Other fields
# --------------------------------------------------------------------------

class Field:
    """F_p, or F_{p^2} as F_p(w) with w^2 a nonsquare; elements are numbered."""

    def __init__(self, p, k):
        self.name = "F_%d" % p ** k
        self.p = p
        if k == 1:
            elems = [(a, 0) for a in range(p)]
            g = 0
        else:
            elems = [(a, b) for a in range(p) for b in range(p)]
            g = next(g for g in range(2, p) if pow(g, (p - 1) // 2, p) == p - 1)
        self.elems = elems
        self.mul = lambda x, y: ((x[0] * y[0] + g * x[1] * y[1]) % p, (x[0] * y[1] + x[1] * y[0]) % p)
        self.half = self.frac(1, 2)
        self.squares = {self.mul(x, x) for x in elems}

    def lin(self, *terms):
        """Sum of integer multiples (k, x)."""
        p = self.p
        return (sum(k * x[0] for k, x in terms) % p, sum(k * x[1] for k, x in terms) % p)

    def frac(self, a, b):
        return (a * pow(b, -1, self.p) % self.p, 0)

    def comp(self, s):
        return self.lin((1, (1, 0)), (-1, s))

    def step(self, n, s):
        a, b = (0, 0), s
        c = self.lin((2, (1, 0)), (-4, s))
        for _ in range(n):
            a, b = b, self.lin((1, self.mul(c, b)), (-1, a), (2, s))
        return a


def primes(limit):
    return [p for p in range(3, limit) if all(p % d for d in range(2, isqrt(p) + 1))]


def check_finite_fields():
    small = [Field(p, 1) for p in primes(50)] + [Field(3, 2), Field(5, 2), Field(7, 2)]
    evens = (2, 4, 6, 8, 10, 12)
    triples, singles, pairs, collide = Bad(), Bad(), Bad(), []
    for k in small:
        zero, one, quarter = k.frac(0, 1), k.frac(1, 1), k.frac(1, 4)
        want = frozenset({zero, k.half, one})
        for n in evens:
            f = {s: k.step(n, s) for s in k.elems}
            found = [frozenset(t) for t in combinations(k.elems, 3)
                     if all(k.comp(s) in t and f[s] in t for s in t)]
            triples.test(found == [want] and len(want) == 3, (k.name, n, found[:3]))
        f = {s: k.step(2, s) for s in k.elems}
        singles.test(not any(k.comp(s) == s == f[s] for s in k.elems), k.name)
        found = {frozenset(t) for t in combinations(k.elems, 2)
                 if all(k.comp(s) in t and f[s] in t for s in t)}
        pairs.test(found == {frozenset({zero, one}), frozenset({quarter, k.comp(quarter)})}, k.name)
        if len(found) == 1:
            collide.append(k.name)
    names = "F_p for the %d odd primes below 50, F_9, F_25, F_49" % len(primes(50))
    check("Theorem 2(2): exactly one closed set of three elements, %s, n=2,4,...,12" % names, triples, [])
    check("Theorem 2(3): doubling, no closed set of one element, same fields", singles, [])
    check("Theorem 2(3): doubling, the closed sets of two elements, same fields", pairs, [])
    check("Theorem 2(3): the two pairs coincide exactly in characteristic 3", collide, ["F_3", "F_9"])
    odd, half = Bad(), Bad()
    for k in [Field(p, 1) for p in (3, 5, 7, 11, 13)] + [Field(3, 2)]:
        number = {s: i for i, s in enumerate(k.elems)}
        want = sum(1 << number[s] for s in {k.frac(0, 1), k.half, k.frac(1, 1)})
        for n in evens:
            need = [1 << number[k.comp(s)] | 1 << number[k.step(n, s)] for s in k.elems]
            for mask in range(1, 1 << len(k.elems)):
                if any(need[i] & ~mask for i in range(len(need)) if mask >> i & 1):
                    continue
                contains = want & ~mask == 0
                if bin(mask).count("1") % 2:
                    odd.test(contains, (k.name, n, mask))
                if mask >> number[k.half] & 1:
                    half.test(contains, (k.name, n, mask))
    check("Theorem 2(1): all subsets of F_3, F_5, F_7, F_9, F_11, F_13: a closed set with 1/2 contains "
          "{0,1/2,1}, n=2,4,...,12", half, [])
    check("Theorem 2(2): the same subsets: a closed set of odd size contains {0,1/2,1}", odd, [])
    # four elements: compare with the three sets built from square roots of 1, 3, 5
    fields = [Field(p, 1) for p in primes(200)] + [Field(3, 2), Field(5, 2), Field(7, 2), Field(11, 2)]
    bad, sizes = Bad(), {}
    for k in fields:
        f = {s: k.step(2, s) for s in k.elems}
        classes = sorted({frozenset({s, k.comp(s)}) for s in k.elems if s != k.half}, key=min)
        found = {a | b for a, b in combinations(classes, 2) if all(f[s] in a | b for s in a | b)}
        want = set()
        quarter = k.frac(1, 4)

        def from_x(*xs):
            return frozenset(k.mul(quarter, k.lin((2, (1, 0)), (e, x))) for x in xs for e in (1, -1))
        if k.p != 3:
            want.add(from_x((1, 0), (2, 0)))
            root = next((x for x in k.elems if k.mul(x, x) == (3 % k.p, 0)), None)
            if root:
                want.add(from_x((1, 0), root))
        if k.p != 5:
            root = next((x for x in k.elems if k.mul(x, x) == (5 % k.p, 0)), None)
            if root:
                g = k.mul(k.half, k.lin((1, (1, 0)), (1, root)))
                want.add(from_x(g, k.lin((1, g), (-1, (1, 0)))))
        bad.test(found == want and all(len(t) == 4 for t in want), k.name)
        sizes[k.name] = len(found)
    check("Theorem 2(4): doubling, all symmetric sets of four elements, F_p for the %d odd primes below "
          "200, F_9, F_25, F_49, F_121" % len(primes(200)), bad, [])
    # 3 is a square modulo p>3 for p = 1, 11 mod 12, and 5 is one modulo p!=5 for p = 1, 4 mod 5
    want = {"F_%d" % p: (p != 3) + (p % 12 in (1, 11)) + (p % 5 in (1, 4)) for p in primes(200)}
    want.update({"F_9": 1, "F_25": 2, "F_49": 3, "F_121": 3})
    check("Theorem 2(4): the number of such sets by quadratic reciprocity, same fields", sizes, want)


class Quad:
    """a + b*sqrt(m) with rational a, b."""
    __slots__ = ("a", "b", "m")

    def __init__(self, a, b, m):
        self.a, self.b, self.m = F(a), F(b), m

    def lift(self, o):
        return o if isinstance(o, Quad) else Quad(o, 0, self.m)

    def __add__(self, o):
        o = self.lift(o)
        return Quad(self.a + o.a, self.b + o.b, self.m)

    __radd__ = __add__

    def __neg__(self):
        return Quad(-self.a, -self.b, self.m)

    def __sub__(self, o):
        return self + -self.lift(o)

    def __rsub__(self, o):
        return self.lift(o) - self

    def __mul__(self, o):
        o = self.lift(o)
        return Quad(self.a * o.a + self.m * self.b * o.b, self.a * o.b + self.b * o.a, self.m)

    __rmul__ = __mul__

    def __eq__(self, o):
        o = self.lift(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b))

    def __repr__(self):
        return "%s%+d/%d*sqrt(%d)" % (self.a, self.b.numerator, self.b.denominator, self.m)


def check_four_over_c():
    f = [4, -4, 1]
    t = [0, 1]
    check("Theorem 2(4): (t-2)^2-t = (t-1)(t-4)", add(f, t, -1), mult([-1, 1], [-4, 1]))
    check("Theorem 2(4): (t-2)^2-1 = (t-1)(t-3) and (t-2)^2-4 = t(t-4)",
          (add(f, [1], -1), add(f, [4], -1)), (mult([-1, 1], [-3, 1]), mult([0, 1], [-4, 1])))
    check("Theorem 2(4): f(f(t))-t = (t-1)(t-4)(t^2-3t+1) for f(t) = (t-2)^2",
          add(compose(f, f), t, -1), mult(mult([-1, 1], [-4, 1]), [1, -3, 1]))
    r, q = Quad(0, 1, 3), F(1, 4)
    with3 = {Quad(q, 0, 3), Quad(3 * q, 0, 3), (2 + r) * q, (2 - r) * q}
    g = Quad(F(1, 2), F(1, 2), 5)
    gold = {(2 - g) * q, (2 + g) * q, (1 + g) * q, (3 - g) * q}
    for name, t in (("{1/4, 3/4, (2-sqrt 3)/4, (2+sqrt 3)/4}", with3),
                    ("{(2-g)/4, (2+g)/4, (1+g)/4, (3-g)/4}", gold)):
        check("Theorem 2(4): %s has four elements and is closed" % name,
              (len(t), all(1 - s in t and step(2, s) in t for s in t)), (4, True))
    pair = {(2 - g) * q, (2 + g) * q}
    check("remark: {(2-g)/4, (2+g)/4} is closed under complement and S_4, not under S_2",
          [all(1 - s in pair and step(n, s) in pair for s in pair) for n in (4, 2)], [True, False])


def check_quadratic():
    points = {2: 7, 3: 7, 5: 9}
    sets = {2: 7, 3: 8, 5: 11}
    radicands = [m for m in range(-7, 16)
                 if m not in (0, 1) and all(m % (k * k) for k in range(2, 4))]
    got_points, got_sets, undecided, tested = {}, {}, 0, 0
    for m in radicands:
        finite, seen = [], set()
        for c in range(1, 5):
            for a in range(-2 * c, 2 * c + 1):
                for b in range(-2 * c, 2 * c + 1):
                    x = Quad(F(a, c), F(b, c), m)
                    if x in seen:
                        continue
                    seen.add(x)
                    tested += 1
                    verdict = orbit_is_finite(lambda t: t * t - 2, x,
                                              lambda t: max(height(t.a), height(t.b)))
                    undecided += verdict is None
                    if verdict:
                        finite.append(x)
        got_points[m] = len(finite)
        classes = list({frozenset({x, -x}) for x in finite})
        got_sets[m] = len(closed_subsets(classes, [lambda t: t * t - 2]))
    check("Theorem 4(3): points with finite orbit in Q(sqrt m), %d squarefree m from -7 to 15, %d points "
          "x = (a+b sqrt m)/c, c<=4, |a|,|b|<=2c" % (len(radicands), tested),
          (got_points, undecided), ({m: points.get(m, 5) for m in radicands}, 0))
    check("Theorem 4(3): numbers of nonempty closed sets among these points", got_sets,
          {m: sets.get(m, 5) for m in radicands})


def psi(limit):
    """Psi_N(z+1/z) = z^{-phi(N)/2} Phi_N(z) for 3<=N<=limit, and x-2, x+2 for N=1,2."""
    cyclo = {}
    for n in range(1, limit + 1):
        p = [-1] + [0] * (n - 1) + [1]
        for d in range(1, n):
            if n % d == 0:
                p = divide(p, cyclo[d])[0]
        cyclo[n] = p
    c = [[2], [0, 1]]
    for n in range(1, limit):
        c.append(add(mult([0, 1], c[n]), c[n - 1], -1))
    out = {1: [-2, 1], 2: [2, 1]}
    for n in range(3, limit + 1):
        half = (len(cyclo[n]) - 1) // 2
        total = [cyclo[n][half]]
        for j in range(1, half + 1):
            total = add(total, c[j], cyclo[n][half + j])
        out[n] = total
    return out, c


def check_levels():
    top = 36
    ps, c = psi(top)
    check("Theorem 4(2): Psi_N, whose roots are the 2cos(2 pi a/N), gcd(a,N)=1, is monic of degree "
          "phi(N)/2, 3<=N<=36",
          [n for n in range(3, top + 1) if len(ps[n]) - 1 != phi(n) // 2 or ps[n][-1] != 1], [])
    check("Theorem 4(3): Psi_N for N = 1, 2, 3, 4, 6, 5, 10, 8, 12",
          [ps[n] for n in (1, 2, 3, 4, 6, 5, 10, 8, 12)],
          [[-2, 1], [2, 1], [1, 1], [0, 1], [-1, 1], [-1, 1, 1], [-1, -1, 1], [-2, 0, 1], [-3, 0, 1]])
    bad = [(n, m) for m in range(1, top + 1) for n in range(2, 8)
           if divide(compose(ps[m // gcd(m, n)], c[n]), ps[m])[1] != [0]]
    check("Theorem 4(1): C_n maps the points of level N to level N/gcd(N,n), N<=36, 2<=n<=7", bad, [])
    check("Theorem 4(2): 2 phi(N)^2 >= N for N<=20000",
          [n for n in range(1, 20001) if 2 * phi(n) ** 2 < n], [])
    check("levels N>=3 with phi(N)/2 = 1, 2, 3, 4, all N<=8d^2",
          [[n for n in range(3, 8 * d * d + 1) if phi(n) == 2 * d] for d in (1, 2, 3, 4)],
          [[3, 4, 6], [5, 8, 10, 12], [7, 9, 14, 18], [15, 16, 20, 24, 30]])


# --------------------------------------------------------------------------
# 5. Unit quaternions
# --------------------------------------------------------------------------

def qmul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g,
            a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e)


def check_quaternions():
    one = (F(1), F(0), F(0), F(0))
    orders, units, power = {}, 0, Bad()
    for d in range(1, 10):
        for a in range(-d, d + 1):
            for b in range(-d, d + 1):
                for c in range(-d, d + 1):
                    rest = d * d - a * a - b * b - c * c
                    if rest < 0 or isqrt(rest) ** 2 != rest or gcd(a, b, c, isqrt(rest), d) != 1:
                        continue
                    q = (F(a, d), F(b, d), F(c, d), F(isqrt(rest), d))
                    units += 1
                    s = (1 - q[0]) / 2
                    w, order = q, None
                    for m in range(1, 13):
                        power.test((1 - w[0]) / 2 == step(m, s), (q, m))
                        if w == one:
                            order = m
                            break
                        w = qmul(w, q)
                    orders.setdefault(s if s in FIVE else "other", set()).add(order)
    check("Theorem 5: the reading of q^m is S_m of the reading of q, m<=12, %d rational unit "
          "quaternions with denominator <=9" % units, power, [])
    check("Theorem 5: orders at the readings 0, 1/4, 1/2, 3/4, 1, and no order <=12 elsewhere", orders,
          {Q0: {1}, Q1: {6}, Q2: {4}, Q3: {3}, Q4: {2}, "other": {None}})
    # any unit quaternion with real part x/2, |x|<2: work in Q[t]/(t^2-xt+1)
    got, count = {}, 0
    for b in range(1, 61):
        for a in range(-2 * b + 1, 2 * b):
            if gcd(a, b) != 1:
                continue
            count += 1
            x = F(a, b)
            u, v, order = F(0), F(1), None
            for m in range(1, 13):
                if (u, v) == (1, 0):
                    order = m
                    break
                u, v = -v, u + x * v
            if order:
                got[(2 - x) / 4] = order
    check("Theorem 5: orders for %d rational real parts x/2, |x|<2, denominator of x <=60, by "
          "q^2 = xq-1" % count, got, {Q1: 6, Q2: 4, Q3: 3})
    want = {Q0: {Q0}, Q1: {Q0, Q1, Q3, Q4}, Q2: {Q0, Q2, Q4}, Q3: {Q0, Q3}, Q4: {Q0, Q4}}
    check("Theorem 5: the readings of all powers of q, for each of the five readings",
          {s: {step(m, s) for m in range(1, 13)} for s in FIVE}, want)
    x0, x1 = (F(1, 3), F(2, 3), F(2, 3), F(0)), (F(2, 7), F(0), F(3, 7), F(6, 7))
    seq = [x0, x1]
    for _ in range(8):
        back = (seq[-2][0], -seq[-2][1], -seq[-2][2], -seq[-2][3])
        seq.append(qmul(qmul(seq[-1], back), seq[-1]))
    s = [(1 - sum(a * b for a, b in zip(x0, y))) / 2 for y in seq]
    check("Section 2: a sequence x_{m+1} = x_m x_{m-1}^{-1} x_m has readings S_m(s_1), m<=9",
          s, [step(m, s[1]) for m in range(10)])


def main():
    check_polynomials()
    check_orbits()
    check_question()
    check_families()
    check_finite_fields()
    check_four_over_c()
    check_quadratic()
    check_levels()
    check_quaternions()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
