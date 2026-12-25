#!/usr/bin/env python3
"""Finite checks for the note exact-refinement-of-nested-grids.md.

For a scale beta > 1 the grid of level l consists of the points n/beta^l, n >= 0.
A finite set S of positive integers refines exactly at the scale beta if every cell
of a level l >= max S, except the first one, contains in its interior exactly one
grid point of the levels l - s, s in S.  After rescaling by beta^l this is a
statement about the family of numbers beta^s: every open interval (n, n+1) with
n >= 1 must contain exactly one multiple m*beta^s, m >= 1, s in S.

  Theorem 1  a family of reals > 1 refines exactly if and only if exactly two of
             its members are not integers, and these are irrational with
             reciprocals that add up to 1;
  Theorem 2  S refines exactly at beta if and only if S = {i, j} and
             beta^-i + beta^-j = 1, so consecutive levels force {1, 2} and the
             golden ratio;
  Theorem 3  for scales B_0 < B_1 < ... that need not be powers: level by level as
             in Theorem 1; at all levels only for |S| = 2; {1, 2} gives the
             Fibonacci recursion with an irrational start; {1, ..., m} with
             m >= 3 never works at two consecutive levels;
  Prop. 4    separation of two numbers by one level, at every scale;
  Prop. 5    the number of readout strings.

Arithmetic: rational numbers are exact.  An irrational number is enclosed between
two multiples of 2^-256 (2^-512 for high powers), and a multiple is counted in a
cell only if its whole enclosure lies inside the open cell; otherwise the program
stops with an error.  The last two checks, on the largest gaps, use fixed-point
numbers with 128 binary digits.  There is no randomness.  The checks cover finite
ranges, and the theorems rest on the proofs in the note.

Run from the repository root:
    python3 experiments/quantum-geometry/ch38-structure-theorems/exact-refinement-of-nested-grids.py
"""
import sys
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, lcm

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


# ------------------------------------------------------------------ enclosures

class Real:
    """A real number between lo/2^P and hi/2^P."""
    P = 256

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    @staticmethod
    def of(x):
        x = Fraction(x)
        n = x.numerator << Real.P
        return Real(n // x.denominator, -(-n // x.denominator))

    def __add__(self, other):
        other = other if isinstance(other, Real) else Real.of(other)
        return Real(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Real(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -(other if isinstance(other, Real) else Real.of(other))

    def __rsub__(self, other):
        return Real.of(other) - self

    def __mul__(self, other):
        """Product of two nonnegative numbers."""
        other = other if isinstance(other, Real) else Real.of(other)
        assert self.lo >= 0 and other.lo >= 0
        return Real(self.lo * other.lo >> Real.P, -(-self.hi * other.hi >> Real.P))

    __rmul__ = __mul__

    def inverse(self):
        assert self.lo > 0
        one = 1 << 2 * Real.P
        return Real(one // self.hi, -(-one // self.lo))

    def __truediv__(self, other):
        other = other if isinstance(other, Real) else Real.of(other)
        return self * other.inverse()

    def __pow__(self, e):
        out = Real.of(1)
        for _ in range(e):
            out = out * self
        return out

    def floor(self):
        """Integer part; the number must not be an integer."""
        n = self.lo >> Real.P
        if self.hi >> Real.P != n or self.lo == n << Real.P:
            raise ArithmeticError("undecided integer part")
        return n

    def less(self, other):
        other = other if isinstance(other, Real) else Real.of(other)
        if self.hi < other.lo:
            return True
        if self.lo > other.hi:
            return False
        raise ArithmeticError("undecided comparison")

    def __float__(self):
        return float(Fraction(self.lo, 1 << Real.P))


def sqrt(d):
    r = isqrt(d << 2 * Real.P)
    return Real(r, r + 1)


def pair_scale(i, j):
    """The root beta > 1 of beta^-i + beta^-j = 1, that is of t^j - t^(j-i) - 1."""
    p = Real.P
    lo, hi = 1 << p, 2 << p
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid ** j - (mid ** (j - i) << p * i) - (1 << p * j) > 0:
            hi = mid
        else:
            lo = mid
    return Real(lo, hi)


PHI = (sqrt(5) + 1) * Fraction(1, 2)


# -------------------------------------------------------- counting from the definition

def cells(level, nmax):
    """Number of multiples m*level, m >= 1, in the open cell (n, n+1), for 0 <= n <= nmax."""
    out = [0] * (nmax + 1)
    if isinstance(level, Real):
        lo, hi, p = level.lo, level.hi, Real.P
        x, y, end = lo, hi, (nmax + 1) << p
        while x < end:
            n = x >> p
            if y >> p != n or x == n << p:
                raise ArithmeticError("undecided cell")
            out[n] += 1
            x += lo
            y += hi
        return out
    level = Fraction(level)
    p, q = level.numerator, level.denominator
    x = p
    while x < (nmax + 1) * q:
        if x % q:
            out[x // q] += 1
        x += p
    return out


def family_cells(family, nmax):
    return [sum(c) for c in zip(*(cells(a, nmax) for a in family))]


def first_failure(family, nmax):
    """Least n <= nmax at which the family violates exact refinement, or None."""
    counts = family_cells(family, nmax)
    if counts[0]:
        return 0
    return next((n for n in range(1, nmax + 1) if counts[n] != 1), None)


# ------------------------------------------------------------- definition and Lemma A

def golden_sign(u, v):
    """Sign of u + v*phi for integers u, v."""
    a, b = 2 * u + v, v                       # 2(u + v phi) = a + b sqrt5
    if a >= 0 and b >= 0:
        return int(a > 0 or b > 0)
    if a <= 0 and b <= 0:
        return -1
    big = a * a > 5 * b * b
    return (1 if a > 0 else -1) if big else (1 if b > 0 else -1)


def definition_checks():
    def inverse_power(l):                     # phi^-l = u + v phi
        u, v = 1, 0
        for _ in range(l):
            u, v = v - u, u                   # (u + v phi)(phi - 1) = v - u + u phi
        return u, v

    bad = []
    for l in range(2, 13):
        w = inverse_power(l)
        for n in range(0, 401):
            count = 0
            for s in (1, 2):
                g = inverse_power(l - s)
                for m in range(int(n / 1.7 ** s) - 2 if n > 6 else 0, n + 2):
                    if (golden_sign(m * g[0] - n * w[0], m * g[1] - n * w[1]) > 0
                            and golden_sign((n + 1) * w[0] - m * g[0], (n + 1) * w[1] - m * g[1]) > 0):
                        count += 1
            if count != (1 if n else 0):
                bad.append((l, n, count))
    check("definition: at the scale phi each of the cells n = 1..400 of the levels l = 2..12 contains one grid point"
          " of the levels l-1, l-2, and the cell n = 0 contains none (exact in Z[phi])", bad, [])

    bad = []
    for p in range(2, 41):
        for q in range(1, p):
            if gcd(p, q) == 1:
                c = cells(Fraction(p, q), 3 * p)
                for n in range(3 * p + 1):
                    f = Fraction((n + 1) * q, p) % 1
                    if c[n] != int(0 < f < Fraction(q, p)):
                        bad.append((p, q, n))
                if sum(c[:p]) != q - 1 or any(c[k * p - 1] or c[k * p] for k in (1, 2, 3)):
                    bad.append((p, q))
    check("Lemma A: for every rational level p/q > 1 with p <= 40 the criterion 0 < {(n+1)q/p} < q/p agrees with"
          " direct counting; q-1 of every p cells are occupied, and the cells kp-1 and kp are empty", bad, [])

    bad = []
    for a in (PHI, PHI ** 2, sqrt(2), sqrt(7), 1 + sqrt(3), pair_scale(1, 3), pair_scale(2, 3) ** 3):
        c, theta = cells(a, 1000), a.inverse()
        for n in range(1001):
            y = theta * (n + 1)
            frac = y - y.floor()
            occupied = frac.less(theta) if n else False     # {theta} = theta for n = 0
            if c[n] != int(occupied):
                bad.append(n)
    check("Lemma A: the same for seven irrational levels and n <= 1000", bad, [])


# ----------------------------------------------------------------------- Theorem 1

def family_checks():
    squares = {k * k for k in range(9)}
    bad = []
    for d in range(2, 61):
        if d not in squares:
            r = sqrt(d)
            pair = [r, r / (r - 1)]
            for family in (pair, pair + [2, 7, 7]):
                if first_failure(family, 3000) is not None:
                    bad.append(d)
    check("Theorem 1, sufficiency: sqrt(d) and sqrt(d)/(sqrt(d)-1) refine exactly for all nonsquare d <= 60,"
          " also with the integers 2, 7, 7 added (n <= 3000)", bad, [])

    rationals = sorted({Fraction(p, q) for p in range(3, 13) for q in range(2, p) if gcd(p, q) == 1})
    pattern = {}
    for a in rationals:
        pattern[a] = cells(a, a.numerator - 1)
    tested, exact, corner = 0, [], []
    for k in (1, 2, 3):
        for family in combinations_with_replacement(rationals, k):
            tested += 1
            period = lcm(*(a.numerator for a in family))
            if sum(pattern[a][(period - 1) % a.numerator] for a in family):
                corner.append(family)
            if all(sum(pattern[a][n % a.numerator] for a in family) == 1 for n in range(1, period + 1)):
                exact.append(family)
    check("Theorem 1: none of the 7769 families of one to three non-integer rationals with numerator <= 12 refines"
          " exactly (full period); the cell in front of the common period is always empty",
          (tested, exact, corner), (7769, [], []))

    tested, latest, bad = 0, 0, []
    for a in rationals:
        rest = 1 - Fraction(a.denominator - 1, a.numerator)          # density left for the irrational pair
        for d in (2, 3, 5, 6, 7, 11):
            r = sqrt(d)
            theta = (r - isqrt(d)) * rest
            family = [a, theta.inverse(), (Real.of(rest) - theta).inverse()]
            n = first_failure(family, 4000)
            tested += 1
            if n is None:
                bad.append((a, d))
            else:
                latest = max(latest, n)
    check("Theorem 1, step 3: 204 families of one non-integer rational and two irrationals with total density 1"
          " all fail, at some n <= 22", (tested, bad, latest), (204, [], 22))

    a = Fraction(3, 2)
    t1 = sqrt(7).inverse()
    t2 = Fraction(2, 3) - t1
    x = next(x for x in range(9, 10 ** 5, 9)
             if t1.less((t1 * x) - (t1 * x).floor()) and ((t1 * x) - (t1 * x).floor()).less(1 - t2))
    counts = family_cells([a, t1.inverse(), t2.inverse()], x)
    check("Theorem 1, step 3: for 3/2, sqrt 7 and 1/(2/3 - 1/sqrt 7) the argument finds x = 9, and the cell"
          " (8,9) is empty", (x, counts[x - 1]), (9, 0))

    tested, latest, bad = 0, 0, []
    for d, e in product((2, 3, 5, 6, 7, 10, 11, 13, 14, 15), repeat=2):
        if d < e:
            for w in (Fraction(1, 2), Fraction(1, 3), Fraction(2, 5)):
                u, v = (sqrt(d) - isqrt(d)) * w, (sqrt(e) - isqrt(e)) * (1 - w) * Fraction(9, 10)
                n = first_failure([u.inverse(), v.inverse(), (1 - u - v).inverse()], 4000)
                tested += 1
                if n is None:
                    bad.append((d, e, w))
                else:
                    latest = max(latest, n)
    check("Theorem 1, step 1: 135 families of three irrationals with reciprocal sum 1 all fail, at some"
          " n <= 10", (tested, bad, latest), (135, [], 10))

    results = []
    for scale, S in ((PHI, (1, 2, 3)), (pair_scale(1, 3), (1, 2, 3)), (pair_scale(1, 3), (1, 3, 5)),
                     (PHI, (1, 2, 4, 6)), (pair_scale(2, 3), (2, 3, 5))):
        family = [scale ** s for s in S]
        thetas = [a.inverse() for a in family]
        x = 1
        while True:
            x += 1
            close = True
            for t in thetas:
                y = t * x
                f = y - y.floor()
                if not (f.less(t) and f.less(1 - t)) and not ((1 - f).less(t) and (1 - f).less(1 - t)):
                    close = False
                    break
            if close:
                break
        members = [cells(a, x) for a in family]
        results.append((x, all(c[x - 1] + c[x] == 1 for c in members)))
    check("Theorem 1, step 1: common near-periods x of five families of 3 or 4 irrational powers; the cells x-1 and x"
          " together contain one point of every member", results,
          [(5, True), (3, True), (6, True), (35, True), (4, True)])


# ----------------------------------------------------------------------- Theorem 2

class Point:
    """The scale v^(1/s) for a rational v, with bounds for its powers."""
    P = 64

    def __init__(self, v, s=1):
        self.v, self.s, self.powers = Fraction(v), s, {}
        self.key = self.root(self.v)

    def root(self, v):
        x, s = (v.numerator << Point.P * self.s) // v.denominator, self.s
        lo, hi = 0, 1 << x.bit_length() // s + 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if mid ** s <= x:
                lo = mid
            else:
                hi = mid
        return lo

    def power(self, e):
        if e not in self.powers:
            if e % self.s == 0:
                w = self.v ** (e // self.s)
                bounds = ((w.numerator, w.denominator),) * 2
            else:
                x = self.root(self.v ** e)
                bounds = ((x, 1 << Point.P), (x + 1, 1 << Point.P))
            self.powers[e] = bounds
        return self.powers[e]


def certified_failure(S, a, b, nmax):
    """An n such that for ALL scales in [a, b] the cell n does not contain exactly one point."""
    bounds = [(a.power(s)[0], b.power(s)[1]) for s in S]
    for n in range(1, nmax + 1):
        sure = possible = 0
        for (p, q), (r, t) in bounds:                       # p/q <= beta^s <= r/t
            first, last = n * t // r + 1, -(-(n + 1) * q // p) - 1
            possible += max(0, last - first + 1)
            first, last = n * q // p + 1, -(-(n + 1) * t // r) - 1
            sure += max(0, last - first + 1)
        if sure >= 2 or possible == 0:
            return n
    return None


def cover(S, start, stop, gap=None):
    """Number of intervals with a certified failure of S that cover [start, stop] outside gap, or None."""
    steps = 60
    grid = [Point(start + (stop - start) * k / steps) for k in range(steps + 1)]
    stack = [(grid[k], grid[k + 1], 0) for k in range(steps)]
    pieces = 0
    while stack:
        a, b, depth = stack.pop()
        if gap and gap[0] <= a.key and b.key <= gap[1]:
            continue
        if certified_failure(S, a, b, 12 << min(depth // 2, 6)):
            pieces += 1
            continue
        if depth > 40:
            return None
        cut = None
        if depth >= 6:                                      # split at a scale with a small rational power
            for s, p in product(S, range(2, 13)):
                for q in range(1, p):
                    (u, v), (w, z) = a.power(s)[1], b.power(s)[0]
                    if cut is None and u * q < p * v and p * z < w * q:
                        c = Point(Fraction(p, q), s)
                        if a.key < c.key < b.key:
                            cut = c
        cut = cut or Point(Fraction(a.key + b.key, 2 << Point.P))
        stack += [(a, cut, depth + 1), (cut, b, depth + 1)]
    return pieces


def uniform_checks():
    bad = []
    for i, j in combinations(range(1, 11), 2):
        beta = pair_scale(i, j)
        if first_failure([beta ** i, beta ** j], 3000) is not None:
            bad.append((i, j))
    check("Theorem 2, sufficiency: for all 45 pairs i < j <= 10 the scale with beta^-i + beta^-j = 1 refines exactly"
          " (n <= 3000)", bad, [])

    bad = [S for k in (3, 4, 5, 6) for S in combinations(range(1, 7), k)
           if cover(S, Fraction(11, 10), Fraction(2)) is None]
    check("Theorem 2, necessity: each of the 42 sets S in {1..6} with |S| >= 3 fails at every real scale in [1.1, 2]"
          " (certified on a cover by intervals); below 1.1 and above 2 the cell n = 1 decides", bad, [])

    bad = []
    for S in combinations(range(1, 7), 2):
        mid = pair_scale(*S).lo >> Real.P - Point.P
        width = (1 << Point.P - 10) - 1                     # the endpoints are rounded down by less than 1 unit
        if cover(S, Fraction(11, 10), Fraction(2), (mid - width, mid + width)) is None:
            bad.append(S)
    check("Theorem 2, necessity: each of the 15 pairs in {1..6} fails at every real scale in [1.1, 2] whose distance"
          " from the root of beta^-i + beta^-j = 1 is at least 2^-10", bad, [])
    check("the cell n = 1: 1.1^6 < 2, so all points beta^s lie in (1,2) for beta <= 1.1 and s <= 6",
          Fraction(11, 10) ** 6 < 2, True)

    def polynomial_product(a, b):
        out = [0] * (len(a) + len(b) - 1)
        for x, u in enumerate(a):
            for y, v in enumerate(b):
                out[x + y] += u * v
        return out

    digits = {S: str((pair_scale(*S).lo * 10 ** 20) >> Real.P) for S in ((1, 2), (1, 3), (2, 3))}
    check("the scales of {1,2}, {1,3}, {2,3} to 20 decimals: the golden ratio, the root of t^3 = t^2 + 1 and the"
          " plastic number", digits,
          {(1, 2): "161803398874989484820", (1, 3): "146557123187676802665", (2, 3): "132471795724474602596"})
    check("t^5 - t^4 - 1 = (t^2 - t + 1)(t^3 - t - 1): the pairs {1,5} and {2,3} have the same scale",
          polynomial_product([1, -1, 1], [-1, -1, 0, 1]), [-1, 0, 0, 0, -1, 1])

    roots = sorted((pair_scale(i, j).lo, i, j) for i, j in combinations(range(1, 41), 2))
    equal = {frozenset(((a[1], a[2]), (b[1], b[2]))) for a, b in zip(roots, roots[1:])
             if b[0] - a[0] < 1 << Real.P - 200}
    margin = min(b[0] - a[0] for a, b in zip(roots, roots[1:]) if b[0] - a[0] >= 1 << Real.P - 200)
    check("among the 780 pairs i < j <= 40 two have the same scale only as {2k,3k} and {k,5k}, k = 1..8; the other"
          " scales differ by more than 4*10^-8",
          (equal, margin > (1 << Real.P) // (25 * 10 ** 6)),
          ({frozenset(((2 * k, 3 * k), (k, 5 * k))) for k in range(1, 9)}, True))

    bad = []
    Real.P = 512
    for i, j in combinations(range(1, 13), 2):
        # beta * (beta^(j-1) - beta^(j-i-1)) = beta^j - beta^(j-i) = 1
        power, beta = Real.of(1), pair_scale(i, j)
        for d in range(1, 201):
            power = power * beta
            n = power.lo >> Real.P
            if power.hi >> Real.P != n or power.lo == n << Real.P:
                bad.append((i, j, d))
    Real.P = 256
    check("Lemma D: for the 66 pairs i < j <= 12 no power beta^d with d <= 200 is an integer", bad, [])


# ----------------------------------------------------------------------- Theorem 3

def ratios(B, l, S):
    return [B[l] / B[l - s] for s in S]


def recursion(start, i, j, last):
    B = list(start)
    while len(B) <= last:
        B.append(B[-i] + B[-j])
    return B


def primitive(v):
    g = gcd(*v)
    return tuple(a // g for a in v) if g > 1 else tuple(v)


def reduced(relations, v):
    """Reduce an integer linear form modulo echelon relations; the sign is kept."""
    for pivot, r in relations.items():
        if v[pivot]:
            v = primitive([a * r[pivot] - b * v[pivot] for a, b in zip(v, r)])
    return tuple(v)


def with_relation(relations, v):
    v = reduced(relations, v)
    pivot = next((k for k, a in enumerate(v) if a), None)
    if pivot is None:
        return relations
    if v[pivot] < 0:
        v = tuple(-a for a in v)
    new = {q: primitive([a * v[pivot] - b * r[pivot] for a, b in zip(r, v)]) for q, r in relations.items()}
    new[pivot] = v
    return new


def rational_ratio(relations, u, w):
    """Do the relations force the ratio of the forms u and w to be rational?"""
    u, w = reduced(relations, u), reduced(relations, w)
    return all(u[a] * w[b] == u[b] * w[a] for a in range(len(u)) for b in range(a))


def solvable(rows):
    """Is there a real vector on which all the linear forms are positive? (Fourier-Motzkin)"""
    rows = {primitive(r) for r in rows}
    for x in range(len(next(iter(rows)))):
        if any(not any(r) for r in rows):
            return False
        plus, minus = [r for r in rows if r[x] > 0], [r for r in rows if r[x] < 0]
        rows = {r for r in rows if r[x] == 0}
        for a, b in product(plus, minus):
            rows.add(primitive([a[x] * q - b[x] * p for p, q in zip(a, b)]))
        if not rows:
            return True
    return False


def patterns(S, largest, depth, order=True):
    """Numbers of patterns (pair and integer ratios <= largest at each level) for which 0, 1, 2, ... consecutive
    levels from max S on can be exact.  With order=False only the irrationality conditions are used."""
    a, top = S[0], S[-1]
    unit = [tuple(int(x == y) for y in range(top)) for x in range(top)]
    alive, counts = [(unit, {}, [])], [1]
    while alive and len(counts) <= depth:
        following = []
        for B, relations, irrational in alive:
            l = len(B)
            for j in S[1:]:
                new = tuple(x + y for x, y in zip(B[l - a], B[l - j]))
                others = [s for s in S[1:] if s != j]
                pairs = irrational + [(l, l - a), (l, l - j)]
                extended = B + [new]
                for ks in product(range(2, largest + 1), repeat=len(others)):
                    W = relations
                    for s, k in zip(others, ks):
                        W = with_relation(W, tuple(x - k * y for x, y in zip(new, B[l - s])))
                    if any(rational_ratio(W, extended[x], extended[y]) for x, y in pairs):
                        continue
                    if order:
                        rows = [extended[0]] + [tuple(p - q for p, q in zip(extended[x + 1], extended[x]))
                                                for x in range(l)]
                        if not solvable([reduced(W, r) for r in rows]):
                            continue
                    following.append((extended, W, pairs))
        alive = following
        counts.append(len(alive))
    return counts


def nonuniform_checks():
    bad = []
    for name, r in (("sqrt 2", sqrt(2)), ("sqrt 3", sqrt(3)), ("5 sqrt 2", 5 * sqrt(2)), ("phi", PHI)):
        B = recursion([Real.of(1), r], 1, 2, 14)
        for l in range(2, 15):
            if first_failure(ratios(B, l, (1, 2)), 2000) is not None:
                bad.append((name, l))
    check("Theorem 3(c): B_l = B_(l-1) + B_(l-2) with B_0 = 1 and B_1 = sqrt 2, sqrt 3, 5 sqrt 2, phi refines exactly"
          " at the levels 2..14 (n <= 2000)", bad, [])

    bad = []
    for r in (Fraction(5, 3), Fraction(8, 5), Fraction(2), Fraction(17, 4)):
        B = recursion([Fraction(1), r], 1, 2, 13)
        for l in range(2, 14):
            q = ratios(B, l, (1, 2))
            if first_failure(q, lcm(*(x.numerator for x in q))) is None:
                bad.append((r, l))
    check("Theorem 3(c): with the rational starts B_1 = 5/3, 8/5, 2, 17/4 every level 2..13 fails within one period"
          " (exact)", bad, [])

    B = recursion([Real.of(1), sqrt(3)], 1, 2, 40)
    errors = []
    for l in range(1, 41):
        rho = B[l] / B[l - 1]
        errors.append(rho - PHI if PHI.less(rho) else PHI - rho)
    check("Theorem 3(c): for B_1 = sqrt 3 the distance of B_l/B_(l-1) from phi shrinks at each step l <= 40 by more"
          " than the factor phi", all((errors[k + 1] * PHI).less(errors[k]) for k in range(39)), True)

    B = recursion([Real.of(1), sqrt(6) * Fraction(1, 2), sqrt(3)], 2, 3, 60)
    fails = [l for l in range(3, 17) if first_failure(ratios(B, l, (2, 3)), 2000) is not None]
    rho, plastic = B[60] / B[59], pair_scale(2, 3)
    distance = rho - plastic if plastic.less(rho) else plastic - rho
    check("Theorem 3(b): S = {2,3} with B = 1, sqrt(3/2), sqrt 3 and B_l = B_(l-2) + B_(l-3) refines exactly at the"
          " levels 3..16, and B_60/B_59 is within 10^-9 of the plastic number",
          (fails, distance.less(Fraction(1, 10 ** 9))), ([], True))

    bad = []
    half = sqrt(2) * Fraction(1, 2)
    for m in range(3, 13):
        family = [half.inverse(), 2, (1 - half).inverse()] + list(range(4, m + 1))
        ordered = all(float(a) < float(b) for a, b in zip(family, family[1:]))
        if first_failure(family, 3000) is not None or not ordered:
            bad.append(m)
    check("Theorem 3(d): for 3 <= m <= 12 a single level can be exact for {1..m}: B_m = 1 and B_(m-k) = 1/sqrt 2, 1/2,"
          " 1 - 1/sqrt 2, 1/4, ..., 1/m", bad, [])

    counts = {m: patterns(tuple(range(1, m + 1)), k, 2, order=False)[2] for m, k in ((3, 40), (4, 8), (5, 4))}
    check("Theorem 3(d): no pattern makes two consecutive levels exact for {1,2,3} with integer ratios up to 40,"
          " {1,2,3,4} up to 8 and {1,...,5} up to 4 (exact linear algebra)", counts, {3: 0, 4: 0, 5: 0})

    r = sqrt(2)
    B = [(1 + r) * Fraction(1, 3), (1 + 2 * r) * Fraction(1, 4), Real.of(1), r, 1 + r, 1 + 2 * r, 2 + 2 * r]
    exact_ratios = {4: [B[4] / B[3], B[4] / B[2], 3], 5: [B[5] / B[4], B[5] / B[3], 4], 6: [B[6] / B[5], 2, B[6] / B[2]]}
    fails = [l for l in (4, 5, 6) if first_failure(exact_ratios[l], 3000) is not None]
    increasing = all(a.less(b) for a, b in zip(B, B[1:]))
    check("Theorem 3(d): for {1,2,4} the scales (1+r)/3, (1+2r)/4, 1, r, 1+r, 1+2r, 2+2r with r = sqrt 2 are exact at"
          " the three levels 4, 5, 6", (fails, increasing), ([], True))
    check("Theorem 3(d): for {1,2,4} with integer ratios up to 12 no pattern reaches four consecutive levels",
          patterns((1, 2, 4), 12, 9)[4:], [0])

    longest = {S: len(patterns(S, 6, 20)) - 2 for S in combinations(range(1, 7), 3)}
    check("Theorem 3(b): for all 20 sets of three numbers in {1..6} and integer ratios up to 6 the number of"
          " consecutive exact levels is bounded, by at most 5", (len(longest), max(longest.values())), (20, 5))
    longest = {S: len(patterns(S, 4, 20)) - 2 for S in combinations(range(1, 7), 4)}
    check("Theorem 3(b): the same for all 15 sets of four numbers in {1..6} and integer ratios up to 4, by at most 2",
          (len(longest), max(longest.values())), (15, 2))


# ------------------------------------------------------------ Propositions 4 and 5

def readout_checks():
    bad = []
    for beta in (Fraction(5, 4), Fraction(3, 2), Fraction(2), Fraction(7, 3)):
        for x, y in combinations(range(0, 97), 2):
            a, b = Fraction(x, 48), Fraction(y, 48)
            l = 0
            while beta ** l * (b - a) < 1:
                l += 1
            for k in range(l, l + 4):
                if beta ** k * a // 1 >= beta ** k * b // 1:
                    bad.append((beta, a, b, k))
        for l in range(12):
            b = Fraction(999, 1000) / beta ** l
            if any(beta ** k * b // 1 for k in range(l + 1)):
                bad.append((beta, l))
    check("Proposition 4: for beta = 5/4, 3/2, 2, 7/3 and all a < b <= 2 with denominator 48 the first level with"
          " beta^l (b-a) >= 1 and the next three separate; 0 and 0.999 beta^-l agree up to level l", bad, [])

    def strings(beta, N):
        """Distinct readout strings on [0,1), read off at one point of every piece; also the floor sum."""
        powers = [Real.of(1)]
        for _ in range(N):
            powers.append(powers[-1] * beta)
        cuts = sorted(((powers[l].inverse() * m) for l in range(1, N + 1)
                       for m in range(1, powers[l].floor() + 1)), key=lambda c: c.lo)
        if any(a.hi >= b.lo for a, b in zip(cuts, cuts[1:])) or cuts[-1].hi >= 1 << Real.P:
            raise ArithmeticError("cut points not separated")
        ends = [Real.of(0)] + cuts + [Real.of(1)]
        seen = set()
        for a, b in zip(ends, ends[1:]):
            mid = Real.of(Fraction(a.hi + b.lo, 2 << Real.P))
            seen.add(tuple((p * mid).floor() for p in powers))
        return len(seen), 1 + sum(p.floor() for p in powers[1:])

    def lucas(n):
        a, b = 2, 1
        for _ in range(n):
            a, b = b, a + b
        return a

    counts = [strings(PHI, N) for N in range(1, 13)]
    check("Proposition 5: at the scale phi the number of strings for N = 1..12 is 1 + sum of floor(phi^l) and equals"
          " L_(N+2) - 2 - floor(N/2)", counts,
          [(lucas(N + 2) - 2 - N // 2,) * 2 for N in range(1, 13)])
    results = {}
    for name, beta, N in (("{1,3}", pair_scale(1, 3), 14), ("{2,3}", pair_scale(2, 3), 18),
                          ("{2,4}", pair_scale(2, 4), 14)):
        results[name] = all(a == b for a, b in (strings(beta, k) for k in range(1, N + 1)))
    check("Proposition 5: the floor sum also counts the strings at the scales of {1,3}, {2,3} and {2,4}, for N up to"
          " 14, 18 and 14", results, {"{1,3}": True, "{2,3}": True, "{2,4}": True})

    def radical(v, s, N):
        """Number of strings and upper bound at beta = v^(1/s), with 1, beta, ..., beta^(s-1) independent."""
        cuts, bound = set(), 1
        for l in range(1, N + 1):
            m = 1
            while Fraction(m) ** s < v ** l:
                cuts.add((Fraction(m) / v ** (l // s), l % s))
                m += 1
            bound += m - 1
        return 1 + len(cuts), bound

    first = {}
    for name, v, s in (("sqrt 2", 2, 2), ("3/2", Fraction(3, 2), 1), ("2", 2, 1), ("2^(1/3)", 2, 3)):
        pairs = [radical(Fraction(v), s, N) for N in range(1, 13)]
        first[name] = next(N for N, (a, b) in enumerate(pairs, 1) if a < b)
        if any((a < b) != (N >= first[name]) for N, (a, b) in enumerate(pairs, 1)):
            first[name] = None
    check("Proposition 5: at sqrt 2, 3/2, 2 and 2^(1/3) the bound is strict from N = 3, 3, 2, 4 on (N <= 12, exact)",
          first, {"sqrt 2": 3, "3/2": 3, "2": 2, "2^(1/3)": 4})


# ------------------------------------------------- largest gaps (section 7, computed only)

def largest_gaps(beta, last):
    """C_l for l = 1..last: largest gap between neighbours in {m beta^j <= beta^l, j <= l}, starting at 1."""
    shift = Real.P - 128
    powers = [(beta ** j).lo >> shift for j in range(last + 1)]
    powers[0] = 1 << 128
    points = sorted({x for p in powers for x in range(p, powers[-1] + 1, p)})
    out, worst, l = [], 0, 1
    for a, b in zip(points, points[1:]):
        worst = max(worst, b - a)
        while l <= last and b >= powers[l]:
            out.append(worst)
            l += 1
    return [Fraction(x, 1 << 128) for x in out]


def gap_checks():
    golden = largest_gaps(PHI, 26)
    bound = Fraction(((PHI ** 2) * Fraction(1, 3)).lo, 1 << Real.P)
    check("section 7: at the scale phi the largest gaps C_l, 2 <= l <= 26, stay below phi^2/3 = 0.872678 and reach"
          " 0.872676", (all(c < bound for c in golden[1:]), round(max(golden[1:]) * 10 ** 6)), (True, 872676))
    psi = largest_gaps(pair_scale(1, 3), 30)
    rho = largest_gaps(pair_scale(2, 3), 38)
    check("section 7: at the scale of {1,3} the largest gap for 2 <= l <= 30 is 0.999960, at the scale of {2,3} for"
          " 2 <= l <= 38 it is 0.985810 (computed values, no statement about larger l)",
          (round(max(psi[1:]) * 10 ** 6), round(max(rho[1:]) * 10 ** 6)), (999960, 985810))


def main():
    definition_checks()
    family_checks()
    uniform_checks()
    nonuniform_checks()
    readout_checks()
    gap_checks()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
