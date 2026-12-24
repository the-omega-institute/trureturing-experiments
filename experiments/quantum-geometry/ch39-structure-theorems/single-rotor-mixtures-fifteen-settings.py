#!/usr/bin/env python3
"""Replay of the finite evidence for single-rotor-mixtures-fifteen-settings.md.

Notation of the note
  q_i, q_ij      five basis settings and ten pair settings, unit vectors in R^4
  s_ij, r_ij     s_ij = q_i.q_j and r_ij = sqrt(2 + 2 s_ij) = |q_i + q_j|
  F(q)           sum over the ten pairs of b_ij r_ij - a_ij s_ij, for positive weights a_ij, b_ij
  D(y)           sum over the ten pairs of u_ij + b_ij^2/(2 u_ij), minus |y|^2/2, where
                 u_ij = a_ij + y_i y_j must be positive.  If sum y_i q_i = 0, then F(q) <= D(y).
  alpha*, beta*  dot products of the extremal configuration, ell = 2 lambda* the multiplier
  h_ij           target dot products of the five arithmetic nodes 0, 10^3, 10^6, 10^9, 10^12

Sections
  A  the constants, enclosed in rational intervals
  B  the mixture of five relabelled copies, and the critical point y*
  C  Certificate 1: F <= F(extremal configuration) for a_ij = ell, b_ij = 1
  D  the degree-16 polynomials
  E  the route through the aggregate D of the book
  F  the target table of the arithmetic nodes and a mixture of ten assignments
  G  Certificate 2: the lower bound for that table

Arithmetic.  Everything that a proof relies on is integer arithmetic.  Real numbers are enclosed
between integer multiples of 2^-192 (class R) or of 2^-48 (the searches), and every division is
rounded outwards.  Floating-point numbers only propose expansion points, scale factors, the order
of the subdivision and the coordinates of the ten assignments.  A bad proposal can make a check
fail.  It cannot make a false check pass.

Standard library only, no input, no random numbers.

Run:
    python3 experiments/quantum-geometry/ch39-structure-theorems/single-rotor-mixtures-fifteen-settings.py
"""

import sys
from fractions import Fraction as Fr
from itertools import product
from math import isqrt, sqrt

CHECKS = FAILS = 0


def check(claim, got, expected=True):
    global CHECKS, FAILS
    CHECKS += 1
    if got == expected:
        print("ok   " + claim, flush=True)
    else:
        FAILS += 1
        print("FAIL %s: got %s, expected %s" % (claim, got, expected), flush=True)


PAIRS = [(i, j) for i in range(5) for j in range(i + 1, 5)]


# ------------------------------------------------------------------ intervals of real numbers
P = 192
UNIT = 1 << P


class R:
    """The interval [lo, hi] of real numbers, in units of 2^-192.  Every operation encloses the exact result."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __add__(self, o):
        o = real(o)
        return R(self.lo + o.lo, self.hi + o.hi)

    def __neg__(self):
        return R(-self.hi, -self.lo)

    def __sub__(self, o):
        return self + (-real(o))

    def __rsub__(self, o):
        return real(o) - self

    def __mul__(self, o):
        o = real(o)
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return R(min(p) >> P, -(-max(p) >> P))

    def __truediv__(self, o):
        o = real(o)
        if o.hi < 0:
            return -self / -o
        if o.lo <= 0:
            raise ValueError("division by an interval that contains 0")
        return self * R((UNIT * UNIT) // o.hi, -(-UNIT * UNIT // o.lo))

    def __rtruediv__(self, o):
        return real(o) / self

    __radd__, __rmul__ = __add__, __mul__

    def sqrt(self):
        if self.lo < 0:
            raise ValueError("square root of an interval that is not positive")
        return R(isqrt(self.lo << P), isqrt(self.hi << P) + 1)

    def inside(self, a, b):
        """Is the whole interval strictly between the rational numbers a and b?"""
        return Fr(a) < Fr(self.lo, UNIT) and Fr(self.hi, UNIT) < Fr(b)

    def zero(self):
        """Is this an enclosure of 0 of width below 10^-40?"""
        return self.lo <= 0 <= self.hi and (self.hi - self.lo) * 10**40 < UNIT


def real(x):
    if isinstance(x, R):
        return x
    x = Fr(x)
    return R((x.numerator << P) // x.denominator, -(-(x.numerator << P) // x.denominator))


def widen(x, bound):
    e = real(bound).hi
    return R(x.lo - e, x.hi + e)


def total(terms):
    t = R(0, 0)
    for x in terms:
        t = t + x
    return t


def artanh(q):
    """artanh of a rational number with |q| <= 1/3."""
    square, power, t, k = Fr(q) ** 2, real(q), R(0, 0), 1
    square = real(square)
    while k < 2 * P:
        t = t + power / k
        power = power * square
        k += 2
    return widen(t, Fr(1, 2 ** (P - 4)))        # the tail is below 3^-(2P)


LOG2 = 2 * artanh(Fr(1, 3))


def log(x):
    """Natural logarithm of a positive rational number."""
    x, k = Fr(x), 0
    while x > Fr(4, 3):
        x, k = x / 2, k + 1
    while x < Fr(2, 3):
        x, k = x * 2, k - 1
    return LOG2 * k + 2 * artanh((x - 1) / (x + 1))


def log_interval(x):
    return R(log(Fr(x.lo, UNIT)).lo, log(Fr(x.hi, UNIT)).hi)


def arctan_inverse(n):
    t, k, power = R(0, 0), 1, Fr(1, n)
    while k < P:
        t = t + (power / k if k % 4 == 1 else -power / k)
        power /= n * n
        k += 2
    return widen(t, Fr(1, 2 ** (P - 4)))


# --------------------------------------------------------------------------- A, B  the constants
def chord(s):
    return (2 + 2 * s).sqrt()


def phi(alpha):
    beta = (1 + 3 * alpha).sqrt() / 2
    return 12 * alpha + 8 * beta + 6 * chord(alpha) + 4 * chord(beta) - 10 * real(2).sqrt()


class Constants:
    pass


def section_a():
    c = Constants()
    lo, hi = Fr(-333, 1000), Fr(0)
    ends = phi(real(lo)).hi < 0 < phi(real(hi)).lo
    for _ in range(170):
        mid = (lo + hi) / 2
        v = phi(real(mid))
        if v.hi < 0:
            lo = mid
        elif v.lo > 0:
            hi = mid
        else:
            break
    check("A: phi changes sign on [-1/3, 0]; its root alpha* is enclosed in an interval of width below 10^-45",
          ends and phi(real(lo)).hi < 0 < phi(real(hi)).lo and hi - lo < Fr(1, 10**45))
    c.al = R(real(lo).lo, real(hi).hi)
    c.be = (1 + 3 * c.al).sqrt() / 2
    c.ra, c.rb = chord(c.al), chord(c.be)
    c.ell = (4 * c.be / c.ra + 1 / c.rb) / (1 + 4 * c.be)
    c.delta = (3 * c.al + 2 * c.be) / 10
    c.top = 6 * (c.ra - c.ell * c.al) + 4 * (c.rb - c.ell * c.be)          # 20 H*
    c.c = real(Fr(1, 2)).sqrt()
    for name, x, digits in (("alpha*", c.al, "-0.20229662098167583963"), ("beta*", c.be, "0.31349247879932162780"),
                            ("lambda*", c.ell / 2, "0.35709360329967071393"),
                            ("H*", c.top / 20, "0.70165259630412285870"),
                            ("delta*", c.delta, "0.00200950946536157367")):
        d = Fr(digits)
        step = Fr(1, 10**20)
        check("A: %s = %s..." % (name, digits), x.inside(d, d + step) if d > 0 else x.inside(d - step, d))
    check("A: delta* = (4 beta*^2 + 2 beta* - 1)/10 = (1/sqrt2 - H*)/(2(1 + lambda*))",
          (c.delta - (4 * c.be * c.be + 2 * c.be - 1) / 10).zero()
          and (c.delta - (c.c - c.top / 20) / (2 + c.ell)).zero())
    check("A: the bracket of the book is strict, 0.0019089 < delta* < 0.0020776",
          c.delta.inside(Fr("0.0019089"), Fr("0.0020776")))
    bp = 3 / (8 * c.be)
    check("A: lambda* is the slope (6/r(alpha) + 4 beta'/r(beta))/(2(6 + 4 beta')) at alpha*",
          ((6 / c.ra + 4 * bp / c.rb) / (2 * (6 + 4 * bp)) - c.ell / 2).zero())
    simplex = 10 * (real(Fr(3, 2)).sqrt() + c.ell / 4)
    check("A: the regular simplex s_ij = -1/4 stays 6.759e-6 to 6.760e-6 below H*",
          ((c.top - simplex) / 20).inside(Fr("6.759e-6"), Fr("6.760e-6")))
    return c


def dot(x, y):
    return total(p * q for p, q in zip(x, y))


def unit(x):
    n = dot(x, x).sqrt()
    return [t / n for t in x]


def readings(q):
    """The ten numbers q_i.q_j and the twenty numbers q_i.q_ij, q_j.q_ij for normalised sums q_ij."""
    s, t = [], []
    for i, j in PAIRS:
        s.append(dot(q[i], q[j]))
        m = unit([x + y for x, y in zip(q[i], q[j])])
        t += [dot(q[i], m), dot(q[j], m)]
    return s, t


def section_b(c):
    w = ((1 - c.be * c.be) / 3).sqrt()
    base = [[c.be, w * x, w * y, w * z] for x, y, z in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]
    apex = [real(1), real(0), real(0), real(0)]
    s_mean, t_mean = [R(0, 0)] * 10, [R(0, 0)] * 20
    gram = True
    for k in range(5):
        rest = iter(base)
        q = [apex if i == k else next(rest) for i in range(5)]
        s, t = readings(q)
        gram &= all((x - (c.be if k in p else c.al)).zero() for x, p in zip(s, PAIRS))
        s_mean = [x + y / 5 for x, y in zip(s_mean, s)]
        t_mean = [x + y / 5 for x, y in zip(t_mean, t)]
    check("B: the five assignments have Gram matrices G_1, ..., G_5", gram)
    check("B: in the uniform mixture the ten pair probabilities exceed 1/2 by exactly delta*",
          all((x / 2 - c.delta).zero() for x in s_mean))
    check("B: the twenty other probabilities are below (1 + 1/sqrt2)/2 by exactly delta*",
          all(((c.c - x) / 2 - c.delta).zero() for x in t_mean))
    sigma2 = 1 / c.ra - c.ell
    check("B: sigma^2 = 1/r(alpha*) - 2 lambda* lies between 0.0774 and 0.0776",
          sigma2.inside(Fr("0.0774"), Fr("0.0776")))
    c.sigma = sigma2.sqrt()
    y = c.y = [4 * c.be * c.sigma] + [-c.sigma] * 4
    g = [[real(1) if i == j else (c.be if 0 in (i, j) else c.al) for j in range(5)] for i in range(5)]
    check("B: G_1 y* = 0", all(dot(row, y).zero() for row in g))
    check("B: u_ij(y*) = 1/r_ij for all ten pairs",
          all((c.ell + y[i] * y[j] - 1 / chord(g[i][j])).zero() for i, j in PAIRS))
    u = {p: c.ell + y[p[0]] * y[p[1]] for p in PAIRS}
    grad = []
    for k in range(5):
        grad.append(total((1 - 1 / (2 * u[min(k, j), max(k, j)] * u[min(k, j), max(k, j)])) * y[j]
                          for j in range(5) if j != k) - y[k])
    value = total(x + 1 / (2 * x) for x in u.values()) - dot(y, y) / 2
    check("B: grad D(y*) = 0 and D(y*) = 20 H*", all(x.zero() for x in grad) and (value - c.top).zero())


# ------------------------------------------------------------------------------- C  the searches
V, S = 24, 48                   # box corners are multiples of 2^-24, all other numbers of 2^-48
VONE, ONE = 1 << V, 1 << S


class Weights:
    """a_ij in [a0, a1]/2^48 and b_ij^2 in [b0, b1]/2^48.  cap bounds the square of the scale factor."""

    def __init__(self, a, b2, cap):
        self.a0 = [x.lo >> (P - S) for x in a]
        self.a1 = [-(-x.hi >> (P - S)) for x in a]
        self.b0 = [x.lo >> (P - S) for x in b2]
        self.b1 = [-(-x.hi >> (P - S)) for x in b2]
        self.cap = cap
        if any(y - x > 1 for x, y in zip(self.a0 + self.b0, self.a1 + self.b1)):
            raise ValueError("the weights must be known to one unit")
        room = min(self.a0) - int(cap * ONE) - 2
        if room <= 0:
            raise ValueError("the cap must stay below all a_ij")
        # Error of the gradient in below(), in units of 2^-48: four terms, and in each one u is off by less
        # than 2 units, b^2 by at most 1 unit, and three divisions are rounded.
        self.gerr = 4 * (2 * (max(self.b1) * ONE * ONE // room**3 + 1) + ONE * ONE // (2 * room * room) + 4)
        self.rough = [(i, j, self.a0[k] / ONE, self.b0[k] / ONE) for k, (i, j) in enumerate(PAIRS)]
        self.exact = [(i, j, self.a0[k], self.a1[k], self.b0[k], self.b1[k]) for k, (i, j) in enumerate(PAIRS)]


def scale_factor(w, v):
    """Floating-point minimiser of t -> D(sqrt(t) v) on (0, cap].  Any other value is allowed."""
    rows = [(v[i] * v[j], a, b) for i, j, a, b in w.rough]
    half = 0.5 * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2] + v[3] * v[3] + v[4] * v[4])
    lo, hi, t = 0.0, w.cap, 0.3 * w.cap
    for _ in range(6):
        g, h = -half, 0.0
        for x, a, b in rows:
            u = a + t * x
            q = b / (u * u)
            g += x * (1 - 0.5 * q)
            h += x * x * q / u
        if g > 0:
            hi = t
        else:
            lo = t
        s = t - g / h if h > 0 else hi
        if not lo < s < hi:
            s = 0.5 * (lo + hi)
        if abs(s - t) < 1e-4 * t:
            return s
        t = s
    return t


def majorant(w, lo, hi, first):
    """Integers m[k] and off[k,l], k < l, such that for every y in the box [lo, hi] and all real e_k
        e^T (Hessian of D at y) e  <=  sum m[k] e_k^2 / (2 * 2^48)  +  sum_{k<l} off[k,l] e_k e_l / 2^48,
    where e_k = 0 for k < first.  Requires |y_i y_j| <= cap on the box."""
    m = [-2 * ONE] * 5
    off = {}
    for i, j, a0, a1, b0, b1 in w.exact:
        a, b, c, d = lo[i], hi[i], lo[j], hi[j]
        ac, ad, bc, bd = a * c, a * d, b * c, b * d
        cube = b1 << (3 * S)
        ti = tj = 0
        for p, yi, yj in ((ac, a, c), (ad, a, d), (bc, b, c), (bd, b, d)):
            u = a0 + (p >> S)
            q = cube // (u * u * u) + 1                      # b^2/u^3, rounded up
            x = q * yj * yj
            if x > ti:
                ti = x
            x = q * yi * yi
            if x > tj:
                tj = x
        m[i] += (ti >> (2 * S - 1)) + 1
        m[j] += (tj >> (2 * S - 1)) + 1
        if i >= first:
            pl, ph = min(ac, ad, bc, bd) >> S, (max(ac, ad, bc, bd) >> S) + 1
            hl = -((b1 * (a1 - pl) << (2 * S)) // (2 * (a0 + pl) ** 3)) - 1
            hh = -((b0 * (a0 - ph) << (2 * S)) // (2 * (a1 + ph) ** 3))
            off[i, j] = 2 * ONE + hl + hh
            m[i] += hh - hl
            m[j] += hh - hl
    return m, off


def positive_definite(a, b, c, d, e, f, g, h, i, j):
    """Exact test of the symmetric integer matrix with rows (a b c d), (. e f g), (. . h i), (. . . j)."""
    if a <= 0:
        return False
    e, f, g = a * e - b * b, a * f - b * c, a * g - b * d
    if e <= 0:
        return False
    h, i, j = a * h - c * c, a * i - c * d, a * j - d * d
    h, i, j = e * h - f * f, e * i - f * g, e * j - g * g
    return h > 0 and h * j > i * i


def below(w, l, h, target):
    """Test A: is D(rho v) < target proved for all v in the box, with one factor rho?  Also a side to bisect."""
    rho = int(sqrt(scale_factor(w, [(x + y) / (2.0 * VONE) for x, y in zip(l, h)])) * VONE)
    lo, hi = [rho * x for x in l], [rho * x for x in h]
    y = [(p + q) >> 1 for p, q in zip(lo, hi)]
    value, grad = 0, [-t for t in y]
    for i, j, a0, a1, b0, b1 in w.exact:
        p = y[i] * y[j] >> S
        u = a0 + p
        q = (b1 << (2 * S)) // (2 * u)
        value += a1 + p + 1 + (q >> S) + 1
        z = ONE - q // u
        grad[i] += z * y[j] >> S
        grad[j] += z * y[i] >> S
    value -= sum(t * t for t in y) >> (S + 1)
    gap, square, side, best = target - 1 - value, 0, 0, -1
    for k in (1, 2, 3, 4):
        r = hi[k] - y[k]
        g = abs(grad[k]) + w.gerr
        gap -= (g * r >> S) + 1
        square += r * r
        r *= 2 * g + r
        if r > best:
            side, best = k, r
    if gap <= 0:
        return False, side
    twice = (gap << (2 * S + 2)) // square                   # 2 Lambda = 4 gap/square
    m, o = majorant(w, lo, hi, 1)
    return positive_definite(twice - m[1], -o[1, 2], -o[1, 3], -o[1, 4], twice - m[2], -o[2, 3], -o[2, 4],
                             twice - m[3], -o[3, 4], twice - m[4]), side


def near_critical(c, w):
    """Test B: concavity around y* on the hyperplane 2 y_1 - y_2 - y_3 - y_4 - y_5 = const."""
    ylo = [x.lo >> (P - S) for x in c.y]
    yhi = [-(-x.hi >> (P - S)) for x in c.y]
    nlo = 2 * ylo[0] - sum(yhi[1:])
    nhi = 2 * yhi[0] - sum(ylo[1:])
    v = [VONE] + [-round(VONE / (4 * c.be.lo / UNIT))] * 4

    def test(l, h):
        if max(abs(l[k] + h[k] - 2 * v[k]) for k in (1, 2, 3, 4)) > VONE // 2:
            return False
        p, q = 2 * VONE - sum(h[1:]), 2 * VONE - sum(l[1:])                # 0 < p <= n.v <= q
        if p <= 0 or nlo <= 0:
            return False
        tlo, thi = nlo * VONE // q, -(-nhi * VONE // p)
        lo, hi = [], []
        for k in range(5):
            x = (l[k] * tlo, l[k] * thi, h[k] * tlo, h[k] * thi)
            lo.append(min(min(x) >> V, ylo[k]))
            hi.append(max(-(-max(x) >> V), yhi[k]))
        if max(abs(x) for x in lo + hi) ** 2 > int(w.cap * ONE) * ONE:
            return False
        m, o = majorant(w, lo, hi, 0)
        # substitute e_1 = (e_2 + e_3 + e_4 + e_5)/2 and multiply by 4
        def entry(i, j):
            if i == j:
                return -(4 * m[i] + 4 * o[0, i] + m[0])
            return -(4 * o[i, j] + 2 * o[0, i] + 2 * o[0, j] + m[0])
        return positive_definite(*[entry(i, j) for i in range(1, 5) for j in range(i, 5)])
    return test


def search(w, target, ordered, near=None, limit=None):
    """Cover the chart v_1 = 1, |v_k| <= 1 (with v_2 >= ... >= v_5 if ordered) by certified boxes.
    Returns (complete, number of boxes by test A, number of boxes by test B).  The search is not complete
    if a box of side 2^-24 passes neither test or if more than limit boxes are tried."""
    half = VONE // 2
    stack = [([VONE] + [half * (i - 2) for i in cell], [VONE] + [half * (i - 1) for i in cell])
             for cell in product(range(4), repeat=4)]
    done = close = tried = 0
    while stack:
        l, h = stack.pop()
        if ordered:
            top, meets = l[4], True
            for k in (3, 2, 1):
                top = max(top, l[k])
                meets = meets and top <= h[k]
            if not meets:
                continue
        tried += 1
        if limit and tried > limit:
            return False, done, close
        if near and near(l, h):
            close += 1
            continue
        ok, k = below(w, l, h, target)
        if ok:
            done += 1
            continue
        mid = (l[k] + h[k]) >> 1
        if not l[k] < mid < h[k]:
            return False, done, close
        a, b = h[:], l[:]
        a[k] = b[k] = mid
        stack += [(l, a), (b, h)]
    return True, done, close


def section_c(c):
    w = Weights([c.ell] * 10, [real(1)] * 10, 0.36)
    target = c.top.lo >> (P - S)
    ok, done, close = search(w, target, True, near_critical(c, w))
    check("C: Certificate 1, every ordered direction lies in a certified box (%d by test A, %d by test B)"
          % (done, close), ok)
    ok, _, _ = search(w, target - int(1.4e-4 * ONE), True, near_critical(c, w), 40000)
    check("C: with 20 H* - 1.4e-4 as target, below the regular simplex, the search fails", ok is False)
    # direct evaluation at explicit configurations, as a test of the formulas
    good = True
    seeds = [(1, 2, 0, -1), (3, -1, 1, 0), (0, 1, 4, 1), (-2, 1, 1, 3), (1, 0, -1, 5), (2, -3, 1, 1), (-1, -1, 2, 0)]
    for k in range(len(seeds)):
        q = [unit([real(x) for x in seeds[(k + i) % 7]]) for i in range(4)]
        t = [Fr(k + 1, 3), Fr(-2, 5), Fr(1, 2), Fr(-k, 7)]
        x = [total(t[i] * q[i][m] for i in range(4)) for m in range(4)]
        n = dot(x, x).sqrt()
        q.append([-z / n for z in x])                                      # t_1 q_1 + ... + t_4 q_4 + n q_5 = 0
        for size in (Fr(1, 10), Fr(1, 4)):
            y = [real(size * z) for z in t] + [n * size]
            f, d, defect = R(0, 0), dot(y, y) / -2, R(0, 0)
            for i, j in PAIRS:
                s = dot(q[i], q[j])
                r, u = chord(s), c.ell + y[i] * y[j]
                f, d = f + r - c.ell * s, d + u + 1 / (2 * u)
                defect = defect + u / 2 * (r - 1 / u) * (r - 1 / u)
            good &= (d - f - defect).zero() and f.hi < c.top.lo
    check("C: the identity D - F = sum u_ij (r_ij - b_ij/u_ij)^2/2 at 14 explicit configurations, all with F < 20 H*", good)


# ------------------------------------------------------------------------------ D  the polynomials
def p_mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def p_add(a, b, k=1):
    n = max(len(a), len(b))
    c = [(a[i] if i < len(a) else 0) + k * (b[i] if i < len(b) else 0) for i in range(n)]
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    return c


def p_divmod(a, b, p=None):
    """Quotient and remainder, over Q or over F_p."""
    a = [x % p for x in a] if p else [Fr(x) for x in a]
    b = [x % p for x in b] if p else [Fr(x) for x in b]
    while b[-1] == 0:
        b.pop()
    inv = pow(b[-1], -1, p) if p else 1 / b[-1]
    q = [0] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b):
        k = len(a) - len(b)
        f = a[-1] * inv % p if p else a[-1] * inv
        q[k] = f
        for i, x in enumerate(b):
            a[k + i] = (a[k + i] - f * x) % p if p else a[k + i] - f * x
        a.pop()
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return q, a or [0]


def irreducible_mod(f, p):
    """Rabin's test for a polynomial of degree 16 = 2^4 over F_p."""
    def power(k):                                           # x^(p^k) mod f
        t = [0, 1]
        for _ in range(k):
            base, r, e = t, [1], p
            while e:
                if e & 1:
                    r = p_divmod(p_mul(r, base), f, p)[1]
                base = p_divmod(p_mul(base, base), f, p)[1]
                e >>= 1
            t = r
        return t
    if f[-1] % p == 0 or p_add(power(16), [0, 1], -1) != [0]:
        return False
    a, b = f, [x % p for x in p_add(power(8), [0, 1], -1)]
    while b != [0]:
        a, b = b, p_divmod(a, b, p)[1]
    return len(a) == 1


def descartes(f, a, b):
    """Number of sign changes of (1+x)^n f((a + b x)/(1 + x)).  The value 1 means exactly one root in (a, b)."""
    n, out = len(f) - 1, [Fr(0)]
    for k, c in enumerate(f):
        term = [Fr(c)]
        for _ in range(k):
            term = p_mul(term, [Fr(a), Fr(b)])
        for _ in range(n - k):
            term = p_mul(term, [Fr(1), Fr(1)])
        out = p_add(out, term)
    signs = [x > 0 for x in out if x]
    return sum(x != y for x, y in zip(signs, signs[1:]))


POLY_BETA = [-76751, 226256, 547408, -392640, -2268704, -4774144, -3154176, 6114304, 14782720, 11993088, -1859584,
             -12845056, -13402112, -5242880, 3670016, 4194304, 1048576]
POLY_DELTA = [390625, -10625000, -452312500, 573425000, 5480753750, -3545165000, -4213250500, -22755400, 727654225,
              114416720, -43515504, -9850048, 1240928, 285440, -23296, -3072, 256]


def section_d(c):
    # norm of 8 b^2 + 4 b - 2 + 6 A + 2 C - 5 E with A^2 = (2 b^2 + 1)/3, C^2 = 2 + 2 b, E^2 = 2
    squares = {0: [Fr(1, 3), 0, Fr(2, 3)], 1: [2, 2], 2: [2]}
    norm = {(0, 0, 0): [Fr(1)]}
    for signs in product((1, -1), repeat=3):
        factor = {(0, 0, 0): [-2, 4, 8], (1, 0, 0): [6 * signs[0]], (0, 1, 0): [2 * signs[1]],
                  (0, 0, 1): [-5 * signs[2]]}
        new = {}
        for e, f in norm.items():
            for e2, f2 in factor.items():
                g = p_mul(f, f2)
                for k in range(3):
                    if e[k] and e2[k]:
                        g = p_mul(g, squares[k])
                key = tuple((x + y) % 2 for x, y in zip(e, e2))
                new[key] = p_add(new.get(key, [0]), g)
        norm = new
    rational = [k for k, f in norm.items() if f != [0]] == [(0, 0, 0)]
    f = norm[0, 0, 0]
    check("D: the norm of the equation for beta* is a rational multiple of the degree-16 polynomial P",
          rational and len(f) == 17 and [x * Fr(POLY_BETA[-1]) / f[-1] for x in f] == POLY_BETA)
    check("D: P(b) divides Q(4 b^2 + 2 b - 1), so Q(10 delta*) = 0",
          p_divmod(compose(POLY_DELTA, [-1, 2, 4]), POLY_BETA)[1], [0])
    check("D: P and Q are irreducible modulo 107",
          irreducible_mod(POLY_BETA, 107) and irreducible_mod(POLY_DELTA, 107))
    check("D: P has exactly one root in (3/10, 7/10) and Q exactly one in (0, 1/4)",
          (descartes(POLY_BETA, Fr(3, 10), Fr(7, 10)), descartes(POLY_DELTA, Fr(0), Fr(1, 4))), (1, 1))
    lo, hi = Fr("0.0200950946536157367"), Fr("0.0200950946536157368")
    value = [sum(x * t**k for k, x in enumerate(POLY_DELTA)) for t in (lo, hi)]
    check("D: Q changes sign between 0.0200950946536157367 and 0.0200950946536157368, and 10 delta* lies there",
          value[0] * value[1] < 0 and (10 * c.delta).inside(lo, hi))


def compose(f, g):
    out = [0]
    for x in reversed(f):
        out = p_add(p_mul(out, g), [x])
    return out


# -------------------------------------------------------------------------- E  the aggregate route
def section_e(c):
    p, q = Fr(185, 1000), Fr(217, 1000)
    cross = real((1 - 2 * p) * (1 - q) / 6).sqrt()
    root2 = real(2).sqrt()
    agg = total(k * (chord(real(s)) - root2) * (chord(real(s)) - root2) for k, s in ((3, -p), (1, -q), (6, cross)))
    norm = 20 * (2 + 4 * root2)
    check("E: the rank-4 configuration with dots -0.185 (3 vectors), -0.217 (2 vectors) has aggregate below 0.29980",
          agg.inside(Fr("0.29979"), Fr("0.29980")))
    check("E: so the aggregate can give at most 0.0019578, which is below delta*",
          (agg / norm).hi < real(Fr("0.0019578")).lo and Fr("0.0019578") < Fr(c.delta.lo, UNIT))


# ----------------------------------------------------------------- F  the table of arithmetic nodes
BERNOULLI = [Fr(1, 6), Fr(-1, 30), Fr(1, 42), Fr(-1, 30), Fr(5, 66), Fr(-691, 2730), Fr(7, 6), Fr(-3617, 510),
             Fr(43867, 798), Fr(-174611, 330), Fr(854513, 138), Fr(-236364091, 2730)]


def jet_mul(a, b):
    return [a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[0] * b[2] + a[1] * b[1] + a[2] * b[0]]


def zeta_jet():
    """zeta(1/2), zeta'(1/2), zeta''(1/2)/2 by Euler-Maclaurin summation, all as functions of t = s - 1/2."""
    n, terms = 40, 12
    logs = [None, R(0, 0)]
    for k in range(2, n + 1):
        logs.append(logs[-1] + 2 * artanh(Fr(1, 2 * k - 1)))

    def power(k):                                                          # k^(-1/2-t)
        r = 1 / real(k).sqrt()
        return [r, -(r * logs[k]), r * logs[k] * logs[k] / 2]
    jets = [power(k) for k in range(1, n)]
    top = power(n)
    jets.append([x / 2 for x in top])
    jets.append(jet_mul([n * x for x in top], [real(-2), real(-4), real(-8)]))         # n^(1-s)/(s-1)
    rising, factorial = [real(Fr(1, 2)), real(1), R(0, 0)], 2                           # (s)_(2k-1), (2k)!
    for k in range(1, terms + 1):
        coefficient = BERNOULLI[k - 1] / factorial / Fr(n) ** (2 * k - 1)
        jets.append([coefficient * x for x in jet_mul(rising, top)])
        for m in (2 * k - 1, 2 * k):
            rising = jet_mul(rising, [real(Fr(1, 2) + m), real(1), R(0, 0)])
        factorial *= (2 * k + 1) * (2 * k + 2)
    # On |t| <= 1/2 the remainder is at most |B_2K| n^(1-2K)/(2K-1); Cauchy's estimate multiplies by 2^m.
    bound = abs(BERNOULLI[terms - 1]) / Fr(n) ** (2 * terms - 1) / (2 * terms - 1)
    return [widen(total(j[m] for j in jets), bound * 2**m) for m in range(3)]


def digamma(t, shift):
    """psi(t) for a positive rational t, from the asymptotic series at t + shift."""
    z = t + shift
    series = -1 / (2 * z) - sum(b / (2 * k + 2) / z ** (2 * k + 2) for k, b in enumerate(BERNOULLI[:11]))
    return widen(log(z) + series - sum(1 / (t + k) for k in range(shift)), abs(BERNOULLI[11]) / 24 / z**24)


def trigamma(t, shift):
    z = t + shift
    series = 1 / z + 1 / (2 * z * z) + sum(b / z ** (2 * k + 3) for k, b in enumerate(BERNOULLI[:11]))
    return widen(real(series + sum(1 / (t + k) ** 2 for k in range(shift))), abs(BERNOULLI[11]) / z**25)


def node_table():
    """Enclosures of the ten numbers h_ij, and of xi'(1/2)/xi(1/2), which is 0."""
    log_pi = log_interval(16 * arctan_inverse(5) - 4 * arctan_inverse(239))
    z = zeta_jet()
    slope = z[1] / z[0]
    centre = slope + digamma(Fr(1, 4), 30) / 2 - log_pi / 2
    double = [2 * z[2] / z[0] - slope * slope + trigamma(Fr(1, 4), 30) / 4 - 8]                 # the numbers 2 L(x)
    xs = (0, 10**3, 10**6, 10**9, 10**12)
    for x in xs[1:]:
        s = x + Fr(1, 2)
        e = 1 / s + 1 / (s - 1) - log_pi / 2 + digamma(s / 2, 0) / 2
        double.append(widen(e, Fr(1, 2 ** (P - 2))) / x)                    # |zeta'/zeta(s)| < 2^(3-s)
    h = [(xs[i] * double[i] + xs[j] * double[j]) / ((xs[i] + xs[j]) * (double[i] * double[j]).sqrt()) for i, j in PAIRS]
    return h, centre, double[0] / 2


# The multipliers a_ij and b_ij times 10^12, pairs in the order 12, 13, 14, 15, 23, 24, 25, 34, 35, 45.
SCALE = 10**12
DUAL_A = (24466789190, 26871973235, 26872084859, 26707162026, 26483290036, 27048310422, 26876903939, 25765279279,
          25937862689, 25373786792)
DUAL_B = (34530106804, 37712729725, 37707801794, 37473814585, 37159486377, 37958166435, 37715011056, 36285102717,
          36529864357, 35726194917)
# The mixture: weight times 10^10, and 10^4 times an approximate critical point y of D for the weights 19 a_ij, 19 b_ij.
MIXTURE = (
    (595211772, (-2164, -2154, -2359, -2423, 2998)),
    (1720763944, (-2651, 3031, -2135, -2086, -2110)),
    (1261949303, (2583, -2487, -2260, 2490, -2294)),
    (655227369, (-2151, -2141, -2377, 2999, -2428)),
    (1341501614, (-2488, 2584, -2271, 2488, -2280)),
    (1244492120, (3030, -2654, -2109, -2099, -2123)),
    (617316149, (2580, -2500, -2256, -2280, 2498)),
    (717294078, (-2500, 2581, -2266, -2267, 2496)),
    (1400667102, (-2164, -2194, 2992, -2387, -2375)),
    (445576549, (2588, -2520, 2487, -2253, -2261)),
)
LOWER, UPPER = Fr("0.001785395"), Fr("0.001785396")


def solve(m, r):
    """Gaussian elimination in floating point."""
    n = len(r)
    m = [row[:] + [x] for row, x in zip(m, r)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(m[i][k]))
        m[k], m[p] = m[p], m[k]
        for i in range(k + 1, n):
            f = m[i][k] / m[k][k]
            m[i] = [x - f * y for x, y in zip(m[i], m[k])]
    x = [0.0] * n
    for k in reversed(range(n)):
        x[k] = (m[k][n] - sum(m[k][j] * x[j] for j in range(k + 1, n))) / m[k][k]
    return x


def assignment(y):
    """Five unit vectors at the critical point of D near y, for the weights 19 a_ij and 19 b_ij.  Floating point."""
    a, b2 = [19 * x / SCALE for x in DUAL_A], [(19 * x / SCALE) ** 2 for x in DUAL_B]
    y = [x * 1e-4 for x in y]
    for _ in range(8):                                                      # Newton steps for grad D = 0
        g, m = [-x for x in y], [[-1.0 if i == j else 0.0 for j in range(5)] for i in range(5)]
        for k, (i, j) in enumerate(PAIRS):
            u = a[k] + y[i] * y[j]
            z = 1 - b2[k] / (2 * u * u)
            g[i] += z * y[j]
            g[j] += z * y[i]
            m[i][j] = m[j][i] = z + b2[k] * y[i] * y[j] / u**3
            m[i][i] += b2[k] * y[j] ** 2 / u**3
            m[j][j] += b2[k] * y[i] ** 2 / u**3
        y = [p - q for p, q in zip(y, solve(m, g))]
    gram = [[1.0] * 5 for _ in range(5)]
    for k, (i, j) in enumerate(PAIRS):
        gram[i][j] = gram[j][i] = b2[k] / (2 * (a[k] + y[i] * y[j]) ** 2) - 1
    last = max(range(5), key=lambda i: abs(y[i]))
    rest = [i for i in range(5) if i != last]
    q = [None] * 5
    for n, i in enumerate(rest):                                            # Cholesky factorisation
        row = [0.0] * 4
        for m, j in enumerate(rest[:n]):
            row[m] = (gram[i][j] - sum(row[t] * q[j][t] for t in range(m))) / q[j][m]
        row[n] = sqrt(1 - sum(x * x for x in row))
        q[i] = row
    q[last] = [-sum(y[i] * q[i][t] for i in rest) / y[last] for t in range(4)]
    return [unit([real(Fr(x)) for x in row]) for row in q]


def section_f():
    h, centre, l0 = node_table()
    check("F: xi'(1/2) = 0 is reproduced to 30 digits", abs(centre.lo) * 10**30 < UNIT > abs(centre.hi) * 10**30)
    check("F: L(0) = xi''(1/2)/(2 xi(1/2)) = 0.0231049931...", l0.inside(Fr("0.0231049931"), Fr("0.0231049932")))
    theta = [((1 + x) / 2).sqrt() for x in h]
    aggregate = total((2 * x - real(2).sqrt()) * (2 * x - real(2).sqrt()) for x in theta)
    check("F: the sum of the h_ij and the aggregate D_xi agree with the digits printed in the book",
          total(h).inside(Fr("0.448710272053079"), Fr("0.448710272053080"))
          and aggregate.inside(Fr("0.031033094894010"), Fr("0.031033094894011")))
    s_mean, t_mean, one = [R(0, 0)] * 10, [R(0, 0)] * 20, 0
    for weight, y in MIXTURE:
        s, t = readings(assignment(y))
        w = Fr(weight, 10**10)
        one += w
        s_mean = [p + w * x for p, x in zip(s_mean, s)]
        t_mean = [p + w * x for p, x in zip(t_mean, t)]
    errors = [(x - y) / 2 for x, y in zip(s_mean, h)] + [(theta[k // 2] - x) / 2 for k, x in enumerate(t_mean)]
    check("F: the ten weights are positive and have sum 1", one == 1 and all(w > 0 for w, _ in MIXTURE))
    check("F: the mixture of ten assignments has all thirty errors between 0.001785395 and 0.001785396",
          all(e.inside(LOWER, UPPER) for e in errors))
    return h, theta


def section_g(h, theta):
    # two parameters: lambda = 71/200
    lam, bound = Fr(71, 200), Fr(701683, 10**6)
    ok, done, _ = search(Weights([real(2 * lam)] * 10, [real(1)] * 10, 0.36), real(20 * bound).lo >> (P - S), True)
    check("G: H(71/200) < 0.701683 (%d boxes)" % done, ok)
    value = (total(theta) / 10 - lam * total(h) / 10 - bound) / (2 * (1 + lam))
    check("G: with these two parameters the error is above 0.0017750", value.lo > real(Fr("0.0017750")).hi)
    # all thirty multipliers
    size = Fr(sum(DUAL_A) + 2 * sum(DUAL_B), SCALE)
    a, b = [Fr(x, SCALE) for x in DUAL_A], [Fr(x, SCALE) for x in DUAL_B]
    level = total(2 * b[k] * theta[k] - a[k] * h[k] for k in range(10)) - 2 * size * LOWER
    target = (19 * level).lo >> (P - S)
    index = {p: k for k, p in enumerate(PAIRS)}
    for p in range(5):
        order = [p] + [i for i in range(5) if i != p]
        ks = [index[min(order[i], order[j]), max(order[i], order[j])] for i, j in PAIRS]
        w = Weights([real(19 * a[k]) for k in ks], [real((19 * b[k]) ** 2) for k in ks], 0.24)
        ok, done, _ = search(w, target, False)
        check("G: Certificate 2, directions with largest coordinate number %d (%d boxes)" % (p + 1, done), ok)


def main():
    c = section_a()
    section_b(c)
    section_c(c)
    section_d(c)
    section_e(c)
    h, theta = section_f()
    section_g(h, theta)
    print("%d checks, %d failures" % (CHECKS, FAILS))
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()
