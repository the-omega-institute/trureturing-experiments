#!/usr/bin/env python3
"""Finite checks for the note on positive sixth-moment designs with eleven lines
(section 38.18 of Geometric Intuition for Quantum Computing).

A design is a finite set of lines R x_i in R^3 (|x_i| = 1) with weights w_i > 0 and
    sum_i w_i (x_i.y)^6 = |y|^6 / 7      for all y in R^3.
R denotes the eleven-line design of Reznick, Q the one with a fivefold axis from the
book, X the design obtained from R by the Gauss rule in the plane x1 = 0.

The note eleven-line-sixth-moment-designs.md proves which rational quadratic forms
carry R, how four coplanar lines can be exchanged, the circle of designs D_u through
R and X, the local dimension of the family, and the list of the designs with
coordinate sign symmetry.  This program recomputes the finite parts.

Arithmetic is exact (integers, fractions, a + b sqrt(d), Gaussian rationals, integers
modulo a prime) except in the checks whose label says "floating point".  No random
numbers are used.

Run from the repository root:
    python3 experiments/quantum-geometry/ch38-structure-theorems/eleven-line-sixth-moment-designs.py
The search for rational eleven-line designs covers integer vectors with entries up to
6.  The option --entries 8 extends it to 8 and then needs several minutes.
"""
import cmath
import math
import sys
from fractions import Fraction as Fr
from itertools import combinations, permutations, product
from math import comb, gcd

CHECKS = 0
FAILURES = 0


def check(label, got, expected=True):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label, flush=True)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected), flush=True)


# Small exact tools
class Surd:
    """a + b sqrt(d) with rational a, b; d = -1 gives the Gaussian rationals."""
    __slots__ = ("a", "b", "d")
    def __init__(self, a, b, d):
        self.a, self.b, self.d = Fr(a), Fr(b), d
    def of(self, o):
        return o if isinstance(o, Surd) else Surd(o, 0, self.d)
    def __add__(self, o):
        o = self.of(o)
        return Surd(self.a + o.a, self.b + o.b, self.d)
    __radd__ = __add__
    def __neg__(self):
        return Surd(-self.a, -self.b, self.d)
    def __sub__(self, o):
        return self + (-self.of(o))
    def __rsub__(self, o):
        return self.of(o) - self
    def __mul__(self, o):
        o = self.of(o)
        return Surd(self.a * o.a + self.d * self.b * o.b, self.a * o.b + self.b * o.a, self.d)
    __rmul__ = __mul__
    def conj(self):
        return Surd(self.a, -self.b, self.d)
    def __truediv__(self, o):
        o = self.of(o)
        n = o.a * o.a - o.d * o.b * o.b
        return self * Surd(o.a / n, -o.b / n, self.d)
    def __rtruediv__(self, o):
        return self.of(o) / self
    def __pow__(self, k):
        out = Surd(1, 0, self.d)
        for _ in range(k):
            out = out * self
        return out
    def __eq__(self, o):
        o = self.of(o)
        return self.a == o.a and self.b == o.b
    def __hash__(self):
        return hash((self.a, self.b))
    def __float__(self):
        return float(self.a) + float(self.b) * math.sqrt(self.d)
    def positive(self):
        a, b = self.a, self.b
        if a >= 0 and b >= 0:
            return a > 0 or b > 0
        if a <= 0 and b <= 0:
            return False
        return (a > 0) == (a * a > self.d * b * b)
    def __repr__(self):
        return "(%s + %s sqrt %d)" % (self.a, self.b, self.d)


def monomials(k):
    return [(a, b, k - a - b) for a in range(k + 1) for b in range(k - a + 1)]


MON6 = monomials(6)
MON3 = monomials(3)


def odd_factorial(n):
    return 1 if n <= 0 else n * odd_factorial(n - 2)


def moment(e):
    """Mean of x1^e1 x2^e2 x3^e3 over the unit sphere, for even total degree."""
    if any(c % 2 for c in e):
        return Fr(0)
    top = 1
    for c in e:
        top *= odd_factorial(c - 1)
    low = 1
    for j in range(sum(e) // 2):
        low *= 3 + 2 * j
    return Fr(top, low)


def dot(u, v, form=(1, 1, 1)):
    return sum(f * a * b for f, a, b in zip(form, u, v))


def power_coeffs(v, k):
    """Coefficients of (v.y)^k in the monomials of y."""
    return {(a, b, k - a - b): comb(k, a) * comb(k - a, b) * v[0] ** a * v[1] ** b * v[2] ** (k - a - b)
            for a in range(k + 1) for b in range(k - a + 1)}


def is_design(vectors, weights, form=(1, 1, 1)):
    """sum w (psi(v,y))^6 / psi(v)^3 = psi(y)^3 / 7 as polynomials in y."""
    total = dict.fromkeys(MON6, Fr(0))
    for v, w in zip(vectors, weights):
        scale = Fr(w) / dot(v, v, form) ** 3
        for e, c in power_coeffs([f * a for f, a in zip(form, v)], 6).items():
            total[e] += scale * c
    target = dict.fromkeys(MON6, Fr(0))
    for a, b, c in MON3:
        target[(2 * a, 2 * b, 2 * c)] = Fr(comb(3, a) * comb(3 - a, b), 7) * form[0] ** a * form[1] ** b * form[2] ** c
    return total == target


def connected(vectors, form=(1, 1, 1)):
    seen, stack = {0}, [0]
    while stack:
        i = stack.pop()
        for j in range(len(vectors)):
            if j not in seen and dot(vectors[i], vectors[j], form) != 0:
                seen.add(j)
                stack.append(j)
    return len(seen) == len(vectors)


def det3(u, v, w):
    return (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]))


def spans(vectors):
    return any(det3(*t) != 0 for t in combinations(vectors, 3))


# R in the frame 3x^2 + 3y^2 + z^2: the map diag(sqrt3, sqrt3, 1) sends these integer
# vectors to e1, e2, e3, (sqrt3,0,+-2), (0,sqrt3,+-2), (sqrt3,+-sqrt3,+-1).
FRAME = (3, 3, 1)
R_LINES = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 2), (1, 0, -2), (0, 1, 2), (0, 1, -2),
           (1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1)]
R_WEIGHTS = [Fr(1, 10), Fr(1, 10), Fr(2, 27)] + [Fr(49, 540)] * 8
C = Fr(2, 7)


# 1. Kernel, lower bound, criterion
def kernel_section():
    check("moments of x1^6, x1^4 x2^2, x1^2 x2^2 x3^2, x1^2, x1^2 x2^2 are 1/7, 1/35, 1/105, 1/3, 1/15",
          [moment(e) for e in [(6, 0, 0), (4, 2, 0), (2, 2, 2), (2, 0, 0), (2, 2, 0)]],
          [Fr(1, 7), Fr(1, 35), Fr(1, 105), Fr(1, 3), Fr(1, 15)])
    good = True
    for y in product(range(-1, 3), repeat=3):
        yy = dot(y, y)
        # (5/2) (x.y) (7 (x.y)^2 - 3 |x|^2 |y|^2) as a cubic form in x
        cubic = {e: Fr(35, 2) * c for e, c in power_coeffs(y, 3).items()}
        for k in range(3):
            for m in range(3):
                e = [0, 0, 0]
                e[k] += 1
                e[m] += 2
                cubic[tuple(e)] -= Fr(15, 2) * y[k] * yy
        for f in MON3:
            value = sum(c * moment(tuple(p + q for p, q in zip(e, f))) for e, c in cubic.items())
            good = good and value == y[0] ** f[0] * y[1] ** f[1] * y[2] ** f[2]
    check("K(x.y) = (5/2) z (7z^2-3) reproduces every cubic monomial (at 64 points y)", good)
    check("ten lines would need 49/9 non-orthogonal neighbours",
          (Fr(1, 3) * 10 - 1) / Fr(3, 7), Fr(49, 9))


def reznick_section():
    check("R is a design (exact identity in the frame 3x^2+3y^2+z^2)", is_design(R_LINES, R_WEIGHTS, FRAME))
    check("the weights of R sum to 1", sum(R_WEIGHTS), Fr(1))
    good = True
    for i, j in combinations(range(11), 2):
        ni, nj, c = (dot(R_LINES[a], R_LINES[b], FRAME) for a, b in ((i, i), (j, j), (i, j)))
        square = Fr(25 * c * c * (7 * c * c - 3 * ni * nj) ** 2, 4 * ni ** 3 * nj ** 3)
        good = good and square == (1 / R_WEIGHTS[i] - 10) * (1 / R_WEIGHTS[j] - 10)
    signs = [0] * 11
    kern = [[0] * 11 for _ in range(11)]
    for i in range(11):
        for j in range(11):
            if i != j:
                ni, nj, c = (dot(R_LINES[a], R_LINES[b], FRAME) for a, b in ((i, i), (j, j), (i, j)))
                h = c * (7 * c * c - 3 * ni * nj)
                kern[i][j] = (h > 0) - (h < 0)
    signs[2] = 1
    for j in range(11):
        if j != 2:
            signs[j] = -kern[2][j]
    good = good and all(kern[i][j] == -signs[i] * signs[j] for i, j in combinations(range(11), 2))
    check("K(x_i.x_j) = -beta_i beta_j with beta_i^2 = 1/w_i - 10 holds for R", good)
    check("the lines of R span and their non-orthogonality graph is connected",
          spans(R_LINES) and connected(R_LINES, FRAME))
    planes = set()
    for a, b in combinations(R_LINES, 2):
        planes.add(tuple(i for i in range(11) if det3(a, b, R_LINES[i]) == 0))
    check("the planes with at least four lines of R are x1 = 0 and x2 = 0, with four lines each",
          sorted(p for p in planes if len(p) >= 4), [(0, 2, 3, 4), (1, 2, 5, 6)])
    ok = True
    for axis in (0, 1):
        rest = [v for v in R_LINES if v[axis] != 0]
        ok = ok and len(rest) == 7 and spans(rest) and connected(rest, FRAME)
    check("the seven lines of R off either plane span and have a connected graph", ok)
    three = [(1, 1, 1), (1, 1, -1), (1, -1, 1)]
    check("the three lines (1,1,1), (1,1,-1), (1,-1,1) of the frame already span with a connected graph",
          ([[dot(a, b, FRAME) for b in three] for a in three], det3(*three) != 0),
          ([[7, 5, 1], [5, 7, -1], [1, -1, 7]], True))
    check("3x^2+3y^2+z^2 represents 7, but 7 d^2 with d odd is no sum of three squares modulo 8",
          (dot((1, 1, 1), (1, 1, 1), FRAME),
           {7 * d * d % 8 for d in (1, 3, 5, 7)} & {(a * a + b * b + c * c) % 8 for a in range(8) for b in range(8)
                                                    for c in range(8)}), (7, set()))
    check("a sum of three squares divisible by 4 has three even terms",
          all(a % 2 == b % 2 == c % 2 == 0 for a, b, c in product(range(4), repeat=3)
              if (a * a + b * b + c * c) % 4 == 0))


# 2. The exchange circle
def cos_multiples(x):
    """1, cos t, cos 2t, cos 3t from x = cos t."""
    return [1, x, 2 * x * x - 1, 4 * x * x * x - 3 * x]


def solve(matrix, rhs):
    n = len(matrix)
    a = [list(r) + [v] for r, v in zip(matrix, rhs)]
    for c in range(n):
        p = next(i for i in range(c, n) if a[i][c] != 0)
        a[c], a[p] = a[p], a[c]
        a[c] = [x / a[c][c] for x in a[c]]
        for i in range(n):
            if i != c and a[i][c] != 0:
                f = a[i][c]
                a[i] = [x - f * y for x, y in zip(a[i], a[c])]
    return [r[n] for r in a]


def companion_trace_moments(u):
    """Exact sums over the roots z of z^4 + c u z^3 - c z - u of w(z) z^m, where
    w(z) = 4/(47 - 7 (z^3 + z^-3)/2) = 8 z^3 / (94 z^3 - 7 z^6 - 7)."""
    one = Surd(1, 0, -1)
    low = [u, one * C, one * 0, u * (-C)]             # z^4 = u + c z - c u z^3
    def times_z(p):
        return [p[3] * low[0]] + [p[k - 1] + p[3] * low[k] for k in (1, 2, 3)]
    powers = [[one if k == 0 else one * 0 for k in range(4)]]
    for _ in range(9):
        powers.append(times_z(powers[-1]))
    def mult(p):                                      # matrix of multiplication by p, by columns
        cols = [p]
        for _ in range(3):
            cols.append(times_z(cols[-1]))
        return cols
    den = [94 * powers[3][k] - 7 * powers[6][k] - 7 * powers[0][k] for k in range(4)]
    cols = mult(den)
    g = solve([[cols[j][i] for j in range(4)] for i in range(4)], [8 * powers[3][k] for k in range(4)])
    out = []
    for m in range(4):
        q = mult(g)
        shifted = [q[0][k] for k in range(4)]
        for _ in range(m):
            shifted = times_z(shifted)
        mat = mult(shifted)
        out.append(sum((mat[k][k] for k in range(4)), one * 0))
    cube = mult(powers[3])
    return out, sum((cube[k][k] for k in range(4)), one * 0)


def quartic_roots(u):
    roots = [0.4 + 0.9j, -0.65 + 0.72j, -0.9 - 0.4j, 0.8 - 0.7j]
    for _ in range(200):
        for i in range(4):
            z = roots[i]
            v = z ** 4 + 2 * u * z ** 3 / 7 - 2 * z / 7 - u
            d = 1
            for j in range(4):
                if j != i:
                    d *= z - roots[j]
            roots[i] = z - v / d
    return roots


SQ3 = math.sqrt(3)
SEVEN = ([((1.0, 0.0, 0.0), 0.1)]
         + [(tuple(x / math.sqrt(7) for x in v), 49 / 540)
            for v in [(SQ3, 0, 2), (SQ3, 0, -2), (SQ3, SQ3, 1), (SQ3, SQ3, -1), (SQ3, -SQ3, 1), (SQ3, -SQ3, -1)]])


def residual(design):
    return max(abs(sum(w * x[0] ** e[0] * x[1] ** e[1] * x[2] ** e[2] for x, w in design) - float(moment(e)))
               for e in MON6)


def gauss_exchange(theta):
    """The four-line rule through (0, cos theta, sin theta), by three-point Gauss quadrature."""
    atoms = [(0.0, 0.1), (math.pi / 2, 2 / 27), (math.atan2(2, SQ3), 49 / 540), (math.atan2(-2, SQ3), 49 / 540)]
    base = theta - math.pi / 2
    pts = [(math.tan(a - base), w * math.cos(a - base) ** 6) for a, w in atoms]
    m = [sum(r * t ** k for t, r in pts) for k in range(7)]
    c0, c1, c2 = solve([[m[0], m[1], m[2]], [m[1], m[2], m[3]], [m[2], m[3], m[4]]], [-m[3], -m[4], -m[5]])
    q = (c2 * c2 - 3 * c1) / 9                        # three real roots by the trigonometric formula
    r = (2 * c2 ** 3 - 9 * c2 * c1 + 27 * c0) / 54
    phi = math.acos(max(-1.0, min(1.0, r / q ** 1.5)))
    tau = [-2 * math.sqrt(q) * math.cos((phi + 2 * math.pi * k) / 3) - c2 / 3 for k in range(3)]
    lam = solve([[1.0, 1.0, 1.0], tau, [t * t for t in tau]], m[:3])
    rule = [(base + math.atan(t), l * (1 + t * t) ** 3) for t, l in zip(tau, lam)]
    rule.append((theta, m[6] - sum(l * t ** 6 for t, l in zip(tau, lam))))
    return rule


def circle_section():
    x = Fr(-1, 7)                                     # cos 2 theta on (0, sqrt3, +-2)
    side = cos_multiples(x)
    mom = [Fr(1, 10) + (-1) ** m * Fr(2, 27) + Fr(49, 270) * side[m] for m in range(4)]
    check("the four lines of R in x1 = 0 have the moments (16/45)(1, 0, 0, 2/7) in z = exp(2 i theta)",
          mom, [Fr(16, 45), 0, 0, Fr(32, 315)])
    check("their weights are 4/(47 - 7 cos 6 theta)",
          [4 / (47 - 7 * v) for v in (Fr(1), Fr(-1), side[3])], [Fr(1, 10), Fr(2, 27), Fr(49, 540)])
    # The six lines (sqrt3 a, sqrt3 b, c) with a != 0, written (sqrt3, y, z) with y in sqrt3 Z: turn by 60 degrees.
    r3 = Surd(0, 1, 3)
    six = {(r3 * a, r3 * b * a, Surd(c * a, 0, 3)) for a, b, c in R_LINES if a and (b or c)}
    turned = {(p, y / 2 - r3 * z / 2, r3 * y / 2 + z / 2) for p, y, z in six}
    check("the turn by 60 degrees about e1 and x3 -> -x3 preserve the seven lines of R off x1 = 0",
          (len(six), turned == six, {(p, y, -z) for p, y, z in six} == six), (6, True, True))
    r11 = Surd(0, 1, 11)
    ok, mom = True, [0, 0, 0, 0]
    for sign in (1, -1):
        s = (15 - 3 * sign * r11) / 28
        w = Fr(4, 45) + sign * 4 * r11 / 1485
        cs = cos_multiples(2 * s - 1)
        t = 4 * s - 2                                 # z + 1/z = 2 cos 2 theta
        ok = ok and t * t - C * t - 2 == 0 and 4 / (47 - 7 * cs[3]) == w
        ok = ok and w.positive() and s.positive() and (1 - s).positive()
        mom = [a + 2 * w * v for a, v in zip(mom, cs)]
    check("X: s = (15 -+ 3 sqrt11)/28 solves z^4 - cz^3 - cz + 1 = 0, weights 4/45 +- 4 sqrt11/1485", ok)
    check("the four lines of X in x1 = 0 have the same four moments", mom, [Fr(16, 45), 0, 0, Fr(32, 315)])
    grid = range(-2, 3)
    check("(1-c^2)(1-ZW) + (Z-c)(W-c) = (1-cZ)(1-cW)",
          all((1 - C * C) * (1 - a * b) + (a - C) * (b - C) == (1 - C * a) * (1 - C * b) for a in grid for b in grid))
    units = []
    for p, q in [(1, 0), (0, 1), (2, 1), (3, 2), (4, 1), (5, 2), (1, 3), (-2, 1), (7, 4), (-3, 1), (6, 5), (-9, 2)]:
        n = Fr(p * p + q * q)
        units.append(Surd((p * p - q * q) / n, 2 * p * q / n, -1))
    good = traces = True
    for u in units:
        out, cube = companion_trace_moments(u)
        good = good and out == [Fr(16, 45), 0, 0, Fr(32, 315)]
        u3 = u * u * u
        traces = traces and cube == Fr(6, 7) - Fr(8, 343) * u3
    check("D_u: weights 4/(47-7cos6t) on the roots of z^4+cuz^3-cz-u give these moments (12 exact values of u)", good)
    check("sum of z^3 over the four lines of D_u is 6/7 - 8u^3/343 (same 12 values)", traces)
    worst, small, spread = 0.0, 1.0, 0.0
    for k in range(48):
        zs = quartic_roots(cmath.exp(2j * math.pi * (k + 0.3) / 48))
        spread = max(spread, max(abs(abs(z) - 1) for z in zs))
        lines = []
        for z in zs:
            t = cmath.phase(z) / 2
            lines.append(((0.0, math.cos(t), math.sin(t)), 4 / (47 - 7 * math.cos(6 * t))))
        small = min([small] + [abs(a - b) for a, b in combinations(zs, 2)])
        worst = max(worst, residual(SEVEN + lines))
    check("48 members D_u: four distinct lines, all 28 sextic moments (floating point, 1e-12)",
          (worst < 1e-12, spread < 1e-12, small > 0.5), (True, True, True))
    worst = 0.0
    for k in range(40):
        theta = math.pi * (k + 0.37) / 40
        rule = gauss_exchange(theta)
        us = []
        for t, w in rule:
            z = cmath.exp(2j * t)
            us.append(z * (z ** 3 - 2 / 7) / (1 - 2 * z ** 3 / 7))
            worst = max(worst, abs(w - 4 / (47 - 7 * math.cos(6 * t))))
        worst = max(worst, max(abs(a - us[-1]) for a in us))
    check("40 rules from Gauss quadrature through a given line are fibres of u (floating point, 1e-9)", worst < 1e-9)


def quartic_discriminant(a, b, c, d, e):
    return (256 * a ** 3 * e ** 3 - 192 * a * a * b * d * e * e - 128 * a * a * c * c * e * e
            + 144 * a * a * c * d * d * e - 27 * a * a * d ** 4 + 144 * a * b * b * c * e * e
            - 6 * a * b * b * d * d * e - 80 * a * b * c * c * d * e + 18 * a * b * c * d ** 3
            + 16 * a * c ** 4 * e - 4 * a * c ** 3 * d * d - 27 * b ** 4 * e * e + 18 * b ** 3 * c * d * e
            - 4 * b ** 3 * d ** 3 - 4 * b * b * c ** 3 * e + b * b * c * c * d * d)


def frame_rational_section():
    check("discriminant of z^4+cuz^3-cz-u is -432(49u^6+65438u^3+49)/117649 (9 values, degree 6)",
          all(quartic_discriminant(1, C * u, 0, -C, -u) == Fr(-432, 117649) * (49 * u ** 6 + 65438 * u ** 3 + 49)
              for u in range(-4, 5)))
    check("49U^2+65438U+49 has two real roots, distinct, nonzero and not of modulus 1, so six branch points",
          (65438 ** 2 > 4 * 49 ** 2, 49 + 65438 + 49 != 0, 49 - 65438 + 49 != 0), (True, True, True))
    check("a connected S_4 cover with 6 transposition branch points has genus 13",
          (-2 * 24 + 6 * 12 + 2) // 2, 13)
    # lines (0, sqrt3 a, b): z = (sqrt3 a + i b)^2/(3a^2+b^2) in Q(sqrt -3); compare the exact values of u
    bound, fibres = 200, {}
    def mul(p, q):
        return p[0] * q[0] - 3 * p[1] * q[1], p[0] * q[1] + p[1] * q[0]
    for a in range(bound + 1):
        for b in range(-bound, bound + 1):
            if gcd(a, b) != 1 or (a == 0 and b != 1):
                continue
            n = 3 * a * a + b * b
            z = (3 * a * a - b * b, 2 * a * b)
            z3 = mul(z, mul(z, z))
            top = mul(z, (7 * z3[0] - 2 * n ** 3, 7 * z3[1]))
            low = (7 * n ** 3 - 2 * z3[0], -2 * z3[1])
            num = mul(top, (low[0], -low[1]))
            den = n * (low[0] * low[0] + 3 * low[1] * low[1])
            g = gcd(gcd(num[0], num[1]), den)
            fibres.setdefault((num[0] // g, num[1] // g, den // g), []).append((a, b))
    full = sorted(k for k, v in fibres.items() if len(v) == 4)
    check("lines (0, sqrt3 a, b) with |a|,|b| <= 200: only u^3 = 1 has four of them in one D_u, no u has 2 or 3",
          (full, sorted({len(v) for v in fibres.values()})), ([(-1, -1, 2), (-1, 1, 2), (1, 0, 1)], [1, 4]))


def coplanar_section():
    """Coplanar lines: N - 7 is attained.  A sign-symmetric measure on the plane x1 = 0 is a measure
    in s = x2^2 on [0,1]; four moments of s fix its sextic contribution."""
    base = [Fr(16, 45), Fr(8, 45), Fr(2, 15), Fr(4, 35)]
    r_nodes = [(Fr(1), Fr(1, 10)), (Fr(0), Fr(2, 27)), (Fr(3, 7), Fr(49, 270))]
    check("R has the edge moments 16/45, 8/45, 2/15, 4/35",
          [sum(w * s ** k for s, w in r_nodes) for k in range(4)], base)
    eps = Fr(1, 100)
    extra = {12: [(Fr(1), 1)], 13: [(Fr(1), 1), (Fr(0), 1)], 14: [(Fr(1), 1), (Fr(1, 2), 2)],
             15: [(Fr(1), 1), (Fr(0), 1), (Fr(1, 2), 2)], 16: [(Fr(1), 1), (Fr(1, 2), 2), (Fr(1, 3), 2)],
             17: [(Fr(1), 1), (Fr(0), 1), (Fr(1, 2), 2), (Fr(1, 3), 2)]}
    ok = True
    for size, atoms in extra.items():
        m = [base[k] - sum(eps * s ** k for s, _ in atoms) for k in range(4)]
        det = m[0] * m[2] - m[1] ** 2
        c1 = (m[1] * m[2] - m[0] * m[3]) / det        # s^2 + c1 s + c0 orthogonal to 1 and s
        c0 = (m[1] * m[3] - m[2] ** 2) / det

        def q(s):
            return s * s + c1 * s + c0
        root = Surd(0, 1, c1 * c1 - 4 * c0)
        nodes = [(-c1 + root) / 2, (-c1 - root) / 2]
        w0 = (m[1] - m[0] * nodes[1]) / (nodes[0] - nodes[1])
        ok = ok and det > 0 and q(Fr(0)) > 0 and q(Fr(1)) > 0 and 0 < -c1 / 2 < 1 and root.d > 0
        ok = ok and w0.positive() and (m[0] - w0).positive() and all(q(s) != 0 for s, _ in atoms)
        ok = ok and all(w0 * nodes[0] ** k + (m[0] - w0) * nodes[1] ** k == m[k] for k in range(4))
        lines = 4 + sum(n for _, n in atoms)
        ok = ok and 7 + lines == size and lines == size - 7
    check("designs with N = 12, ..., 17 lines of which N - 7 lie in one plane", ok)


# 3. Local dimension: ranks modulo a prime
def rank_mod(rows, p):
    a = [[x % p for x in r] for r in rows]
    rank = 0
    for c in range(len(a[0])):
        q = next((i for i in range(rank, len(a)) if a[i][c]), None)
        if q is None:
            continue
        a[rank], a[q] = a[q], a[rank]
        inv = pow(a[rank][c], -1, p)
        a[rank] = [x * inv % p for x in a[rank]]
        for i in range(rank + 1, len(a)):
            f = a[i][c]
            if f:
                a[i] = [(x - f * y) % p for x, y in zip(a[i], a[rank])]
        rank += 1
    return rank


def differential_rows(vectors, coeffs, p):
    """Rows: derivatives of sum u_i (v_i.y)^6 in u_i and in the three entries of v_i."""
    rows = []
    for v, u in zip(vectors, coeffs):
        c6 = power_coeffs(v, 6)
        rows.append([c6[e] % p for e in MON6])
        c5 = power_coeffs(v, 5)
        for k in range(3):
            row = dict.fromkeys(MON6, 0)
            for e, c in c5.items():
                f = list(e)
                f[k] += 1
                row[tuple(f)] = 6 * u * c % p
            rows.append([row[e] for e in MON6])
    return rows


def sextic_sum(vectors, coeffs, p):
    total = dict.fromkeys(MON6, 0)
    for v, u in zip(vectors, coeffs):
        for e, c in power_coeffs(v, 6).items():
            total[e] = (total[e] + u * c) % p
    return total


def rank_section():
    p, r3 = 1000081, 35512
    prime = all(p % k for k in range(2, 1001))
    inv = [0] + [pow(k, -1, p) for k in range(1, 4000)]
    vectors = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (r3, 0, 2), (r3, 0, -2), (0, r3, 2), (0, r3, -2),
               (r3, r3, 1), (r3, r3, -1), (r3, -r3, 1), (r3, -r3, -1)]
    coeffs = [inv[10], inv[10], 2 * inv[27] % p] + [inv[3780]] * 8
    target = dict.fromkeys(MON6, 0)
    for a, b, c in MON3:
        target[(2 * a, 2 * b, 2 * c)] = comb(3, a) * comb(3 - a, b) * inv[7] % p
    check("modulo the prime 1000081 with sqrt3 = 35512: R satisfies the 28 equations",
          (prime, r3 * r3 % p, sextic_sum(vectors, coeffs, p) == target), (True, 3, True))
    rows = differential_rows(vectors, coeffs, p)
    check("the 28 x 44 matrix of derivatives at R has rank 28", rank_mod(rows, p), 28)
    # Tangent vectors: exchange circles in the planes x1 = 0 and x2 = 0, rotations, rescalings.
    # Along the circle dtheta/dphi = (53-28C)/(2(188-28C)) with C = cos 6 theta, and w = 4/(47-7C).
    def tangent(first):
        vec = [0] * 44
        other = 1 - first
        for i, v in enumerate(vectors):
            if v[first] != 0:
                continue
            x, z = v[other], v[2]
            n = (x * x + z * z) % p
            sq = ((x * x - z * z) % p, 2 * x * z % p)
            six = (1, 0)
            for _ in range(3):
                six = ((six[0] * sq[0] - six[1] * sq[1]) % p, (six[0] * sq[1] + six[1] * sq[0]) % p)
            n3 = pow(n, -3, p)
            cos6, sin6 = six[0] * n3 % p, six[1] * n3 % p
            rate = (53 - 28 * cos6) * pow(2 * (188 - 28 * cos6), -1, p) % p
            vec[4 * i] = -168 * sin6 * pow(47 - 7 * cos6, -2, p) * rate * n3 % p
            vec[4 * i + 1 + other] = -z * rate % p
            vec[4 * i + 3] = x * rate % p
        return vec
    exchange = [tangent(0), tangent(1)]
    turns = []
    for a, b in ((0, 1), (0, 2), (1, 2)):
        vec = [0] * 44
        for i, v in enumerate(vectors):
            vec[4 * i + 1 + a], vec[4 * i + 1 + b] = -v[b], v[a]
        turns.append(vec)
    scalings = []
    for i, v in enumerate(vectors):
        vec = [0] * 44
        vec[4 * i] = -6 * coeffs[i] % p
        vec[4 * i + 1:4 * i + 4] = v
        scalings.append(vec)
    every = exchange + turns + scalings
    killed = all(sum(c * rows[k][m] for k, c in enumerate(vec)) % p == 0 for vec in every for m in range(28))
    check("two exchange directions, 3 rotations and 11 rescalings span the kernel of dimension 16",
          (killed, rank_mod(every, p)), (True, 16))
    def act(g, vec):                                  # apply a signed permutation and renumber the lines
        out = [0] * 44
        for i, v in enumerate(vectors):
            image = [sum(a * b for a, b in zip(r, v)) % p for r in g]
            j, s = next((j, s) for j, w in enumerate(vectors) for s in (1, -1) if [s * x % p for x in w] == image)
            out[4 * j] = vec[4 * i]
            for k in range(3):
                out[4 * j + 1 + k] = s * sum(a * b for a, b in zip(g[k], vec[4 * i + 1:4 * i + 4])) % p
        return out
    def negative(vec):
        return [-x % p for x in vec]
    t1, t2 = ([x % p for x in vec] for vec in exchange)
    flips = [[[-1 if a == b == k else int(a == b) for b in range(3)] for a in range(3)] for k in range(3)]
    swap = [[0, 1, 0], [1, 0, 0], [0, 0, 1]]
    check("sign changes of x1, x2, x3 and the exchange of x1, x2 act on (T1,T2) as (T1,-T2), (-T1,T2), (-T1,-T2), (T2,T1)",
          [(act(g, t1), act(g, t2)) for g in flips + [swap]]
          == [(t1, negative(t2)), (negative(t1), t2), (negative(t1), negative(t2)), (t2, t1)])
    move = t2[4 * 2 + 1:4 * 2 + 4]                    # velocity of e3 on the second circle
    check("on the second circle e3 leaves the plane of e2 and (0,sqrt3,2) with nonzero speed",
          (t2[4 * 1 + 1:4 * 2] + t2[4 * 5 + 1:4 * 6], det3(vectors[1], move, vectors[5]) % p != 0), ([0] * 6, True))
    # The design with a fivefold axis: pole and two rings of five, squared heights (35 -+ 3 sqrt105)/140.
    s5, z5 = Surd(0, 1, 105), (35 - 3 * Surd(0, 1, 105)) / 140
    y5 = (35 + 3 * s5) / 140
    wu, wv = Fr(49, 108) - s5 / 324, Fr(49, 108) + s5 / 324
    axial = [Fr(5, 54) + wu * z5 ** m + wv * y5 ** m for m in range(4)]
    check("fivefold design: axial moments 1, 1/3, 1/5, 1/7 and equal squared ring amplitudes",
          (axial, wu ** 2 * z5 * (1 - z5) ** 5 == wv ** 2 * y5 * (1 - y5) ** 5),
          ([1, Fr(1, 3), Fr(1, 5), Fr(1, 7)], True))
    p, r105 = 1000121, 450689
    prime = all(p % k for k in range(2, 1001))
    red = lambda x: (x.a.numerator * pow(x.a.denominator, -1, p) + x.b.numerator * pow(x.b.denominator, -1, p) * r105) % p
    zeta = next(z for z in (pow(g, (p - 1) // 5, p) for g in range(2, 50)) if z != 1)
    root = {pow(x, 2, p): x for x in range(1, p // 2 + 1)}
    t1, t2 = root[red(z5 / (1 - z5))], root[red(y5 / (1 - y5))]
    ring = [(pow(zeta, k, p), pow(zeta, -k, p)) for k in range(5)]
    coeffs = [5 * pow(54, -1, p) % p] + [red(wu * (1 - z5) ** 3 / 5)] * 5 + [red(wv * (1 - y5) ** 3 / 5)] * 5
    target = dict.fromkeys(MON6, 0)                   # (4 s1 s2 + s3^2)^3 / 7 in complex coordinates
    for k in range(4):
        target[(k, k, 6 - 2 * k)] = comb(3, k) * 4 ** k * pow(7, -1, p) % p
    found = []
    for sign in (1, -1):
        vectors = [(0, 0, 1)] + [(a, b, t1) for a, b in ring] + [(a, b, sign * t2) for a, b in ring]
        if sextic_sum(vectors, coeffs, p) == target:
            found.append(rank_mod(differential_rows(vectors, coeffs, p), p))
    check("modulo the prime 1000121: the fivefold design satisfies the equations for one sign, with rank 28",
          (prime, r105 * r105 % p, found), (True, 105, [28]))


# 4. Designs with coordinate sign symmetry
def triangle_target(e):
    return moment(tuple(2 * c for c in e))


def triangle_exact(nodes):
    return all(sum(m * q[0] ** e[0] * q[1] ** e[1] * q[2] ** e[2] for q, m in nodes) == triangle_target(e)
               for e in MON3)


def orbit_lines(q):
    return 2 ** (sum(1 for c in q if c != 0) - 1)


def edge(i, j, p):
    """105 times the moment of p_i^2 p_j that the edge p_k = 0 must carry."""
    k = 3 - i - j
    return (3 * p[k] - p[i]) / p[k]


def vertex(i, p):
    """105 times the mass at p_i = 1 when each of its two edges is empty or has one node."""
    j, k = [m for m in range(3) if m != i]
    v = 15 - p[i] * p[i] / (p[j] * p[k])
    for a in (j, k):
        if edge(i, a, p) != 0:
            v -= edge(i, a, p) ** 2 / edge(a, i, p)
    return v


def q1(p):
    return (2 * p[0] ** 2 - 3 * p[0] * (p[1] + p[2]) + 9 * p[1] ** 2 - 24 * p[1] * p[2] + 9 * p[2] ** 2)


def sign_section():
    centre = (Fr(3, 7), Fr(3, 7), Fr(1, 7))
    nodes_r = [(centre, Fr(49, 135)), ((Fr(0), Fr(3, 7), Fr(4, 7)), Fr(49, 270)),
               ((Fr(3, 7), Fr(0), Fr(4, 7)), Fr(49, 270)), ((1, 0, 0), Fr(1, 10)), ((0, 1, 0), Fr(1, 10)),
               ((0, 0, 1), Fr(2, 27))]
    nodes_rr = [((Fr(3, 14), Fr(3, 14), Fr(4, 7)), Fr(49, 135)), ((Fr(1, 2), Fr(1, 2), Fr(0)), Fr(1, 5)),
                ((Fr(0), Fr(6, 7), Fr(1, 7)), Fr(49, 270)), ((Fr(6, 7), Fr(0), Fr(1, 7)), Fr(49, 270)),
                ((0, 0, 1), Fr(2, 27))]
    r11 = Surd(0, 1, 11)
    sm, sp = (15 - 3 * r11) / 28, (15 + 3 * r11) / 28
    nodes_x = [(centre, Fr(49, 135)), ((Fr(3, 7), Fr(0), Fr(4, 7)), Fr(49, 270)), ((1, 0, 0), Fr(1, 10)),
               ((0, sm, 1 - sm), Fr(8, 45) + 8 * r11 / 1485), ((0, sp, 1 - sp), Fr(8, 45) - 8 * r11 / 1485)]
    check("R, R' and X are exact cubic cubatures on the triangle with 11 lines each",
          [(triangle_exact(n), sum(orbit_lines(q) for q, _ in n)) for n in (nodes_r, nodes_rr, nodes_x)],
          [(True, 11)] * 3)
    # R' = R turned by 45 degrees: v = (sqrt3 a, sqrt3 b, c) goes to (sqrt3(a-b), sqrt3(a+b), sqrt2 c)/sqrt2
    turned = {}
    for (a, b, c), w in zip(R_LINES, R_WEIGHTS):
        x, y = a - b, a + b
        n = 2 * (3 * a * a + 3 * b * b + c * c)
        sign = next(s for s in (x, y, c) if s != 0)
        pattern = tuple(0 if s == 0 else (1 if s * sign > 0 else -1) for s in (x, y, c))
        turned.setdefault(((Fr(3 * x * x, n), Fr(3 * y * y, n), Fr(2 * c * c, n)), w), set()).add(pattern)
    want = {(q, m / orbit_lines(q)): orbit_lines(q) for q, m in nodes_rr}
    check("turning R by 45 degrees about e3 gives R' with its weights", {k: len(v) for k, v in turned.items()}, want)
    check("X has the irrational squared cosine (100 - 6 sqrt11)/196", (2 * sm - 1) ** 2, (100 - 6 * r11) / 196)
    pts = [(Fr(a), Fr(b), Fr(c)) for a, b, c in product(range(1, 9), repeat=3)]
    good = all(3 - p[i] ** 2 * p[j] / (p[0] * p[1] * p[2]) == edge(i, j, p)
               for p in pts for i, j in permutations(range(3), 2))
    check("edge moment: 3 - p_i^2 p_j/(p1 p2 p3) = (3 p_k - p_i)/p_k (512 points)", good)
    good = True
    for p in pts:
        if 0 not in (p[1] - 3 * p[2], 3 * p[1] - p[2]):
            direct = 15 - p[0] ** 2 / (p[1] * p[2]) - edge(0, 1, p) ** 2 / edge(1, 0, p) - edge(0, 2, p) ** 2 / edge(2, 0, p)
            good = good and direct == 4 * q1(p) / ((p[1] - 3 * p[2]) * (3 * p[1] - p[2]))
    check("vertex mass: 105 V_1 = 4 Q_1/((p2-3p3)(3p2-p3))", good)
    def swap(p):
        return (p[1], p[0], p[2])
    check("Q_1 - Q_2 = -7 (p1-p2)(p1+p2-3p3)",
          all(q1(p) - q1(swap(p)) == -7 * (p[0] - p[1]) * (p[0] + p[1] - 3 * p[2]) for p in pts))
    r21 = Surd(0, 1, 21)
    zeros = [(3, 3, 1), (3, 3, 8)] + [(Fr(3, 8) + s * 3 * r21 / 56, Fr(3, 8) - s * 3 * r21 / 56, Fr(1, 4)) for s in (1, -1)]
    check("the conics Q_1 = 0 and Q_2 = 0 meet in four points: (3,3,1), (3,3,8) and two over Q(sqrt21)",
          all(q1(z) == 0 and q1(swap(z)) == 0 for z in zeros))
    big, small = zeros[2][0], zeros[2][1]
    check("at the last two the smaller of p1, p2 is less than a third of the larger, so an edge moment is negative",
          ({zeros[3][0], zeros[3][1]} == {big, small}, small.positive(), (big - 3 * small).positive()),
          (True, True, True))
    # I = 2: values of F on quadratic monomials
    fval = {}
    for e in monomials(2):
        fval[e] = tuple(105 * triangle_target(tuple(a + (1 if m == k else 0) for m, a in enumerate(e))) for k in range(3))
    check("F(p1^2), F(p1p2), F(p1p3), F(p2p3) have the coefficients (15,3,3), (3,3,1), (3,1,3), (1,3,3)",
          [fval[e] for e in [(2, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)]], [(15, 3, 3), (3, 3, 1), (3, 1, 3), (1, 3, 3)])
    check("the last three are independent (determinant -28)", det3((3, 3, 1), (3, 1, 3), (1, 3, 3)), -28)
    ell = (1, 1, Fr(-4, 3))
    check("for l = p1 + p2 - 4p3/3: F(p1p3), F(p2p3), F(p3^2), F(p1^2), F(p2^2), F(p1p2)",
          [dot(fval[e], ell) for e in [(1, 0, 1), (0, 1, 1), (0, 0, 2), (2, 0, 0), (0, 2, 0), (1, 1, 0)]],
          [0, 0, -14, 14, 14, Fr(14, 3)])
    found = set()
    count = 0
    for n in range(3, 81):
        for a in range(1, n - 1):
            for b in range(a, n - a):
                c = n - a - b
                if gcd(gcd(a, b), c) != 1:
                    continue
                p = (Fr(a), Fr(b), Fr(c))
                count += 1
                e = {ij: edge(ij[0], ij[1], p) for ij in permutations(range(3), 2)}
                pairs = [(e[i, j], e[j, i]) for i, j in ((0, 1), (0, 2), (1, 2))]
                if not all((x > 0 and y > 0) or x == y == 0 for x, y in pairs):
                    continue
                v = [vertex(i, p) for i in range(3)]
                if min(v) < 0:
                    continue
                if 4 + 2 * sum(1 for x, _ in pairs if x > 0) + sum(1 for x in v if x > 0) == 11:
                    found.add(tuple(sorted((a, b, c))))
    check("one interior point with coordinates of denominator <= 80, at most one node per edge: 11 lines only for "
          "(3,3,1)/7 and (3,3,8)/14 (%d points)" % count, found, {(1, 3, 3), (3, 3, 8)})


# 5. Rational lines: the thirteen-line design and the search for eleven lines
def primitive_directions(bound):
    out = []
    for v in product(range(-bound, bound + 1), repeat=3):
        if any(v) and gcd(gcd(v[0], v[1]), v[2]) == 1 and next(c for c in v if c) > 0:
            out.append(v)
    return out


def largest_clique(adj):
    best = 0
    def grow(size, cand):
        nonlocal best
        best = max(best, size)
        while cand and size + len(cand) > best:
            v = min(cand)
            cand = cand - {v}
            grow(size + 1, cand & adj[v])
    grow(0, set(range(len(adj))))
    return best


def eleven_line_designs(bound, form):
    """All eleven-line designs whose lines are spanned by integer vectors with entries in
    [-bound, bound], in the frame of the diagonal form.  Method: section 9 of the note.
    Only designs containing an active line from the chosen representatives are listed."""
    dirs = primitive_directions(bound)
    n = len(dirs)
    norm = [dot(v, v, form) for v in dirs]
    big = (1 << 61) - 1
    h = []
    for i in range(n):
        a, b, c = (f * x for f, x in zip(form, dirs[i]))
        row = []
        for j, w in enumerate(dirs):
            g = a * w[0] + b * w[1] + c * w[2]
            row.append(g * (7 * g * g - 3 * norm[i] * norm[j]) if i != j else 0)
        h.append(row)
    zero = [{j for j in range(n) if j != i and h[i][j] == 0} for i in range(n)]
    need = 10 - largest_clique(zero)                  # active lines besides the chosen one
    assert need >= 2
    cache = {}
    inverse = []
    for row in h:
        inv = []
        for x in row:
            if x not in cache:
                cache[x] = pow(x, -1, big) if x else 0
            inv.append(cache[x])
        inverse.append(inv)
    index = {v: i for i, v in enumerate(dirs)}
    group = [(q, s) for q in permutations(range(3)) if all(form[q[k]] == form[k] for k in range(3))
             for s in product((1, -1), repeat=3)]
    def canonical(v):
        return v if next(c for c in v if c) > 0 else tuple(-c for c in v)
    solutions = set()
    for i in range(n):
        if min(index[canonical(tuple(dirs[i][q[k]] * s[k] for k in range(3)))] for q, s in group) != i:
            continue
        hi = h[i]
        classes = {}
        act = [j for j in range(n) if j != i and hi[j]]
        for pos, j in enumerate(act):
            hij, hj, vj = hi[j], h[j], inverse[j]
            for k in act[pos + 1:]:
                if hj[k] and (hij * hi[k] > 0) != (hj[k] > 0):
                    key = hij * hi[k] * vj[k] % big
                    if key in classes:
                        classes[key].append((j, k))
                    else:
                        classes[key] = [(j, k)]
        for pairs in classes.values():
            if len(pairs) < need * (need - 1) // 2:
                continue
            adj = {}
            for j, k in pairs:
                adj.setdefault(j, set()).add(k)
                adj.setdefault(k, set()).add(j)
            while True:
                weak = [j for j in adj if len(adj[j]) < need - 1]
                if not weak:
                    break
                for j in weak:
                    for k in adj.pop(j):
                        if k in adj:
                            adj[k].discard(j)
            if len(adj) < need:
                continue
            active = set(adj)
            for k in zero[i]:
                mates = zero[k] & active
                if len(mates) >= need:
                    adj[k] = mates | (zero[k] & zero[i])
                    for j in mates:
                        adj[j].add(k)
            for k in list(adj):
                adj[k] &= adj.keys()

            def cliques(chosen, cand):
                if len(chosen) == 10:
                    yield chosen
                    return
                if len(chosen) + len(cand) < 10:
                    return
                for v in sorted(cand):
                    yield from cliques(chosen + [v], {w for w in cand if w > v and w in adj[v]})
            for found in cliques([], set(adj)):
                solutions.add(tuple(sorted([i] + found)))
    designs = []
    for s in sorted(solutions):                       # weights from the criterion, then the exact identity
        i = next(k for k in s if any(h[k][j] for j in s))
        j, k = [j for j in s if h[i][j]][:2]
        square = Fr(-5 * h[i][j] * h[i][k], 2 * h[j][k])
        weights = [1 / (10 + (square if k == i else Fr(25 * h[i][k] ** 2, 4) / square) / norm[k] ** 3) for k in s]
        if is_design([dirs[k] for k in s], weights, form):
            designs.append([dirs[k] for k in s])
    return n, designs


def normalise(lines):
    return sorted(v if next(c for c in v if c) > 0 else tuple(-c for c in v) for v in lines)


def search_section(limit):
    thirteen = ([((1, 0, 0), Fr(2, 21)), ((0, 1, 0), Fr(2, 21)), ((0, 0, 1), Fr(2, 21))]
                + [(v, Fr(8, 105)) for v in [(1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1)]]
                + [(v, Fr(9, 140)) for v in [(1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1)]])
    check("the 13-line rational design with weights 2/21, 8/105, 9/140 is exact",
          is_design([v for v, _ in thirteen], [w for _, w in thirteen]))
    _, sols = eleven_line_designs(2, FRAME)
    check("search in the frame 3x^2+3y^2+z^2, entries <= 2: exactly R", [normalise(s) for s in sols], [normalise(R_LINES)])
    _, sols = eleven_line_designs(4, (1, 1, 3))
    check("search in the frame x^2+y^2+3z^2, entries <= 4: exactly R",
          [normalise(s) for s in sols], [normalise([reduce_vector((3 * a, 3 * b, c)) for a, b, c in R_LINES])])
    for form in [(1, 1, 2), (1, 1, 5), (1, 1, 7), (1, 2, 3), (1, 1, 15), (1, 3, 5), (1, 2, 5), (2, 3, 7)]:
        _, sols = eleven_line_designs(3, form)
        check("search in the frame %d,%d,%d, entries <= 3: none" % form, len(sols), 0)
    for bound in range(1, limit + 1):
        n, sols = eleven_line_designs(bound, (1, 1, 1))
        check("search in the standard frame, entries <= %d (%d directions): no 11-line design" % (bound, n), len(sols), 0)


def reduce_vector(v):
    g = gcd(gcd(v[0], v[1]), v[2])
    return tuple(c // g for c in v)


def main():
    limit = 6
    if len(sys.argv) == 3 and sys.argv[1] == "--entries":
        limit = int(sys.argv[2])
    elif len(sys.argv) != 1:
        sys.exit("usage: %s [--entries N]" % sys.argv[0])
    kernel_section()
    reznick_section()
    circle_section()
    frame_rational_section()
    coplanar_section()
    rank_section()
    sign_section()
    search_section(limit)
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
