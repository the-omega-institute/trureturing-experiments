"""Optimal additive clock on four stations with the direct reading fixed: exact replay.

Setting.  tau is a strictly increasing, strictly concave clock with tau(0) = 0.  Three positive spans
t1, t2, t3 of sum T give u_i = tau(t_i), W = tau(T), D = u1 + u2 + u3 - W and, for i = 1, 3,
B_i = u_i + tau(T - t_i) - W.  Positive additive legs l_i of sum W are compared with the clock on every
contiguous block.  With d_i = u_i - l_i the six block errors are
    d1, d2, d3, B3 - d3 (legs 1+2), B1 - d1 (legs 2+3), 0 (all three),     d1 + d2 + d3 = D.
Statement checked: the least maximum absolute error is R = max(D/3, B1/2, B3/2), attained by
d1 = min(B1, R), d3 = min(B3, R), d2 = D - d1 - d3.

What is computed (rational arithmetic only; standard library only):
 A. The affine partition.  Put D = 1.  R, d1, d3 are built by comparing the five linear forms
    D/3, B1/2, B3/2, B1, B3, so they are affine on every cell cut out by the lines on which two of the
    forms agree.  On the closed domain B1 <= D, B3 <= D, B1 + B3 >= D this arrangement has 13 vertices.
    All closed inequalities of the construction are affine on each cell, so checking them at the 13
    vertices proves them on the whole domain.  (The optimizer alone is affine on five larger regions with
    8 vertices, all among the 13; the page gives the count 13 without defining the partition.)
 B. The same optimum from an independent exact linear program, for two rational concave clocks.
 C. The entropy constants at gap ratios 1:2:1, including the excess T log 2 / (8M).
 D. A periodic physical-clock example at V = 3/5.  The page that names this program states the numbers
    V = 3/5 and 4787/2187 but does not define the example.  The definitions used here are printed.

No files, no network, no subprocess.  Last line: RESULT.  Exit status 0 only if every check passes."""
import sys
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm

FAILS = []


def check(name, ok, detail=''):
    print(('  ok    ' if ok else '  FAIL  ') + name + (('  [' + detail + ']') if detail else ''))
    if not ok:
        FAILS.append(name)


def control(name, holds):
    """`holds` is the truth value of an altered statement.  It has to be False."""
    print(('  ok    ' if not holds else '  FAIL  ') + 'control, altered statement is rejected: ' + name)
    if holds:
        FAILS.append('control: ' + name)


# ---------------------------------------------------------------------------------------------- A
print('A. Affine partition of the domain (D = 1, coordinates (B1, B3))')
# a linear form or a line is (c0, c1, c3): c0 + c1*B1 + c3*B3
FORMS = {'D/3': (F(1, 3), F(0), F(0)), 'B1/2': (F(0), F(1, 2), F(0)), 'B3/2': (F(0), F(0), F(1, 2)),
         'B1': (F(0), F(1), F(0)), 'B3': (F(0), F(0), F(1))}
EDGES = [(F(1), F(-1), F(0)), (F(1), F(0), F(-1)), (F(-1), F(1), F(1))]     # each is >= 0 on the domain


def value(form, p):
    return form[0] + form[1] * p[0] + form[2] * p[1]


def normal(line):
    lead = next(c for c in line[1:] if c != 0)
    return tuple(c / lead for c in line)


def partition_vertices(forms, edges):
    lines = {normal(e) for e in edges}
    for f, g in combinations(forms, 2):
        diff = tuple(a - b for a, b in zip(f, g))
        if diff[1] != 0 or diff[2] != 0:
            lines.add(normal(diff))
    points = set()
    for l, m in combinations(sorted(lines), 2):
        det = l[1] * m[2] - l[2] * m[1]
        if det == 0:
            continue
        p = ((l[2] * m[0] - l[0] * m[2]) / det, (l[0] * m[1] - l[1] * m[0]) / det)
        if all(value(e, p) >= 0 for e in edges):
            points.add(p)
    return sorted(points), len(lines)


def construction_ok(p, D=F(1), third=F(1, 3), half=F(1, 2)):
    """All closed inequalities used for the lower bound, the attainment and the leg signs."""
    B1, B3 = p
    R = max(third * D, half * B1, half * B3)
    d1, d3 = min(B1, R), min(B3, R)
    d2 = D - d1 - d3
    return (all(0 <= e <= R for e in (d1, d2, d3, B1 - d1, B3 - d3))      # five block errors in [0, R]
            and 3 * R >= D and 2 * R >= B1 and 2 * R >= B3                # R is at least each lower bound
            and 2 * R <= D                                                # used for d2 >= 0
            and d1 + d3 >= D - R and d1 + d3 >= min(B1, B3))              # d2 <= R and d2 <= D - min(B1, B3)


verts, nlines = partition_vertices(list(FORMS.values()), EDGES)
print('  vertices (%d lines): ' % nlines + ', '.join('(%s, %s)' % p for p in verts))
check('the arrangement has 13 vertices', len(verts) == 13, 'found %d' % len(verts))
for p in verts:
    B1, B3 = p
    R = max(F(1, 3), B1 / 2, B3 / 2)
    d1, d3 = min(B1, R), min(B3, R)
    check('vertex (%s, %s): R = %s, (d1, d2, d3) = (%s, %s, %s), two-leg errors (%s, %s)'
          % (B1, B3, R, d1, 1 - d1 - d3, d3, B3 - d3, B1 - d1), construction_ok(p))
no_b = partition_vertices([FORMS[k] for k in ('D/3', 'B1/2', 'B3/2')], EDGES)[0]
# the five regions on which (R, d1, d3) is one affine map: polygon, then the forms giving R, d1, d3
t, h1 = F(1, 3), F(1, 2)
REGIONS = [([(2 * t, t), (t, 2 * t), (2 * t, 2 * t)], ('D/3', 'D/3', 'D/3')),
           ([(2 * t, t), (F(1), F(0)), (F(1), h1)], ('B1/2', 'B1/2', 'B3')),
           ([(2 * t, t), (F(1), h1), (F(1), F(1)), (2 * t, 2 * t)], ('B1/2', 'B1/2', 'B1/2')),
           ([(t, 2 * t), (F(0), F(1)), (h1, F(1))], ('B3/2', 'B1', 'B3/2')),
           ([(t, 2 * t), (h1, F(1)), (F(1), F(1)), (2 * t, 2 * t)], ('B3/2', 'B3/2', 'B3/2'))]


def region_ok(poly, names):
    """at every corner the named forms are the maximum R and the minima d1, d3; affine, so on the polygon too"""
    ok = True
    for p in poly:
        at = {k: value(f, p) for k, f in FORMS.items()}
        R = max(at['D/3'], at['B1/2'], at['B3/2'])
        ok = ok and (at[names[0]], at[names[1]], at[names[2]]) == (R, min(at['B1'], R), min(at['B3'], R))
    return ok


area = lambda poly: abs(sum(p[0] * q[1] - q[0] * p[1] for p, q in zip(poly, poly[1:] + poly[:1]))) / 2
corners = {p for poly, _ in REGIONS for p in poly}
check('the optimizer (R, d1, d2, d3) alone is affine on five regions that fill the domain; they have 8 corners, all among the 13',
      all(region_ok(*r) for r in REGIONS) and sum(area(r[0]) for r in REGIONS) == F(1, 2) and len(corners) == 8
      and corners <= set(verts) and len({names for _, names in REGIONS}) == 5)
print('  for comparison: the three forms inside R alone give %d vertices; 13 is the count when all five forms are compared' % len(no_b))
control('13 vertices when B1 and B3 are left out of the comparison', len(no_b) == 13)
control('the construction with D/4 in place of D/3', all(construction_ok(p, third=F(1, 4)) for p in verts))
control('the construction with B_i/3 in place of B_i/2', all(construction_ok(p, half=F(1, 3)) for p in verts))

# ---------------------------------------------------------------------------------------------- B
print('B. Independent exact linear program on sample clocks')


def solve3(rows):
    """Cramer's rule for three equations a.x = b; None if singular."""
    (a, b, c), r = zip(*[(row[0:3]) for row in rows]), [row[3] for row in rows]
    det3 = lambda p, q, s: (p[0] * (q[1] * s[2] - q[2] * s[1]) - q[0] * (p[1] * s[2] - p[2] * s[1])
                            + s[0] * (p[1] * q[2] - p[2] * q[1]))
    det = det3(a, b, c)
    if det == 0:
        return None
    return det3(r, b, c) / det, det3(a, r, c) / det, det3(a, b, r) / det


def lp_optimum(D, B1, B3):
    """min E subject to |d1|, |d3|, |D-d1-d3|, |B1-d1|, |B3-d3| <= E, by enumeration of basic solutions."""
    rows = []                                         # c1*d1 + c3*d3 - E <= r
    for c1, c3, r in ((1, 0, 0), (0, 1, 0), (-1, -1, -D), (-1, 0, -B1), (0, -1, -B3)):
        rows.append((F(c1), F(c3), F(-1), F(r)))      # +(c1 d1 + c3 d3 - r) <= E
        rows.append((F(-c1), F(-c3), F(-1), F(-r)))
    best = None
    for tri in combinations(rows, 3):
        x = solve3(tri)
        if x and (best is None or x[2] < best) and all(a * x[0] + b * x[1] + c * x[2] <= r for a, b, c, r in rows):
            best = x[2]
    return best


def sample_ok(tau, spans, weight=F(1, 3)):
    t1, t2, t3 = spans
    T = t1 + t2 + t3
    u = [tau(t) for t in spans]
    W = tau(T)
    D, B1, B3 = sum(u) - W, u[0] + tau(T - t1) - W, u[2] + tau(T - t3) - W
    R = max(weight * D, B1 / 2, B3 / 2)
    d1, d3 = min(B1, R), min(B3, R)
    legs = (u[0] - d1, u[1] - (D - d1 - d3), u[2] - d3)
    blocks = [legs[0] - u[0], legs[1] - u[1], legs[2] - u[2],
              legs[0] + legs[1] - tau(t1 + t2), legs[1] + legs[2] - tau(t2 + t3), sum(legs) - W]
    order = (0 < B1 < min(D, u[0]) and 0 < B3 < min(D, u[2]) and B1 + B3 > D and D - B1 < u[1] and D - B3 < u[1])
    return (order and min(legs) > 0 and blocks[5] == 0 and max(abs(e) for e in blocks) == R
            and lp_optimum(D, B1, B3) == R)


# both clocks are strictly increasing and strictly concave on [0, 27], the range the spans use
CLOCKS = [('t/(1+t)', lambda t: t / (1 + t)), ('t(60-t)', lambda t: t * (60 - t))]
SPANS = [tuple(map(F, s)) for s in product((1, 2, 3, 5, 9), repeat=3)]
for name, tau in CLOCKS:
    good = sum(sample_ok(tau, s) for s in SPANS)
    active = set()
    for s in SPANS:
        T, u = sum(s), [tau(t) for t in s]
        D = sum(u) - tau(T)
        B1, B3 = u[0] + tau(T - s[0]) - tau(T), u[2] + tau(T - s[2]) - tau(T)
        active.add(max((D / 3, 'D/3'), (B1 / 2, 'B1/2'), (B3 / 2, 'B3/2'))[1])
    check('clock %s: formula = linear program, legs positive, direct reading exact, on %d span triples'
          % (name, len(SPANS)), good == len(SPANS), '%d of %d; active terms seen: %s' % (good, len(SPANS), sorted(active)))
control('the optimum with D/4 in place of D/3 on the same samples',
        all(sample_ok(tau, s, F(1, 4)) for _, tau in CLOCKS for s in SPANS))

# ---------------------------------------------------------------------------------------------- C
print('C. Constants at gap ratios 1:2:1 (unit T/(2M); numbers a*log 2 + b*log 3 are pairs (a, b))')


def positive(v):
    """sign test for a*log2 + b*log3 > 0 through integer powers"""
    a, b = v
    n = lcm(a.denominator, b.denominator)
    ea, eb = int(a * n), int(b * n)
    left = 2 ** max(ea, 0) * 3 ** max(eb, 0)
    right = 2 ** max(-ea, 0) * 3 ** max(-eb, 0)
    return left > right


add = lambda v, w: (v[0] + w[0], v[1] + w[1])
mul = lambda c, v: (c * v[0], c * v[1])
LOG = {F(1, 4): (F(-2), F(0)), F(1, 2): (F(-1), F(0)), F(3, 4): (F(-2), F(1))}     # log p
eta = lambda p: mul(-p, LOG[p])                                                    # -p log p
quarter, middle = F(1, 4), F(1, 2)
H = add(add(eta(quarter), eta(middle)), eta(quarter))
h = add(eta(quarter), eta(1 - quarter))
check('H = (3/2) log 2 and h(1/4) = 2 log 2 - (3/4) log 3', H == (F(3, 2), F(0)) and h == (F(2), F(-3, 4)))
check('H/3 > h(1/4)/2, so the first-order optimum is H/3 = (1/2) log 2', positive(add(mul(F(1, 3), H), mul(F(-1, 2), h))))
# legs proportional to the clock values u_i: d_i = D u_i / (u1+u2+u3), and u_i/(sum u) -> p_i
clock_prop = [mul(p, H) for p in (quarter, middle, quarter)]
two_leg = add(h, mul(F(-1), clock_prop[0]))
check('legs proportional to the clock values: the middle error (1/2)H is the largest',
      positive(add(clock_prop[1], mul(F(-1), two_leg))) and positive(add(clock_prop[1], mul(F(-1), clock_prop[0]))))
excess = add(clock_prop[1], mul(F(-1, 3), H))


def excess_is(den):
    """excess * T/(2M) == T log2/(den*M)"""
    return mul(F(1, 2), excess) == (F(1, den), F(0))


check('its excess over the optimum is T log 2/(8M)', excess_is(8))
time_prop = [eta(p) for p in (quarter, middle, quarter)]
check('legs proportional to the spans t_i instead: all three errors equal H/3, no first-order excess',
      all(e == mul(F(1, 3), H) for e in time_prop))
print('  BY HAND: D/3 carries four clock remainders and B_i/2 three, so the entropy bound has the factor max(4/3, 3/2) = 3/2.')
control('excess T log 2/(9M)', excess_is(9))

# ---------------------------------------------------------------------------------------------- D
print('D. Periodic physical-clock example at V = 3/5')
print('  definitions used here (the page gives none):')
print('    f(v) = 1 - sqrt(1 - v^2), F(z) = (f(V) - f(V - z))/f\'(V), speed deficits p = F^{-1}(w x), q = F^{-1}(w y);')
print('    (x, y) is one shared-height return of the exact periodic frontier with c = 1/3 (unit slopes, band width 1);')
print('    normalised linear projection Pi(w) = w^-2 * integral of (p - q) over one cell in cell time.')


def make_cell(b, c, flat):
    """Breakpoints (t, x, y): from (c,c) up to (b,b), unit tent on x, down to (c,c), then y = c while x dips to 0."""
    pts = [(F(0), c, c)]
    for dt, x, y in ((b - c, b, b), (F(1), b + 1, b), (F(1), b, b), (b - c, c, c), (c, F(0), c), (flat, F(0), c), (c, c, c)):
        pts.append((pts[-1][0] + dt, x, y))
    return pts


def integral_power(pts, coord, n):
    tot = F(0)
    for p, q in zip(pts, pts[1:]):
        dt, a, b = q[0] - p[0], p[coord], q[coord]
        # integral of a linear function's n-th power
        tot += dt * sum(a ** j * b ** (n - j) for j in range(n + 1)) / (n + 1)
    return tot


c = F(1, 3)
b = (F(1, 3) + c * c + 2 * c - F(2, 3) * c ** 3) / (1 - c * c)
cell = make_cell(b, c, 1 / c - c)
G = lambda n, pts=cell: integral_power(pts, 1, n) - integral_power(pts, 2, n)
check('cell: b = 11/9, duration 64/9, mass 400/81, gain 224/81 (page formulas for b, L, m, G at c = 1/3)',
      (b, cell[-1][0], integral_power(cell, 1, 1), G(2)) == (F(11, 9), F(64, 9), F(400, 81), F(224, 81))
      and cell[-1][0] == 2 * (b + 1) + 1 / c - c and G(2) == 2 * b + F(2, 3) - c - c ** 3 / 3)
check('cell: slopes at most one in absolute value',
      all(abs(q[i] - p[i]) <= q[0] - p[0] for p, q in zip(cell, cell[1:]) for i in (1, 2)))


def closes(pts):
    return integral_power(pts, 1, 1) == integral_power(pts, 2, 1)


check('exact proper-time discrepancy closes: integral of F(p) - F(q) = w * integral of (x - y) = 0', closes(cell))
control('closure when the flat return lasts 1/100 longer', closes(make_cell(b, c, 1 / c - c + F(1, 100))))

V = F(3, 5)
gamma_inv = F(4, 5)                                   # sqrt(1 - V^2)
check('sqrt(1 - V^2) = 4/5, f\'(V) = 3/4, f\'\'(V) = 125/64',
      gamma_inv ** 2 == 1 - V ** 2 and V / gamma_inv == F(3, 4) and 1 / gamma_inv ** 3 == F(125, 64))
# F^{-1}(y) = V - sqrt(1 - (4/5 + 3y/4)^2); check F(F^{-1}(y)) = y where the root is rational
ok = True
for co, si in ((F(4, 5), F(3, 5)), (F(12, 13), F(5, 13)), (F(15, 17), F(8, 17)), (F(24, 25), F(7, 25)), (F(35, 37), F(12, 37)), (F(1), F(0))):
    y = (co - gamma_inv) / F(3, 4)
    p = V - si                                        # V - p = si, sqrt(1 - si^2) = co
    ok = ok and co ** 2 + si ** 2 == 1 and ((1 - gamma_inv) - (1 - co)) / F(3, 4) == y and 0 <= p <= V and si ** 2 == 1 - (gamma_inv + F(3, 4) * y) ** 2
check('F(F^{-1}(y)) = y at six rational points of the unit circle; F(V) = 4/15', ok and (1 - gamma_inv) / F(3, 4) == F(4, 15))


def inverse_series(order):
    """a_1..a_order of F^{-1}(y) = sum a_n y^n.  With X = 5y, 5 F^{-1} = 3(1 - sqrt(1 - u)), u = 2X/3 + X^2/16."""
    u = [F(0)] * (order + 1)
    u[1], u[2] = F(2, 3), F(1, 16)
    out, power, coeff = [F(0)] * (order + 1), [F(1)] + [F(0)] * order, F(1, 2)
    for n in range(1, order + 1):
        power = [sum((power[i] * u[m - i] for i in range(m + 1)), F(0)) for m in range(order + 1)]
        out = [o + 3 * coeff * q for o, q in zip(out, power)]
        coeff *= F(2 * n - 1, 2 * n + 2)              # Taylor coefficients of 1 - sqrt(1-u), all positive
    return [F(0)] + [out[n] * F(5) ** (n - 1) for n in range(1, order + 1)]


N = 14
A = inverse_series(N)
# identity (V - p)^2 + (4/5 + 3y/4)^2 = 1 for the truncated series, coefficient by coefficient
sq = [sum(((V - A[0] if i == 0 else -A[i]) * (V - A[0] if m - i == 0 else -A[m - i]) for i in range(m + 1)), F(0)) for m in range(N + 1)]
rhs = [1 - gamma_inv ** 2, -2 * gamma_inv * F(3, 4), -F(9, 16)] + [F(0)] * (N - 2)
check('power series of F^{-1}: identity (V-p)^2 = 1-(4/5+3y/4)^2 through order %d, a1 = 1, a2 = f\'\'/(2f\') = 125/96, a3 = 625/288, all a_n > 0' % N,
      sq == rhs and A[1] == 1 and A[2] == F(125, 64) / (2 * F(3, 4)) == F(125, 96) and A[3] == F(625, 288) and all(a > 0 for a in A[1:]))
GN = [None, F(0)] + [G(n) for n in range(2, N + 1)]
# for every n >= 2: positive phase 2*int_0^1((b+u)^n - b^n)du >= n b^(n-1) >= 2b; negative phase c^(n-1) + (n-1)/(n+1) c^(n+1) <= c + c^3
check('every moment difference G_n = integral of x^n - y^n is positive (n <= %d computed; n >= 2 by 2b > c + c^3)' % N,
      all(g > 0 for g in GN[2:]) and 2 * b > c + c ** 3 and b > 1)
w_max = F(4, 15) / (b + 1)
LOWER = A[2] * GN[2]
check('admissible amplitudes 0 < w <= 3/25 (w (b+1) <= F(V))', w_max == F(3, 25))
check('Pi(w) = sum a_n w^(n-2) G_n >= a2 G_2 = 875/243 for every admissible w', LOWER == F(875, 243))


def enclosure(w):
    """Rational bounds for Pi(w): N terms, tail a_n y^n <= (3/5)(y/(4/15))^n summed over the time 2 on which x > y."""
    low = sum(A[n] * w ** (n - 2) * GN[n] for n in range(2, N + 1))
    ratio = w * (b + 1) / F(4, 15)
    return low, low + 2 * F(3, 5) * ratio ** (N + 1) / (1 - ratio) / w ** 2


lo, hi = enclosure(F(1, 25))
check('enclosure at w = 1/25: %.9f < Pi < %.9f, positive while the exact clock closes' % (lo, hi), 0 < lo <= hi < lo + F(1, 1000))
PAGE = F(4787, 2187)
check('the page\'s inequality holds for this example: Pi(w) >= 875/243 = 7875/2187 > 4787/2187, and also Pi(w)/a2 >= 224/81 = 6048/2187 > 4787/2187',
      LOWER > PAGE and GN[2] > PAGE)
control('lower bound 876/243 for all admissible w (fails at w = 1/100000)', enclosure(F(1, 100000))[1] >= F(876, 243))
print('  NOT REPRODUCED: 4787/2187 is not the value of this example.  Without the original cell, amplitude and')
print('  normalisation it cannot be recomputed.  Only the inequality is confirmed, for the example above;')
print('  the RESULT line does not cover the number itself.')

print('RESULT: ' + ('as stated' if not FAILS else 'FAILED'))
sys.exit(1 if FAILS else 0)
