"""Exact checks for s-arc-shutter-times.md.  Standard library only.  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/s-arc-shutter-times.py
"""

from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import atan, cos, pi, sin, sqrt, tan

from notes_common import check, close, finish

PATTERNS = [(p, s) for p in permutations(range(4)) for s in product((1, -1), repeat=4)]


def rows(times, pattern):
    """Pairs (D, B) of section 2: equal signs, D = t_j - t_i > 0, B = D - s (t_p(j) - t_p(i))."""
    p, s = pattern
    return [(times[j] - times[i], times[j] - times[i] - s[i]*(times[p[j]] - times[p[i]]))
            for i, j in combinations(range(4), 2) if s[i] == s[j]]


def gain(times):
    """Least error for speed difference 1: half the least value of max |D + B w| over all patterns and w >= 0."""
    best = None
    for pattern in PATTERNS:
        lines = {(s*a, s*b) for a, b in rows(times, pattern) for s in (1, -1)}
        ws = {F(0)} | {F(c - a, b - d) for (a, b), (c, d) in combinations(lines, 2) if b != d and F(c - a, b - d) > 0}
        for w in ws:
            e = max(a + b*w for a, b in lines)/F(2)
            best = e if best is None else min(best, e)
    return best


def reading(a, v, times):
    return sorted(abs(a + v*t) for t in times)


# --- section 1 ----------------------------------------------------------------------------------------------
check("five equal steps: (1,3,5,7,9) and (-7,-3,1,5,9) give the same list",
      reading(1, 2, range(5)) == reading(-7, 4, range(5)) == [1, 3, 5, 7, 9])
ok = True
for u, v in combinations(range(1, 9), 2):
    g = F(u, v)
    a = -(v + g*u)/2
    ok = ok and reading(a, 1, (0, u, v)) == reading(a, g, (0, u, v))
check("two speeds with equal lists for the times 0 < u < v <= 8", ok)


# --- section 3: exact recovery and the sharp factors ----------------------------------------------------------
def aliases(times):
    """All (a, a', g) with (a, g) != (a', 1) and equal lists |a + t|, |a' + g t|.  Both signs must occur (section 3)."""
    found = set()
    for p, s in PATTERNS:
        if len(set(s)) == 1:
            continue
        gs = {F(times[i] - times[j], s[i]*(times[p[i]] - times[p[j]]))
              for i, j in combinations(range(4), 2) if s[i] == s[j]}
        if len(gs) != 1 or min(gs) <= 0:
            continue
        g = gs.pop()
        k = {s[i]: s[i]*g*times[p[i]] - times[i] for i in range(4)}
        a, b = (k[1] + k[-1])/2, (k[-1] - k[1])/2
        assert reading(a, 1, times) == reading(b, g, times)
        if (a, g) != (b, 1):
            found.add((a, b, g))
    return found


check("times 0, 1, 2, 5 determine start and speed", not aliases((0, 1, 2, 5)))
check("times 0, 1, 2, 5: least error 1/6 for speed difference 1", gain((0, 1, 2, 5)) == F(1, 6))
x, y = reading(-55, 20, (0, 1, 2, 5)), reading(-53, 8, (0, 1, 2, 5))
check("tracks that attain 1/6", max(abs(p - q) for p, q in zip(x, y)) == 2 and 20 - 8 == 12)
check("times 0, 1, 4, 9: least error 1/2 for speed difference 1", gain((0, 1, 4, 9)) == F(1, 2))
x, y = reading(F(-199, 20), F(9, 5), (0, 1, 4, 9)), reading(F(-189, 20), F(4, 5), (0, 1, 4, 9))
check("tracks that attain 1/2", max(abs(p - q) for p, q in zip(x, y)) == F(1, 2))


# --- section 4: the best layout -------------------------------------------------------------------------------
# Linear forms c + a x + b y are triples, times are 0, x, y, 1.  All comparisons below are strict and exact.
TIMES = ((0, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 0))


def sub(p, q, s=1):
    return tuple(a - s*b for a, b in zip(p, q))


def symbolic(pattern):
    p, s = pattern
    out = []
    for i, j in combinations(range(4), 2):
        if s[i] == s[j]:
            d = sub(TIMES[j], TIMES[i])
            out.append((d, sub(d, sub(TIMES[p[j]], TIMES[p[i]]), s[i])))
    return out


SYMBOLIC = [symbolic(q) for q in PATTERNS]


def value(l, x, y):
    return l[0] + l[1]*x + l[2]*y


def spread(l, h, k):
    return abs(l[1])*h + abs(l[2])*k


def small(m, r):
    """Least absolute value of a quantity in [m - r, m + r]."""
    return max(0, abs(m) - r)


def covers(data, x, y, h, k):
    """Strict feasibility of the pattern on the whole box |X - x| <= h, |Y - y| <= k."""
    vals = [(value(d, x, y), spread(d, h, k), value(b, x, y), spread(b, h, k)) for d, b in data]
    for d, e, b, f in vals:
        if not (9*(d + e) < 1 or b + f < 0):
            return False
    for ((d, e, b, f), (d1, b1)), ((g, m, c, n), (d2, b2)) in combinations(list(zip(vals, data)), 2):
        # Q = b g - c d.  Its linear part at the centre and its quadratic part are bounded separately.
        gx = b1[1]*g + b*d2[1] - b2[1]*d - c*d1[1]
        gy = b1[2]*g + b*d2[2] - b2[2]*d - c*d1[2]
        qxx, qyy = b1[1]*d2[1] - b2[1]*d1[1], b1[2]*d2[2] - b2[2]*d1[2]
        qxy = b1[1]*d2[2] + b1[2]*d2[1] - b2[1]*d1[2] - b2[2]*d1[1]
        top = abs(b*g - c*d) + abs(gx)*h + abs(gy)*k + abs(qxx)*h*h + abs(qyy)*k*k + abs(qxy)*h*k
        low = small(b, f) + small(c, n)
        if not (9*top < low or top == 0):
            return False
    return True


P, Q = (F(1, 9), F(4, 9)), (F(1, 2), F(1, 2))
R0 = F(1, 128)


def near(data, point, side, sign, lo, hi):
    """Strict feasibility at point + r sign (1, z) or point + r sign (z, 1) for 0 < r <= R0 and lo <= z <= hi.

    If hi = 0, the direction z = 0 is left out, because the piece that starts at z = 0 contains it.
    """
    def split(l):
        base = value(l, *point)
        one, two = (l[1], l[2]) if side == 0 else (l[2], l[1])
        ends = sign*(one + two*lo), sign*(one + two*hi)
        return base, min(ends), max(ends), ends

    def negative(base, lin_hi, quad):       # base + r lin + r^2 quad < 0 for 0 < r <= R0
        if base < 0:
            return base + R0*max(0, lin_hi) + R0*R0*max(0, quad) < 0
        return base == 0 and (lin_hi + R0*quad < 0 if quad >= 0 else lin_hi <= 0)

    def linear(form, scale, shift):         # scale form - shift < 0, form is affine in r and linear in z
        base, _, top, ends = form
        base = scale*base - shift
        return negative(base, scale*top, 0) or (base == 0 and hi == 0 and ends[0] < 0 and ends[1] == 0)

    vals = [(split(d), split(b)) for d, b in data]
    for d, b in vals:
        if not (linear(d, 9, 1) or linear(b, 1, 0)):
            return False
    for (d, b), (g, c) in combinations(vals, 2):
        if not any(b[3] + b[:1]) or not any(c[3] + c[:1]):
            continue                        # slope 0: the condition 9 D < 1 is enough

        def prod_hi(p, q):
            return max(u*v for u in p[1:3] for v in q[1:3])

        def prod_lo(p, q):
            return min(u*v for u in p[1:3] for v in q[1:3])

        for s in (1, -1):
            # need 9 s (b g - c d) - |b| - |c| < 0.  The part linear in r is linear in z, except where a form that
            # vanishes at the point changes its sign on the piece; there its absolute value is replaced by 0.
            base = 9*s*(b[0]*g[0] - c[0]*d[0]) - abs(b[0]) - abs(c[0])
            lin = -10**9
            for e in (0, 1):
                x = 9*s*(g[0]*b[3][e] + b[0]*g[3][e] - d[0]*c[3][e] - c[0]*d[3][e])
                for form in (b, c):
                    sg = (form[0] > 0) - (form[0] < 0)
                    x -= sg*form[3][e] if sg else abs(form[3][e]) if form[1]*form[2] >= 0 else 0
                lin = max(lin, x)
            quad = 9*(prod_hi(b, g) - prod_lo(c, d) if s == 1 else prod_hi(c, d) - prod_lo(b, g))
            if not negative(base, lin, quad):
                return False
    return True


def search(test, items, split, limit):
    """Subdivide until one pattern covers each piece.  Returns the number of pieces and the set of patterns used."""
    used, count, order = set(), 0, list(range(len(PATTERNS)))
    todo = list(items)
    while todo:
        piece, depth = todo.pop()
        for pos, k in enumerate(order):
            if test(SYMBOLIC[k], piece):
                order.insert(0, order.pop(pos))
                used.add(k)
                count += 1
                break
        else:
            assert depth < limit, piece
            todo += [(q, depth + 1) for q in split(piece)]
    return count, used


def halves(box):
    x, y, h, k = box
    if h >= k:
        return [(x - h/2, y, h/2, k), (x + h/2, y, h/2, k)]
    return [(x, y - k/2, h, k/2), (x, y + k/2, h, k/2)]


def far_test(data, box):
    x, y, h, k = box
    # Boxes outside 0 <= x <= y, x + y <= 1 and boxes in the squares of half width R0 around P and Q need no proof here.
    if x + h < 0 or x - h > y + k or x + y - h - k > 1:
        return True
    if any(abs(x - u) + h <= R0 and abs(y - v) + k <= R0 for u, v in (P, Q)):
        return True
    return covers(data, x, y, h, k)


# The grid lines pass through the sides of the excluded squares.
xs = [F(0), P[0] - R0, P[0] + R0, Q[0] - R0, Q[0]]
ys = [F(0), P[1] - R0, P[1] + R0, Q[1] - R0, Q[1] + R0, F(1)]
boxes = [(((a + b)/2, (c + d)/2, (b - a)/2, (d - c)/2), 0) for a, b in zip(xs, xs[1:]) for c, d in zip(ys, ys[1:])]
n, used = search(far_test, boxes, halves, 40)
check("error below 1/18 is possible outside two small squares: %d boxes, %d patterns" % (n, len(used)), n > 0)
sides = [((P, side, sign, F(-1), F(1)), 0) for side in (0, 1) for sign in (1, -1)]


def sectors(q):
    mid = (q[3] + q[4])/2
    return [q[:3] + (q[3], mid), q[:3] + (mid, q[4])]


n, used = search(lambda data, q: near(data, *q), sides, sectors, 40)
check("and around (1/9, 4/9), except at the point itself: %d sectors, %d patterns" % (n, len(used)), n > 0)
# x = 1/2 - r, y = 1/2 + r z with -1 <= z <= 1 covers x <= y, x + y <= 1 near (1/2, 1/2).
n, used = search(lambda data, q: near(data, *q), [((Q, 0, -1, F(-1), F(1)), 0)], sectors, 40)
check("and around (1/2, 1/2), except at the point itself: %d sectors, %d patterns" % (n, len(used)), n > 0)
check("two simultaneous readings in the middle: 1/4", gain((0, F(1, 2), F(1, 2), 1)) == F(1, 4))
check("the value at the point is 1/18", gain((0, F(1, 9), F(4, 9), 1)) == F(1, 18))
check("the reversed layout has the same value", gain((0, F(5, 9), F(8, 9), 1)) == F(1, 18))

# --- section 5: one gate, two Hopf readings -------------------------------------------------------------------
# Polynomials in z = tan(theta/2) as coefficient lists.


def pmul(p, q):
    out = [0]*(len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a*b
    return out


def rotated(axis, sgn, num, den):
    """(num^2 + den^2) R v for v = (1,1,1), rotation about the signed axis with tan(angle/2) = num/den."""
    c, d = [a - b for a, b in zip(pmul(den, den), pmul(num, num))], pmul(den, den)
    norm = [a + b for a, b in zip(d, pmul(num, num))]
    s = [2*sgn*a for a in pmul(num, den)]
    i, j = (axis + 1) % 3, (axis + 2) % 3
    out = [None]*3
    out[axis] = norm
    out[i] = [a - b for a, b in zip(c, s)]
    out[j] = [a + b for a, b in zip(c, s)]
    return out


def evaluate(p, z):
    return sum(F(a)*z**k for k, a in enumerate(p))


# The outer path turns by theta: tan = z.  The S arc turns by 2 theta: tan = 2z/(1 - z^2).
outer_path = rotated(2, 1, [0, 1, 0], [1, 0, 0])
table = {(0, 1): [3, 1, -1, 1], (0, -1): [1, 3, 1, -1], (1, 1): [3, -1, -1, -1], (1, -1): [1, -3, 1, 1],
         (2, 1): [0], (2, -1): [4, 0, -4]}
ok = True
base = rotated(2, 1, [0, 2, 0], [1, 0, -1])
for (axis, sgn), poly in table.items():
    other = rotated(axis, sgn, [0, 2, 0], [1, 0, -1])
    diff = [0]*9
    for a, b, c in zip(outer_path, base, other):
        for k, v in enumerate(pmul(a, [x - y for x, y in zip(b, c)])):
            diff[k] += v
    # A . (B_k - B_v) = diff / (3 (1+z^2)^3), because (1 - z^2)^2 + (2z)^2 = (1 + z^2)^2
    want = [0, 0] + [8*c for c in poly]
    ok = ok and all(a == b for a, b in zip(diff + [0]*9, want + [0]*12))
check("the six polynomials for the directed axes", ok)
check("the polynomials are positive on (0, 1/5)", all(evaluate(p, F(k, 1000)) > 0 for p in table.values() if p != [0]
                                                    for k in range(0, 201)))
worst = 9.
for k in range(1, 41):
    th = pi/8*k/40
    z = tan(th/2)

    def turn(axis, sgn, angle):
        r = [None]*3
        c, s = cos(angle), sgn*sin(angle)
        i, j = (axis + 1) % 3, (axis + 2) % 3
        r[axis], r[i], r[j] = 1, c - s, s + c
        return [v/sqrt(3) for v in r]
    a = turn(2, 1, th)
    d = min(sqrt(sum((p - q)**2 for p, q in zip(a, turn(ax, sg, 2*th)))) for ax in range(3) for sg in (1, -1))
    worst = min(worst, 1e-12 - abs(d - 2*sqrt(2/3)*sin(th/2)))
check("least distance 2 sqrt(2/3) sin(theta/2) for 40 angles", worst > 0)
check("tan(pi/16) < 1/5", tan(pi/16) < 1/5)
finish()
