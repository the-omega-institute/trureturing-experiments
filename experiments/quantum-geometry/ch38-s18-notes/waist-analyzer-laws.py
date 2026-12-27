"""Checks for waist-analyzer-laws.md.  Run:

    python3 experiments/quantum-geometry/ch38-s18-notes/waist-analyzer-laws.py

The checks at the optimal centres are exact in Q(sqrt 2) and Q(sqrt 30, sqrt 2) up to 40-digit decimals; the exclusion of all other
centres uses double precision with a margin of 1e-9, while its rounding errors are below 1e-12.
"""

from decimal import Decimal as D, getcontext
from math import atan, cos, pi, sin, sqrt, tan

from notes_common import check, close, finish

getcontext().prec = 45


def quantiles(m, half):
    """Limit laws: atom at 0, then pieces (length of the piece, density)."""
    return ((half, ((1, half),)), ((1 - m)/2, ((half, 2*m), (half, 1 - m))))


def folded(law, c):
    """Quantile function of |Z - c| as a list of pieces (rank0, rank1, value0, value1) for the law of Z."""
    atom, parts = law
    marks, at = {abs(c)}, 0*c
    knots = [(at, None)]
    for length, _ in parts:
        marks |= {abs(at - c), abs(at + length - c)}
        at = at + length
        knots.append((at, None))
    lo_end, hi_end = 0*c, at
    if lo_end <= c <= hi_end:
        marks.add(0*c)

    def mass(a, b):
        """Mass of the continuous part in [a, b]."""
        s, at = 0*c, 0*c
        for length, density in parts:
            x, y = max(a, at), min(b, at + length)
            if y > x:
                s += (y - x)*density
            at = at + length
        return s
    marks = sorted(marks)
    out, rank = [], 0*c
    for i, s in enumerate(marks):
        if i:
            top = mass(c - s, c + s) + (atom if marks[i - 1] >= abs(c) else 0)
            if top > rank:
                out.append((rank, top, marks[i - 1], s))
                rank = top
        if s == abs(c):
            out.append((rank, rank + atom, s, s))
            rank = rank + atom
    return out


def value(pieces, q, side):
    """Limit of the quantile function at the rank q from the left (side 0) or right (side 1)."""
    for a, b, x, y in pieces:
        if (a < q <= b) if side == 0 else (a <= q < b):
            return x + (y - x)*(q - a)/(b - a)
    raise ValueError(q)


def sup_difference(p1, p2, power=1):
    """Largest |D1^power - D2^power| over all ranks, with the interior extremum of a quadratic piece."""
    ranks = sorted({x for p in (p1, p2) for a, b, _, _ in p for x in (a, b)})
    best = 0*ranks[0]
    for a, b in zip(ranks, ranks[1:]):
        if b - a < best*0 + type(b)(1)/10**(12 if isinstance(b, float) else 38):
            continue
        f = [value(p1, a, 1)**power - value(p2, a, 1)**power, value(p1, (a + b)/2, 1)**power - value(p2, (a + b)/2, 1)**power,
             value(p1, b, 0)**power - value(p2, b, 0)**power]
        best = max(best, abs(f[0]), abs(f[2]))
        curve = f[0] - 2*f[1] + f[2]
        if power == 2 and abs(curve) > type(b)(1)/10**(12 if isinstance(b, float) else 38):
            s = (f[0] - f[2])/(2*curve)
            if abs(s) < 1:
                best = max(best, abs(f[1] - (f[2] - f[0])**2/(8*curve)))
    return best


m = 1/D(2).sqrt()
half = D(1)/2
L1, L2 = quantiles(m, half)
tiny = D(10)**-35

# --- section 2: one analyzer near the pole ----------------------------------------------------------------------------------------
c = (2*m - 1)/((D(15)/8).sqrt() - 3 + 4*m)
V = sup_difference(folded(L1, c), folded(L2, c), 2)
check("one analyzer: c* = %s, V(c*) = 7 c*^2/8 = %s" % (str(c)[:18], str(V)[:18]), abs(V - 7*c*c/8) < tiny and str(V)[:11] == "0.104649287")
f1, f2 = quantiles(sqrt(0.5), 0.5)


def v2(c):
    return sup_difference(folded(f1, c), folded(f2, c), 2)


ok = all(v2(x/1000) > float(V) + 1e-6 for x in range(-1000, 2001) if abs(x/1000 - float(c)) > 1e-3)
check("one analyzer: V is larger at all other centres of a grid on [-1, 2]", ok)

# --- section 3: two analyzers, a common offset -------------------------------------------------------------------------------------
x0 = (2*m - 1)/(4*m - 1 - 1/(4*m))
W = sup_difference(folded(L1, x0), folded(L2, x0))
check("common offset: c = %s, W/sqrt 2 = %s" % (str(x0)[:18], str(W*m)[:18]),
      abs(W - x0*(1 - 1/(4*m))) < tiny and str(x0)[:12] == "0.2808467957" and str(W*m)[:12] == "0.1283769748")


def w(x, y):
    return sup_difference(folded(f1, x), folded(f2, y))


ok = all(w(x/1000, x/1000) > float(W) + 1e-6 for x in range(-1000, 2001) if abs(x/1000 - float(x0)) > 1e-3)
check("common offset: W is larger at all other centres of a grid on [-1, 2]", ok)

# --- section 4: separate offsets ---------------------------------------------------------------------------------------------------
x1, y1 = m/4, D(7)/16 - m/2
W1 = sup_difference(folded(L1, x1), folded(L2, y1))
check("separate offsets: c1 = %s, c2 = %s, W/sqrt 2 = %s" % (str(x1)[:18], str(y1)[:18], str(W1*m)[:18]),
      abs(W1 - (m/4 - D(1)/16)) < tiny and str(W1*m)[:13] == "0.08080582617")


def in_local(xa, xb, ya, yb):
    """A subset of the region of the proof: 0 <= x <= m/2, 0 <= y <= 1/8 + x/(4m), x <= 4 m y + (1 - m)/2."""
    return xa >= 0 and xb <= 0.35 and ya >= 0 and yb <= 0.125 + 0.3535*xa and xb <= 2.828*ya + 0.146


target, stack, boxes, inside = float(W1), [(-0.25, 1.25, -0.25, 1.25)], 0, 0
while stack:
    xa, xb, ya, yb = stack.pop()
    boxes += 1
    if in_local(xa, xb, ya, yb):
        inside += 1
        continue
    if w((xa + xb)/2, (ya + yb)/2) - (xb - xa + yb - ya)/2 > target + 1e-9:
        continue
    if xb - xa >= yb - ya:
        stack += [(xa, (xa + xb)/2, ya, yb), ((xa + xb)/2, xb, ya, yb)]
    else:
        stack += [(xa, xb, ya, (ya + yb)/2), (xa, xb, (ya + yb)/2, yb)]
    if boxes > 200000:
        break
check("separate offsets: all centres outside the region of the proof are excluded (%d boxes, %d local)" % (boxes, inside), not stack)
ok, count, r = True, 0, sqrt(0.5)
for i in range(1, 35):
    for j in range(1, 25):
        x, y = i/100 + 0.0003, j/100 + 0.0007
        if not in_local(x, x, y, y):
            continue
        count += 1
        p1, p2 = folded(f1, x), folded(f2, y)
        three = (value(p1, x, 0) - value(p2, x, 0), value(p2, x + 0.5, 0) - value(p1, x + 0.5, 0),
                 value(p1, (1 + r)/2, 0) - value(p2, (1 + r)/2, 0))
        ok = ok and three[0] > x*(1 - 1/(4*r)) - 1e-9 and abs(three[1] - (0.25 + x/(2*r) - x - y)) < 1e-9
        ok = ok and abs(three[2] - (r - 0.5 + y - x)) < 1e-9
check("separate offsets: the three rank differences at %d points of the region" % count, ok)

# --- section 5: the probability of the choice --------------------------------------------------------------------------------------


def line1(z):
    return D(0) if z < 0 else min(D(1), half + z/2)


def line2(z):
    return D(0) if z < 0 else (1 - m)/2 + 2*m*z if z <= half else min(D(1), (1 + m)/2 + (1 - m)*(z - half))


def outer(x, y, p):
    """P(S1 >= x) - P(S2 >= x/(4m)) for S = Z - centre with probability p and centre - Z otherwise."""
    s = x/(4*m)
    return p*(1 - line1(2*x)) + (1 - p)*half - p*(1 - line2(y + s)) - (1 - p)*line2(y - s)


for name, x, y in (("common", x0, x0), ("separate", x1, y1)):
    slope = outer(x, y, D(1)) - outer(x, y, D(0))
    check("%s offsets: the mass condition holds only for the probability 1/2" % name, abs(outer(x, y, half)) < tiny and abs(slope) > D("0.1"))

# --- section 1: finite routes against the limits -----------------------------------------------------------------------------------
K = 1 + sqrt(2)


def routes(e, n):
    """Angles 2 arctan(t Z) on both routes at the fractions (i + 1/2)/n, and t."""
    t = K*tan(e)*sin(e)
    p1, b = 2*atan(sqrt(t)), 2*atan(K*tan(e))
    p2, big = e + b/2, tan(e/2)*tan(b/2)
    c, d, j = cos(e)*sin(b), 1 + cos(e)*cos(b), sin(e)
    one, two = [], []
    for i in range(n):
        u = (i + 0.5)/n
        one.append(2*atan(sqrt(t)*tan(p1*max(0.0, u - 0.5))))
        s = 2*p2*u
        if s <= e:
            two.append(0.0)
        elif s <= e + b:
            two.append(2*atan(tan(e/2)*tan((s - e)/2)))
        else:
            y = tan((s - e - b)/2)
            two.append(2*atan((big*(d + y*j) + y*c)/(d + y*j - big*y*c)))
    return one, two, t


def radius(a, b):
    return max(abs(x - y) for x, y in zip(sorted(a), sorted(b)))/2


a, b, t = routes(1/64, 40000)
c = float(c)
close("e = 1/64, theta = 2 c* t: radius/t^2", radius([cos(x - 2*c*t) for x in a], [cos(x - 2*c*t) for x in b])/t**2, float(V), 5e-4)
least = min(radius([cos(x - 2*q*t) for x in a], [cos(x - 2*q*t) for x in b])/t**2 for q in [i/40 for i in range(-60, 121)])
check("e = 1/64: no angle of a grid gives less than 0.1046 (least %.5f)" % least, least > 0.1046)
least = min(radius([cos(x - q) for x in a], [cos(x - q) for x in b])/t**2 for q in [-pi/2 + pi*i/180 for i in range(181) if i != 90])
check("e = 1/64: directions away from the pole have much larger values (least %.1f)" % least, least > 1)
for name, x, y, want in (("common", x0, x0, W*m), ("separate", x1, y1, W1*m)):
    s1 = [cos(v - pi/4 - 2*float(x)*t) for v in a] + [cos(v + pi/4 - 2*float(x)*t) for v in a]
    s2 = [cos(v - pi/4 - 2*float(y)*t) for v in b] + [cos(v + pi/4 - 2*float(y)*t) for v in b]
    close("e = 1/64, %s offsets: radius/t" % name, radius(s1, s2)/t, float(want), 5e-4)
finish()
