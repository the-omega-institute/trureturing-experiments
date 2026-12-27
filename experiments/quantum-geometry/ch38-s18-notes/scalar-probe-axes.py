"""Finite checks for scalar-probe-axes.md.

Needs python-flint (tested with 0.9.0).  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/scalar-probe-axes.py
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt

from flint import arb, ctx

from notes_common import SIGNS, UNITS, check, finish, mm, qmul, rotation, transpose

ctx.prec = 256
R2 = arb(2).sqrt()
K = 1 + R2
B = 2 + 2*R2
Q24 = ((0, 0, 0), (0, 0, -1), (0, 1, 0))         # x -> i x
DIAG = ((0, 0, 0), (0, 1, 0), (0, 0, 1))


def ints(a):
    assert all(F(x).denominator == 1 for r in a for x in r)
    return tuple(tuple(int(x) for x in r) for r in a)


GATES = {s: ints(rotation(UNITS[s])) for s in SIGNS}


def terms(s, t):
    """Z, D, T with R = Z + sin(theta) D - (1 - cos(theta)) T for the gate (u_s, u_t)."""
    left, right = GATES[s], transpose(GATES[t])
    return mm(left, right), mm(mm(left, Q24), right), mm(mm(left, DIAG), right)


def minus(s):
    return tuple(-x for x in s)


def sub(a, b, p=1, q=1):
    return tuple(tuple(p*x - q*y for x, y in zip(r, s)) for r, s in zip(a, b))


def sym(a):
    return tuple(a[i][j] + a[j][i] for i in range(3) for j in range(i, 3))


def anti(a):
    return (a[2][1] - a[1][2], a[0][2] - a[2][0], a[1][0] - a[0][1])


def up_to_sign(v):
    lead = next((x for x in v if x), 0)
    return tuple(-x for x in v) if lead < 0 else tuple(v)


# One representative of each class; the four candidates carry the route r (h = B + r) and the orientation.
CLASSES, QUATERNIONS = [], []
for word in product((1, -1), repeat=5):
    s, t = (1,) + word[:2], word[2:]
    CLASSES.append([(r, terms(s, t) if o == 1 else terms(minus(s), minus(t))) for r in (0, 1) for o in (1, -1)])
    # u v^* and u i v^* for u = (1, s), v = (1, t)
    QUATERNIONS.append([(r, [qmul(qmul((1,) + (s if o == 1 else minus(s)), q), (1,) + (minus(t) if o == 1 else t))
                             for q in ((1, 0, 0, 0), (0, 1, 0, 0))]) for r in (0, 1) for o in (1, -1)])
PAIRS = [pair for c in CLASSES for pair in combinations(c, 2)]
check("32 classes with six pairs each", len(CLASSES) == 32 and len(PAIRS) == 192)


# --- section 1: the rotations against quaternion products -------------------------------------------------------------------------
def turn(e):
    """tan(theta_r/2) for r = 0 (two turns) and r = 1 (one turn)."""
    return K*e.tan()*e.sin(), ((e + (K*e.tan()).atan())/2).tan()**2


def rot(z, d, t, tau):
    c1, s1 = 2*tau*tau/(1 + tau*tau), 2*tau/(1 + tau*tau)
    return [[z[i][j] + s1*d[i][j] - c1*t[i][j] for j in range(3)] for i in range(3)]


tau, ok = F(3, 7), True
for s in SIGNS:
    for t in SIGNS:
        q = qmul(qmul(UNITS[s], (1, tau, 0, 0)), (UNITS[t][0],) + tuple(-x for x in UNITS[t][1:]))
        got = rot(*terms(s, t), tau)
        ok = ok and all(got[i][j] == rotation(q)[i][j] for i in range(3) for j in range(3))
check("R = Z + sin D - (1 - cos) T for all 64 gates", ok)

# --- section 2: two free axes ----------------------------------------------------------------------------------------------------
base, second = set(), set()
for (r, (z, d, _)), (q, (w, f, _)) in PAIRS:
    if z != w:
        base.add(up_to_sign([x for row in sub(z, w) for x in row]))
    else:                                        # B (D - D') + (r D - q D') as pairs of integers
        first, rest = sub(d, f), sub(d, f, r, q)
        second.add(up_to_sign([x for i in range(3) for j in range(3) for x in (first[i][j], rest[i][j])]))


def form(entries):
    v = [0]*18
    for (i, j), (x, y) in entries.items():
        v[6*i + 2*j], v[6*i + 2*j + 1] = x, y
    return up_to_sign(v)


want = {form({a: (0, 1), b: (0, g)}) for a, b in (((0, 0), (1, 2)), ((0, 0), (2, 1)), ((0, 1), (1, 0)), ((0, 2), (2, 0))) for g in (1, -1)}
want |= {form({(0, 1): (1, h), (1, 0): (-1, -h), (0, 2): (g, g*l), (2, 0): (-g, -g*l)}) for h in (0, 1) for l in (0, 1) for g in (1, -1)}
check("two axes: the 16 second order forms, and 19 differences of zero order", second == want and len(want) == 16 and len(base) == 19)
COEF = (arb(4), 2 - 2*R2, 6 - 2*R2, 4 - 2*R2, 3 - 2*R2, arb(2), arb(1))


def big(t):
    return sum(a*t**i for i, a in enumerate(COEF))


def slope(t):
    return sum(i*a*t**(i - 1) for i, a in enumerate(COEF) if i)


ok = all(big(t).overlaps((1 + t*t)*((1 + t)**2 + 1 + (R2 - t - t*t)**2)) for t in (arb(1)/7, arb(2)/3, arb(5)))
lo, hi = arb(0), arb(1)/5
ok = ok and slope(lo) < 0 < slope(hi)
for _ in range(200):
    mid = ((lo + hi)/2).mid()
    if slope(mid) < 0:
        lo = mid
    else:
        hi = mid
TAU = lo.union(hi)
best = 1/big(TAU).sqrt()
check("two axes: tau = %s, coefficient %s" % (TAU.str(18, radius=False), best.str(18, radius=False)),
      ok and abs(best - arb("0.503259076846034323")) < arb("1e-17"))


def bil(m, a, n):
    return sum(m[i]*a[i][j]*n[j] for i in range(3) for j in range(3))


def unit(v):
    n = sum(x*x for x in v).sqrt()
    return [x/n for x in v]


def smallest(values):
    return min(values, key=float)


def probe(m, n):
    """Least second order form and least zero order difference for the unit axes m, n."""
    f2 = [abs(sum(m[i]*n[j]*(B*v[6*i + 2*j] + v[6*i + 2*j + 1]) for i in range(3) for j in range(3))) for v in second]
    f0 = [abs(sum(m[i]*n[j]*v[3*i + j] for i in range(3) for j in range(3))) for v in base]
    return smallest(f2), smallest([x for x in f0 if not x.contains(0)] or [arb(0)]), all(not x.contains(0) for x in f0)


m1, n1 = unit([1 + TAU, -R2 + TAU + TAU**2, arb(1)]), unit([arb(1), TAU, arb(0)])
f2, f0, sep = probe(m1, n1)
check("two axes: the stated probe attains the coefficient and separates all other pairs (least %s)" % f0.str(6, radius=False),
      f2.overlaps(best) and sep and f0 > arb("0.009"))
m0, n0 = unit([arb(1), R2, arb(1)]), [arb(1), arb(0), arb(0)]
f2, f0, _ = probe(m0, n0)
inputs = [abs(sum(m0[i]*v[3*i] for i in range(3))) for v in base if any(v[3*i] for i in range(3))]
check("input axis i: the reading axis (1, sqrt 2, 1)/2 has the coefficient 1/2", f2.overlaps(arb(1)/2) and all(x > arb("0.2") for x in inputs))


def readings(m, n, tans):
    return [[bil(m, rot(z, d, t, tans[r]), n) for r, (z, d, t) in c] for c in CLASSES]


def least_gap(m, n, tans):
    return smallest([abs(x - y) for c in readings(m, n, tans) for x, y in combinations(c, 2)])


for m, n, lead, name in ((m1, n1, best, "two free axes"), (m0, n0, arb(1)/2, "input axis i")):
    e = arb(1)/2048
    x = least_gap(m, n, turn(e))/e**2
    check("%s: least gap/eps^2 = %s for eps = 1/2048" % (name, x.str(8, radius=False)), abs(x - lead) < arb("2e-6"))

# --- section 3: one common axis ---------------------------------------------------------------------------------------------------
order = Counter()
fourth = Counter()
half_turns = Counter()
FOURTH = []
SECOND = []
for one, two in PAIRS:
    (r, (z, d, t)), (q, (w, f, g)) = one, two
    if any(sym(sub(z, w))):
        order[0] += 1
    elif any(sym(sub(d, f))) or any(sym(sub(d, f, r, q))):
        order[2] += 1
        SECOND.append((one, two))
    else:
        order[4] += 1
        assert z == w and (not any(sym(d)) and not any(sym(f)) or (r == q and sym(d) == sym(f)))
        FOURTH.append((one, two))
        key = tuple(sorted((r, sym(t)) if i == 0 else (q, sym(g)) for i in (0, 1)))
        fourth[key] += 1
check("one axis: 96, 64 and 32 pairs separate in the orders 0, 2 and 4", (order[0], order[2], order[4]) == (96, 64, 32))
S, T = (2, 0, 0, 0, 0, 2), (2, 0, 0, 2, 0, 0)      # doubled forms x^2 + z^2 = 1 - y^2 and x^2 + y^2 = 1 - z^2
keys = {tuple(sorted(p)) for p in combinations(((0, S), (1, S), (0, T), (1, T)), 2)}
special = {k: v for k, v in fourth.items() if k not in keys}
check("one axis: 24 pairs are differences of the four numbers a s, a t, b s, b t, each four times",
      sum(v for k, v in fourth.items() if k in keys) == 24 and all(fourth[k] == 4 for k in keys))
neg_s, neg_t = tuple(-x for x in S), tuple(-x for x in T)
check("one axis: the other 8 pairs have the form (a - b) s or (a - b) t",
      special == {tuple(sorted(((0, neg_s), (1, neg_s)))): 4, tuple(sorted(((0, neg_t), (1, neg_t)))): 4})
SUP = (11 + 6*R2)/7
a1, a0 = (B + 1)**2/2, B**2/2
check("one axis: b d/(b + 2 d) = (11 + 6 sqrt 2)/7 = %s" % SUP.str(13, radius=False), (a0*(a1 - a0)/(a0 + 2*(a1 - a0))).overlaps(SUP))
ok = True
for s, t, i in (((1, -1, -1), (1, 1, -1), 1), ((1, -1, -1), (1, -1, 1), 2)):
    for x, y in zip(terms(s, t), terms(minus(s), minus(t))):
        v = sym(sub(x, y))                       # order (00, 01, 02, 11, 12, 22); without the coordinate i nothing may remain
        idx = [(a, b) for a in range(3) for b in range(a, 3)]
        ok = ok and all(c == 0 for c, ab in zip(v, idx) if i not in ab)
check("one axis: on y = 0 and on z = 0 two orientations of one route read the same", ok)
e = arb(1)/8192
v = a0/(a0 + 2*(a1 - a0))                         # s/t with t = 1 - z^2, z = eps
z = e
y = (1 - v*(1 - z*z)).sqrt()
n = [(1 - y*y - z*z).sqrt(), y, z]
x = least_gap(n, n, turn(e))/e**4
check("one axis: least gap/eps^4 = %s for eps = 1/8192 and z = eps" % x.str(10, radius=False), abs(x - SUP) < arb("1e-5"))

# --- section 4: axes at an angle of the order eps^2 --------------------------------------------------------------------------------
# A form is (c0, cY, cZ, cP, cQ) with entries p + q sqrt 2 as pairs; it stands for the value and its negative.
d2, h2, a2 = (F(5, 2), 2), ((2, 2), (3, 2)), ((6, 4), (F(17, 2), 6))


def scale(x, c):
    return (x[0]*c, x[1]*c)


def plus(x, y):
    return (x[0] + y[0], x[1] + y[1])


ZERO = (0, 0)
FORMS = [(d2, scale(d2, -1), ZERO, (g, 0), ZERO) for g in (1, -1)] + [(d2, ZERO, scale(d2, -1), ZERO, (g, 0)) for g in (1, -1)]
FORMS += [(plus(a2[j], scale(a2[k], -1)), scale(a2[j], -1), a2[k], scale(h2[j], g), scale(h2[k], f))
          for j, k, g, f in product((0, 1), (0, 1), (1, -1), (1, -1))]
found = set()
for (r, (z, d, t)), (q, (w, f, g)) in FOURTH:
    # fourth order: -(h_r^2 T - h_q^2 T')/2 on n, and the antisymmetric part of h_r D - h_q D' on W = n x (rho q)
    quad = [plus(scale(a2[r], -x), scale(a2[q], y)) for x, y in zip(sym(t), sym(g))]
    quad = [scale(x, F(1, 2) if i in (0, 3, 5) else 1) for i, x in enumerate(quad)]
    line = [plus(scale(h2[r], F(x, 2)), scale(h2[q], F(-y, 2))) for x, y in zip(anti(d), anti(f))]
    assert quad[1] == quad[2] == quad[4] == ZERO and line[0] == ZERO
    # x^2 = 1 - Y - Z
    row = (quad[0], plus(quad[3], scale(quad[0], -1)), plus(quad[5], scale(quad[0], -1)), line[1], line[2])
    value = row[0][0] + row[0][1]*2**0.5 + 1e-3*(row[1][0] + row[1][1]*2**0.5)
    found.add(tuple(scale(x, 1 if value > 0 else -1) for x in row))
listed = set()
for row in FORMS:
    value = row[0][0] + row[0][1]*2**0.5 + 1e-3*(row[1][0] + row[1][1]*2**0.5)
    listed.add(tuple(scale(x, 1 if value > 0 else -1) for x in row))


def symmetric(rows):
    """Close under the signs of W_1 and W_2, which only permute the absolute values used below."""
    return {(c, y, z, scale(p, g), scale(q, f)) for c, y, z, p, q in rows for g in (1, -1) for f in (1, -1)}


check("small angle: the 32 pairs give the 20 linear forms", symmetric(found) == symmetric(listed) and len(FORMS) == 20)
ok = all(any(sym(sub(d, f))) or any(sym(sub(d, f, r, q))) for (r, (_, d, _)), (q, (_, f, _)) in SECOND)
check("small angle: the 64 second order forms are not identically zero", ok)
UNIT = 1 << 64
ROOT = isqrt(2*UNIT*UNIT)
ROWS = [[int(2*(p*UNIT + q*ROOT)) for p, q in row] for row in FORMS]      # doubled, error below 40/UNIT for each form


def possible(box, exact):
    """False only if no point of the box satisfies the condition on L; all numbers are integers in units of 1/UNIT."""
    (y0, y1), (z0, z1), (p0, p1), (q0, q1) = box
    if y1 < z0 or y0 + z0 > UNIT or p0*p0 + q0*q0 > UNIT*UNIT:
        return False
    low = max(0, UNIT - y1 - z1)*max(0, UNIT*UNIT - p1*p1 - q1*q1) - y1*p1*p1 - z1*q1*q1
    high = (UNIT - y0 - z0)*(UNIT*UNIT - p0*p0 - q0*q0) - y0*p0*p0 - z0*q0*q0
    top = 4*y1*z1*p1*p1*q1*q1
    if high < 0 and high*high > top:
        return False
    if exact:
        if low > 0 and low*low > top:
            return False
        if max(low*low, high*high) < 4*y0*z0*p0*p0*q0*q0:
            return False
    return True


def below(target, exact):
    """Number of boxes in a proof that the least absolute form is less than the target on the whole feasible set."""
    limit = int(2*UNIT*UNIT*target) - 100*UNIT
    stack, count = [((0, UNIT),)*4], 0
    while stack:
        box = stack.pop()
        count += 1
        if not possible(box, exact):
            continue
        for c0, *cs in ROWS:
            lo = hi = c0*UNIT
            for c, (a, b) in zip(cs, box):
                lo, hi = lo + min(c*a, c*b), hi + max(c*a, c*b)
            if max(-lo, hi) < limit:
                break
        else:
            i = max(range(4), key=lambda j: box[j][1] - box[j][0])
            a, b = box[i]
            if b - a < 2 or count > 10**6:
                return 0
            stack += [box[:i] + ((a, (a + b)//2),) + box[i + 1:], box[:i] + (((a + b)//2, b),) + box[i + 1:]]
    return count


def value4(y, p):
    """Least absolute form at (Y, Z, P, Q) = (y, 0, p, 0)."""
    def real(c):
        return arb(F(c[0]).numerator)/F(c[0]).denominator + c[1]*R2
    return smallest([abs(real(c0) + real(cy)*y + real(cp)*p) for c0, cy, _, cp, _ in FORMS])


x = (1 + (1 + 8*a0*(a0 + a1)).sqrt())/(2*(a0 + a1))
low1, low2 = value4(1 - x*x, x), value4(1 - v, arb(0))
count1, count2 = below(F(2647088344083, 10**12), True), below(F(2783611624892, 10**12), False)
check("angle eps^2: the coefficient is between %s and 2.647088344083 (%d boxes)" % (low1.str(16, radius=False), count1),
      low1 > arb("2.647088344082") and count1 > 0)
check("angle at most eps^2: the coefficient is between %s and 2.783611624892 (%d boxes)" % (low2.str(16, radius=False), count2),
      low2 > arb("2.783611624891") and low2.overlaps(SUP) and count2 > 0)

# --- section 5: unknown common axes in a cap ---------------------------------------------------------------------------------------


def cap_gap(n, eta, tans):
    """Least distance of the reading intervals of two candidates when each may use any axis within eta of n."""
    out = []
    se, ce = eta.sin(), eta.cos()
    for c in QUATERNIONS:
        spans = []
        for r, (q0, q1) in c:
            q = [x + tans[r]*y for x, y in zip(q0, q1)]
            a, length = q[1:], sum(x*x for x in q[1:]).sqrt()
            w = 2*length**2/sum(x*x for x in q)                                 # 1 - cos(angle)
            a = [x/length for x in a]
            c1 = abs(sum(x*y for x, y in zip(a, n)))
            s1 = (1 - c1*c1).sqrt()
            low = s1*ce - c1*se if s1 > se else arb(0)
            top = s1*ce + c1*se if c1 > se else arb(1)
            spans.append((1 - w*top*top, 1 - w*low*low))
        out += [max(x[0] - y[1], y[0] - x[1], key=float)
                for x, y in combinations(spans, 2)]
    return smallest(out)


def kappa(tans):
    c2, c1 = (1/(1 + t*t).sqrt() for t in tans)
    return (c2 - c1)/(c2 + c1)


e = arb(1)/2048
tans = turn(e)
ok = True
for raw in ((1, 2, 4), (7, 2, 3)):
    n = unit([arb(x) for x in raw])
    h = max(n[1:], key=float)
    eta = (kappa(tans)*(1 - h*h).sqrt()/h).atan()
    ok = ok and cap_gap(n, eta*arb("0.999999"), tans) > 0 and cap_gap(n, eta*arb("1.000001"), tans) < 0
    ok = ok and abs(eta/e**4 - (arb(5)/2 + 2*R2)/8*(1 - h*h).sqrt()/h) < arb("1e-5")
check("cap: the first common reading of the axes (1,2,4) and (7,2,3) is at the stated angle", ok)

# Polynomials in w = tan^2(eps) whose coefficients are polynomials in H1, H2 and the four shifts; keys are exponent tuples.
RADIUS = arb(1)/64
H0 = (K, arb(3)/2 + R2)                          # limits of tan(theta_r/2)/w for r = 0, 1


def padd(p, q, c=1):
    out = dict(p)
    for k, x in q.items():
        out[k] = out.get(k, 0) + c*x
        if not out[k]:
            del out[k]
    return out


def pmul(p, q):
    out = {}
    for k, x in p.items():
        for l, y in q.items():
            m = tuple(a + b for a, b in zip(k, l))
            out[m] = out.get(m, 0) + x*y
    return {k: x for k, x in out.items() if x}


def mono(i, c=1):
    return {tuple(int(j == i) for j in range(7)): c}


CONST = {(0,)*7: 1}


def fraction(route, z, d, t, which):
    """Numerator and denominator of 1 - reading for the axis (1, w(1 + a), w(2 + b)); variables w, H_0, H_1, a1, b1, a2, b2."""
    w = mono(0)
    y = pmul(w, padd(CONST, mono(3 + 2*which)))
    x = pmul(w, padd({(0,)*7: 2}, mono(4 + 2*which)))
    axis = (CONST, y, x)
    tau = pmul(w, mono(1 + route))
    tau2 = pmul(tau, tau)
    norm = {}
    for c in axis:
        norm = padd(norm, pmul(c, c))
    den = pmul(norm, padd(CONST, tau2))
    num = {}
    for i in range(3):
        for j in range(3):
            part = {}
            for c, q in ((z[i][j], padd(CONST, tau2)), (2*d[i][j], tau), (-2*t[i][j], tau2)):
                if c:
                    part = padd(part, q, c)
            num = padd(num, pmul(pmul(axis[i], axis[j]), part))
    return padd(den, num, -1), den


orders, least = Counter(), {}
for (r, a), (q, b) in PAIRS:
    n1, d1 = fraction(r, *a, 0)
    n2, d2_ = fraction(q, *b, 1)
    diff = padd(pmul(n1, d2_), pmul(n2, d1), -1)
    low = min(k[0] for k in diff)
    groups = {}
    for k, c in diff.items():
        if k[0] == low:
            groups[k[3:]] = groups.get(k[3:], arb(0)) + c*H0[0]**k[1]*H0[1]**k[2]
    bound = abs(groups.get((0,)*4, arb(0))) - sum((abs(c)*RADIUS**sum(k) for k, c in groups.items() if sum(k)), arb(0))
    orders[low] += 1
    least[low] = bound if low not in least else smallest([least[low], bound])
print("     leading coefficients in w:", {k: (orders[k], least[k].str(6, radius=False)) for k in sorted(orders)})
check("cap: all 192 pairs have a leading coefficient away from 0 on the box, and more than 33 in the order w^4",
      dict(orders) == {0: 32, 1: 96, 2: 56, 4: 8} and all(x > 0 for x in least.values()) and least[4] > 33)
ok = True
for den in (32, 512, 8192):
    e = arb(1)/den
    w = e.tan()**2
    tans = turn(e)
    g = cap_gap(unit([arb(1), w, 2*w]), w/128, tans)
    upper = 2*tans[0]**2/(1 + tans[0]**2)*kappa(tans)**2
    ok = ok and g > 33*w**4 and g*(w/128).tan()**2 < upper
    print("     eps = 1/%d: remaining gap/w^4 = %s" % (den, (g/w**4).str(8, radius=False)))
check("cap: the gap exceeds 33 w^4 for the axis (1, w, 2w) and the radius w/128, and the product bound holds", ok)
finish()
