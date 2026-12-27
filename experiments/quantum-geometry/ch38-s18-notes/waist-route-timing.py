"""Interval and numerical checks for waist-route-timing.md.

Needs python-flint (tested with 0.9.0).  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/waist-route-timing.py
"""

from math import sqrt

from flint import arb, ctx

from notes_common import SIGNS, UNITS, check, finish, rotation

ctx.prec = 200
R2 = arb(2).sqrt()
K = 1 + R2


# --- section 1: closed prefixes on the unit sphere ------------------------------------------------------------------------------
def cross(a, b):
    return [a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def half_tangent(legs):
    """Tangent of half the signed area enclosed by the legs with left right-angle turns and the closing great circle."""
    p, v = [arb(1), arb(0), arb(0)], [arb(0), arb(1), arb(0)]
    points = [p]
    for leg in legs:
        q = [leg.cos()*x + leg.sin()*y for x, y in zip(p, v)]
        w = [leg.cos()*y - leg.sin()*x for x, y in zip(p, v)]
        points.append(q)
        p, v = q, cross(q, w)
    total = arb(0)
    a = points[0]
    for b, c in zip(points[1:], points[2:]):
        total += (dot(a, cross(b, c))/(1 + dot(a, b) + dot(b, c) + dot(c, a))).atan()
    return total.tan()


ok = True
for e in (arb(1)/8, arb(1)/50, arb(3)/10):
    b = 2*(K*e.tan()).atan()
    s = e/3
    ok = ok and half_tangent([e, b, e]).overlaps(K*e.tan()*e.sin()) and half_tangent([b, b]).overlaps((b/2).tan()**2)
    ok = ok and half_tangent([e, s]).overlaps((e/2).tan()*(s/2).tan())
    m = K*e.tan()*(e/2).tan()
    c, d, j = e.cos()*b.sin(), 1 + e.cos()*b.cos(), e.sin()
    y = (s/2).tan()
    ok = ok and half_tangent([e, b, s]).overlaps((m*(d + y*j) + y*c)/(d + y*j - m*y*c)) and (m*(1 + e.cos())).overlaps(K*e.tan()*e.sin())
check("half areas: tan(a/2) tan(b/2) for one turn, k tan(e) sin(e) for the legs (e, b, e)", ok)

# --- section 2: only the end is read ----------------------------------------------------------------------------------------------


def bisect(f, lo, hi, steps=170):
    """Root of an increasing function with f(lo) < 0 < f(hi); every sign is certified until the interval is too short."""
    lo, hi = arb(lo), arb(hi)
    assert f(lo) < 0 < f(hi)
    for _ in range(steps):
        mid = ((lo + hi)/2).mid()
        v = f(mid)
        if v < 0:
            lo = mid
        elif v > 0:
            hi = mid
        else:
            break
    return lo.union(hi)


def total(e):
    return e + (K*e.tan()).atan()


def first_leg(p):
    """E(p): the first leg of the route with two turns and half length p."""
    return bisect(lambda e: total(e) - p, 0, p)


def end_one(p):
    return (p/2).tan()**2


def end_two(p):
    e = first_leg(p)
    return K*e.tan()*e.sin()


b0 = (R2 - 1)/2
beta = (1 - 2*b0.sqrt())/(1 + 2*b0.sqrt())
check("beta = (1 - 2 sqrt b0)/(1 + 2 sqrt b0) = %s" % beta.str(12, radius=False),
      abs(beta - arb("0.0470218995009911")) < arb("1e-15") and b0.overlaps(K/(1 + K)**2))
last = None
for n in (8, 64, 512):
    p0 = arb(1)/n
    x = bisect(lambda d: end_two(p0 + d) - end_one(p0 - d), arb(0), p0*arb(1)/2, 60)/p0
    last = x
    assert abs(x - beta) < p0**2/40
check("the critical relative half-width for p0 = 1/512 is %s" % last.str(9, radius=False), abs(last - beta) < arb("1e-6"))
ok = True
for t, u in ((arb(1)/40, arb(1)/55), (arb(1)/9, arb(1)/70)):
    want = 2*(t - u)/((1 + t*t)*(1 + u*u)).sqrt()
    vectors = []
    for w in (t, u):
        a = 2*w.atan()
        vectors.append([[sum(m[r][c]*v for c, v in enumerate((arb(0), g*a.sin(), h*a.cos()))) for r in range(3)]
                        for g in (1, -1) for h in (1, -1) for s in SIGNS
                        for m in [[[arb(int(z)) for z in row] for row in rotation(UNITS[s])]]])
    least = min((sum((x - y)**2 for x, y in zip(v, w)).sqrt() for v in vectors[0] for w in vectors[1]), key=lambda z: z.mid())
    ok = ok and least.overlaps(want)
check("least distance of the gate images is 2 (a - b)/sqrt((1 + a^2)(1 + b^2))", ok)

# --- section 3: one common shutter ------------------------------------------------------------------------------------------------
lim = K/(K + 2)
x = bisect(lambda d: 2*d - (K*(p0 - d).tan()).atan(), arb(0), p0*arb(9)/10, 60)/p0
check("one shutter: k/(k + 2) = %s, for p0 = 1/512 %s" % (lim.str(10, radius=False), x.str(10, radius=False)),
      abs(lim - arb("0.546918160678027157")) < arb("1e-17") and abs(x - lim) < arb("1e-6"))

# --- section 4: the best time of the shutter --------------------------------------------------------------------------------------
c = 1/(2 + sqrt(2))


def one(x, p):
    return p*max(0.0, x - p)


def two(x, p):
    return c*p*max(0.0, x - c*p) if x <= (2 - c)*p else 2*(1 - c)*p*(x - 2*(1 - c)*p)


def spread(f, x, lo, hi, marks):
    """Least and greatest value of f(x, .) on [lo, hi]; f is quadratic between the marks."""
    pts = sorted({lo, hi, *(m for m in marks if lo < m < hi)})
    vals = [f(x, p) for p in pts]
    for a, b in zip(pts, pts[1:]):
        m = (a + b)/2
        fa, fm, fb = f(x, a + 1e-13), f(x, m), f(x, b - 1e-13)
        curve = fa - 2*fm + fb
        if abs(curve) > 1e-15:
            top = m - (fb - fa)/(2*curve)*(b - a)/2
            if a < top < b:
                vals.append(f(x, top))
    return min(vals), max(vals)


def gap(x, lo, hi):
    a, b = spread(one, x, lo, hi, [x]), spread(two, x, lo, hi, [x/c, x/(2 - c)])
    return max(0.0, b[0] - a[1], a[0] - b[1])


ok = True
for i in range(0, 60):
    rho = i/100
    lo, hi = 1 - rho, 1 + rho
    early = max(0.0, min(c*(1 - c)*lo*lo, c*hi*(lo - c*hi)))
    late = (1 - c)*hi*max(0.0, 2*(1 - c)*lo - hi)
    want = max(early, late)
    best = max(gap(2*lo*j/2000, lo, hi) for j in range(2001))
    at = gap(2*(1 - c)*lo + c*hi, lo, hi) if late > early else gap(lo, lo, hi)
    ok = ok and best <= want + 1e-9 and abs(at - want) < 1e-9
check("the optimal gap is max(E, L), reached at x = l or x = 2(1 - c) l + c u, for 60 relative errors", ok)
C = 1/(2 + R2)
y = 1 - C + ((1 - C)**2 - C).sqrt()
cr = (y - 1)/(y + 1)
check("the two times change order at the relative error %s" % cr.str(12, radius=False), abs(cr - arb("0.0750147505629")) < arb("1e-12"))

# --- section 5: the end and one or two shutters -----------------------------------------------------------------------------------
lam, mu = 1/(1 + K), 1 + 1/(2*K.sqrt())
one_s, two_s = (mu - lam)/(mu + lam), (2 - lam)/(2 + lam)
check("with the end: %s for one shutter, %s for two" % (one_s.str(12, radius=False), two_s.str(12, radius=False)),
      abs(one_s - arb("0.637214380240617879")) < arb("1e-17") and abs(two_s - arb("0.744520838205434129")) < arb("1e-17"))


def match(a):
    return 2*(K*a.tan()*a.sin()).sqrt().atan()


p0 = arb(1)/64
f1 = bisect(lambda d: first_leg(p0 + d) - (p0 - d) - bisect(lambda a: match(a) - (p0 - d), 0, p0), arb(0), p0*arb(9)/10, 50)/p0
f2 = bisect(lambda d: first_leg(p0 + d) - 2*(p0 - d), arb(0), p0*arb(9)/10, 50)/p0
check("for p0 = 1/64 the thresholds are %s and %s" % (f1.str(10, radius=False), f2.str(10, radius=False)),
      abs(f1 - arb("0.6371955798752")) < arb("1e-12") and abs(f2 - arb("0.7445046730907")) < arb("1e-12"))
finish()
