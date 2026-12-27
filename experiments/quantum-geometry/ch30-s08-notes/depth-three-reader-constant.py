#!/usr/bin/env python3
"""Certificate for the depth-three reader constant C_* (exact rational arithmetic).

Standard library only.  See depth-three-reader-constant.md for the formulas.
"""
from fractions import Fraction as F
from math import isqrt

checks = 0


def check(name, ok):
    global checks
    if not ok:
        raise SystemExit("FAIL " + name)
    checks += 1
    print("ok  ", name)


SCALE = 10**25
r = isqrt(80*SCALE**2)
KLO, KHI = 9 + F(r, SCALE), 9 + F(r+1, SCALE)       # K = 9 + 4 sqrt 5
check("K = 9 + 4 sqrt 5 enclosed, K + 1/K = 18",
      (KLO-9)**2 < 80 < (KHI-9)**2 and KLO + 1/KHI < 18 < KHI + 1/KLO)
N = 4581161


def cs(u):
    return (1-u*u)/(1+u*u), 2*u/(1+u*u)


# ---- lower bound from one short arc, evaluated directly from the readings
def readings(t):
    """The four labelled readings at the point t = (cos, sin)."""
    out = []
    for c, s in (t, (F(-7, 25)*t[0]+F(24, 25)*t[1], F(-24, 25)*t[0]-F(7, 25)*t[1])):
        out += [15*abs(s)/(34+16*c), 15*abs(s)/(34-16*c)]
    return out


def turn(p, q):
    return p[0]*q[0]-p[1]*q[1], p[1]*q[0]+p[0]*q[1]


def arc(t, v):
    p, q = (readings(turn(cs(t*v), cs(w))) for w in (-t, t))
    return max(abs(x-y) for x, y in zip(p, q))


t0, v0 = F("0.000465068842014670"), F("0.3101868629539515")
low = 4*t0*KLO/((1+KHI**2*t0**2)*arc(t0, v0))
check("one explicit arc gives C_* > 69.41513230527", low > F("69.41513230527"))
BOUND = F("69.41513230")

# ---- the branches that need no subdivision
check("s >= 3/5: sqrt(4581161)/42 < 69.41513230", N < (42*BOUND)**2)
check("2/25 <= s <= 3/5: (25/2)/g(0,4/5) < 69.41513230",
      F(25, 2)*(900+256*F(16, 25)) < BOUND*240*F(4, 5))
TMAX = F(41, 1000)
check("s < 2/25 implies t < 41/1000, and there Kt < 1", cs(TMAX)[1] > F(2, 25) and KHI*TMAX < 1)
xlow, q = cs(TMAX)[0], F(3, 5)
check("both settings on one side of zero: K/g(3/5,x) < 69.41513230",
      KHI*(900+256*(q*q+1)+1088*q) < BOUND*15*(34*q+16*xlow))


# ---- rectangle cover of the remaining branch outside a small box
def closed(a, b, l, u):
    """M/max(A,B) < BOUND on t in [a,b], v in [l,u]."""
    xmin, xmax = cs(b)[0], cs(a)[0]
    cmin, ymax = cs(b*u)
    cmax = cs(a*l)[0]
    qlo = (7*cmin-24*ymax)/25
    assert qlo > 0
    same = 15*(34*qlo+16*xmin)/(900+256*(qlo*qlo+xmax*xmax)+1088*qlo*xmax)
    fold = 15*l*(1+a*a)/(1+(b*u)**2)*(34*xmin-16*cmax)/(34-16*cmin*xmin)**2
    return KHI*(1+a*a)/(1+(KLO*a)**2) < BOUND*max(same, fold)


KLO_FULL, KHI_FULL = KLO, KHI
KLO, KHI = F("17.94427190999"), F("17.94427191001")   # shorter rationals, same enclosure
check("shorter enclosure of K used in the cover", (KLO-9)**2 < 80 < (KHI-9)**2)
T = [F(0), F("0.00044"), F("0.00049"), TMAX]
V = [F(0), F("0.309"), F("0.312"), F(1)]
todo = [(T[i], T[i+1], V[j], V[j+1]) for i in range(3) for j in range(3) if (i, j) != (1, 1)]
leaves = 0
area = F(0)
while todo:
    a, b, l, u = todo.pop()
    if closed(a, b, l, u):
        leaves += 1
        area += (b-a)*(u-l)
    elif b-a > (u-l)/32:
        m = (a+b)/2
        todo += [(a, m, l, u), (m, b, l, u)]
    else:
        m = (l+u)/2
        todo += [(a, b, l, m), (a, b, m, u)]
check(f"{leaves} rectangles cover everything outside the box and stay below 69.41513230",
      area == TMAX - (T[2]-T[1])*(V[2]-V[1]))
KLO, KHI = KLO_FULL, KHI_FULL


# ---- second-order interval jets on the box
class I:
    def __init__(s, a, b=None):
        s.a = F(a)
        s.b = s.a if b is None else F(b)

    def __add__(s, o):
        o = iv(o)
        return I(s.a+o.a, s.b+o.b)
    __radd__ = __add__

    def __neg__(s):
        return I(-s.b, -s.a)

    def __sub__(s, o):
        return s + -iv(o)

    def __mul__(s, o):
        o = iv(o)
        p = (s.a*o.a, s.a*o.b, s.b*o.a, s.b*o.b)
        return I(min(p), max(p))
    __rmul__ = __mul__

    def inv(s):
        assert s.a*s.b > 0
        return I(1/s.b, 1/s.a)


def iv(x):
    return x if isinstance(x, I) else I(x)


ORD = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]


class J:
    """Taylor coefficients c[i,j] of dt^i dv^j, i+j <= 2."""
    def __init__(s, c):
        s.c = {k: iv(c.get(k, 0)) for k in ORD}

    def __add__(s, o):
        o = jt(o)
        return J({k: s.c[k]+o.c[k] for k in ORD})
    __radd__ = __add__

    def __neg__(s):
        return J({k: -s.c[k] for k in ORD})

    def __sub__(s, o):
        return s + -jt(o)

    def __rsub__(s, o):
        return -s + o

    def __mul__(s, o):
        o = jt(o)
        return J({(i, j): sum((s.c[a, b]*o.c[i-a, j-b] for a in range(i+1) for b in range(j+1)), I(0))
                  for i, j in ORD})
    __rmul__ = __mul__

    def __truediv__(s, o):
        o = jt(o)
        w = o.c[0, 0].inv()
        r = {}
        for i, j in ORD:
            r[i, j] = w*(s.c[i, j] - sum((o.c[a, b]*r[i-a, j-b] for a in range(i+1)
                                          for b in range(j+1) if a+b), I(0)))
        return J(r)


def jt(x):
    return x if isinstance(x, J) else J({(0, 0): x})


def fields(ti, vi):
    t, v = J({(0, 0): ti, (1, 0): 1}), J({(0, 0): vi, (0, 1): 1})
    x, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    w = t*v
    c, y = (1-w*w)/(1+w*w), 2*w/(1+w*w)
    q = (7*c-24*y)*F(1, 25)
    ys = v*(1+t*t)/(1+w*w)                          # y/s
    e, f = 34-16*c*x, 34+16*c*x
    A = 15*ys*(34*x-16*c)/(e*e-256*y*y*s*s)
    A2 = 15*ys*(34*x+16*c)/(f*f-256*y*y*s*s)
    B = 15*(34*q+16*x)/(900+256*(q*q+x*x)+1088*q*x)
    B2 = 15*(16*x-34*q)/(900+256*(q*q+x*x)-1088*q*x)
    K = I(KLO, KHI)
    M = jt(K)*(1+t*t)/(1+jt(K)*jt(K)*t*t)
    return A, B, A2, B2, M/B


def along(D, H):
    """First and second derivative in t of H(t,f(t)), where D(t,f(t)) = 0."""
    d, h = D.c, H.c
    p = -(d[1, 0]*d[0, 1].inv())
    pp = -((2*d[2, 0]+2*d[1, 1]*p+2*d[0, 2]*p*p)*d[0, 1].inv())
    return h[1, 0]+h[0, 1]*p, 2*h[2, 0]+2*h[1, 1]*p+2*h[0, 2]*p*p+h[0, 1]*pp


tb, vb = I(T[1], T[2]), I(V[1], V[2])
A, B, A2, B2, H = fields(tb, vb)
Dj = A-B
z = (0, 0)
check("on the box 0.25 < A, B < 0.27", all(F("0.25") < X.c[z].a and X.c[z].b < F("0.27") for X in (A, B)))
check("the other two divided differences stay below 0.10 and 0.12 in absolute value",
      abs(A2.c[z].a) < F("0.10") and abs(A2.c[z].b) < F("0.10")
      and abs(B2.c[z].a) < F("0.12") and abs(B2.c[z].b) < F("0.12"))
check("A increases and B decreases in v on the box", A.c[0, 1].a > 0 > B.c[0, 1].b)
check("A < B at v = 0.309 and A > B at v = 0.312 for every t in the box",
      (lambda f: (f[0]-f[1]).c[z].b)(fields(tb, I(V[1]))) < 0
      < (lambda f: (f[0]-f[1]).c[z].a)(fields(tb, I(V[2]))))
first, second = along(Dj, H)
check(f"H(t,f(t)) is strictly concave: second derivative in ({float(second.a):.1f}, {float(second.b):.1f})",
      second.b < 0)


def dH(t, vi):
    f = fields(I(t), vi)
    return along(f[0]-f[1], f[4])[0]


check("its derivative is positive at t = 0.00044 and negative at t = 0.00049",
      dH(T[1], vb).a > 0 > dH(T[2], vb).b)

# ---- the optimum in a tiny rectangle
ts = I("0.000465068842014668", "0.000465068842014672")
vs = I("0.3101868629539514", "0.3101868629539516")
lo, hi = fields(ts, I(vs.a)), fields(ts, I(vs.b))
check("the curve A = B crosses the tiny rectangle", (lo[0]-lo[1]).c[z].b < 0 < (hi[0]-hi[1]).c[z].a)
check("the stationary point lies in the tiny rectangle", dH(ts.a, vs).a > 0 > dH(ts.b, vs).b)
value = fields(ts, vs)[4].c[z]
check("69.41513230527513 < C_* < 69.41513230527515",
      F("69.41513230527513") < value.a and value.b < F("69.41513230527515"))
print(f"PASS {checks} checks")
