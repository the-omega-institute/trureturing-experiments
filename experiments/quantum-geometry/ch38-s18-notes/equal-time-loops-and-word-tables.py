"""Checks for equal-time-loops-and-word-tables.md.

Needs python-flint (tested with 0.9.0).  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/equal-time-loops-and-word-tables.py
"""

from fractions import Fraction as F
from itertools import product
from math import comb

from flint import acb, arb, ctx

from notes_common import SIGNS, UNITS, check, finish, mm, rotation

ctx.prec = 128
ONE = arb(1)
LEGS3 = tuple(2*(ONE/n).atan() for n in (20, 15, 3))
S = sum(LEGS3)
H = LEGS3[0].cos()*LEGS3[1].cos()*LEGS3[2].cos()
P = (S + (2*H - S.cos()).acos())/2
LEGS2 = (P, S - P)
check("H = 178752/226565 and cos p cos q = H for p + q = x + y + z", H.overlaps(arb(178752)/226565) and (LEGS2[0].cos()*LEGS2[1].cos()).overlaps(H))


# --- section 1: heights along the two routes ----------------------------------------------------------------------------------------
def heights(u):
    """Coordinates of the axis of revolution in the leg bases of the two routes."""
    a = u.sin()
    three = (a, -u.cos(), arb(0), arb(0))
    end = (u - LEGS3[0]).sin()*LEGS3[1].cos()*LEGS3[2].cos()
    k1 = a*P.tan()
    k2 = (end - a*LEGS2[1].cos()/P.cos())/LEGS2[1].sin()
    return three, (a, k1, k2), end


def run(axis, legs, panels):
    """Length on the surface and the final height; asserts |height| < 1/sqrt 2 on the way."""
    h, total = axis[0], arb(0)
    for leg, k in zip(legs, axis[1:]):
        width = leg/panels
        for j in range(panels):
            s = width*(2*j + 1)/2 + width/2*arb(0, 1)
            v, dv = h*s.cos() + k*s.sin(), k*s.cos() - h*s.sin()
            r = 1 - v*v
            assert r > ONE/2
            m2 = dv*dv/r
            total += width*((m2 + (1 - m2)*(1 - 1/(2*r).sqrt())**2)/2).sqrt()
        h = h*leg.cos() + k*leg.sin()
    return total, h


LOW, HIGH = arb("0.1266"), arb("0.1269")
ok = True
for u in (LOW, HIGH, LOW.union(HIGH)):
    three, two, end = heights(u)
    ok = ok and two[0]**2 + two[1]**2 + two[2]**2 < 1
    ok = ok and run(three, LEGS3, 32)[1].overlaps(end) and run(two, LEGS2, 32)[1].overlaps(end)
    ok = ok and abs(end) < three[0] and three[0]/((1 + H)/2).sqrt() < 1/arb(2).sqrt()
check("both routes and the closing arc stay in the regular zone for 0.1266 <= u <= 0.1269", ok)
delta = []
for u in (LOW, HIGH):
    three, two, _ = heights(u)
    delta.append(run(three, LEGS3, 4096)[0] - run(two, LEGS2, 4096)[0])
check("the length difference is %s at u = 0.1266 and %s at u = 0.1269" % (delta[0].str(4), delta[1].str(4)),
      delta[0] > 0 > delta[1])


# --- section 2: transport -----------------------------------------------------------------------------------------------------------
def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def transport(legs):
    """Matrix of the closed transport on the tangent space e1, e2, e3 at e0."""
    basis = [[arb(int(i == j)) for i in range(4)] for j in range(4)]
    points = [basis[0]]
    for leg, axis in zip(legs, basis[1:]):
        points.append([leg.cos()*x + leg.sin()*y for x, y in zip(points[-1], axis)])
    cols = []
    for v in basis[1:]:
        for a, b in zip(points, points[1:] + points[:1]):
            c = dot(v, b)/(1 + dot(a, b))
            v = [x - c*(y + z) for x, y, z in zip(v, a, b)]
        cols.append(v)
    return [[cols[j][i + 1] for j in range(3)] for i in range(3)]


def cos2_half(legs):
    out = 2/(1 + H)
    for x in legs:
        out *= (1 + x.cos())/2
    return out


ok, angle = True, []
for legs in (LEGS2, LEGS3):
    u = transport(legs)
    trace = u[0][0] + u[1][1] + u[2][2]
    ok = ok and trace.overlaps(4*cos2_half(legs) - 1)
    angle.append(2*cos2_half(legs).sqrt().acos())
check("cos^2(A/2) = 2/(1 + H) times the product of cos^2(leg/2) for both loops", ok)
G = 4*(cos2_half(LEGS3) - cos2_half(LEGS2))/3
check("the normalized traces differ by G = %s" % G.str(12, radius=False), abs(G - arb("0.001278599185755")) < arb("1e-14"))

# --- section 3: eight right gates ---------------------------------------------------------------------------------------------------


def skew(v):
    a, b, c = v
    return ((0, -c, b), (c, 0, -a), (-b, a, 0))


def rodrigues(n, c, s):
    k = skew(n)
    return tuple(tuple((c if i == j else 0) + (1 - c)*n[i]*n[j] + s*k[i][j] for j in range(3)) for i in range(3))


def report(n, c, s):
    u = rodrigues(n, c, s)
    return {g: sum(mm(rotation(UNITS[g]), u)[i][i] for i in range(3))/3 for g in SIGNS}


ok = True
for n, c, s in (((F(2, 3), F(-2, 3), F(1, 3)), F(3, 5), F(4, 5)), ((F(6, 7), F(2, 7), F(-3, 7)), F(5, 13), F(-12, 13))):
    r = report(n, c, s)
    ok = ok and sum(r.values()) == 0
    ok = ok and all(r[g] - r[tuple(-x for x in g)] == F(-2, 3)*s*sum(x*y for x, y in zip(g, n)) for g in SIGNS)
check("the eight reports have the mean 0 and the stated odd part", ok)
x, y = report((F(1), F(0), F(0)), F(3, 5), F(4, 5)), report((F(1), F(0), F(0)), F(5, 13), F(12, 13))
check("equal coordinate axes attain |sin A - sin B|/3", all(abs(x[g] - y[g]) == abs(F(4, 5) - F(12, 13))/3 for g in SIGNS))
radius = (angle[0].sin() - angle[1].sin())/6
check("for the two loops |sin A - sin B|/6 = %s" % radius.str(10, radius=False), abs(radius - arb("0.00457813638805")) < arb("1e-14") and angle[0] < arb.pi()/2)


# --- section 4: six readings of one zero ---------------------------------------------------------------------------------------------
def chebyshev(n, c):
    a, b = 1, c
    for _ in range(n - 1):
        a, b = b, 2*c*b - a
    return b


COEF = [F((-1)**(6 - j)*comb(12, 2*j), comb(6, j)) for j in range(7)]
ok = COEF == [1, -11, 33, F(-231, 5), 33, -11, 1]
for i in range(7):
    p = F(i, 7)
    ok = ok and sum(COEF[sum(w)]*p**sum(w)*(1 - p)**(6 - sum(w)) for w in product((0, 1), repeat=6)) == chebyshev(6, 2*p - 1)
check("the table with the seven coefficients has the mean T_6(2p - 1) over the 64 words", ok)
amp = 1/max(map(abs, COEF))
check("the largest amplitude is 5/231 and the gain is 46.2", amp == F(5, 231) and 1/amp == F(462, 10))
gam = [z.imag for z in acb.zeta_zeros(1, 512)]
for m in (2, 6):
    mean = sum((6*g*arb(m).log()).cos() for g in gam)/512
    est = -2*arb.pi()*512*mean/gam[-1]
    print("     m = %d, first 512 zeros: calibrated mean %s, limit %s" % (m, est.str(7, radius=False), "log(2)/8 = 0.08664" if m == 2 else "0"))
finish()
