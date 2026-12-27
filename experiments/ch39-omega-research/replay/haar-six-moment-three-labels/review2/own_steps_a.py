"""Third reader: part A (4.1 of the review), exact and symbolic.

 1. rho(g h g'^-1), rho(g j), rho(h) from the quaternions.
 2. the six polynomials: every monomial flips under some left rho(k); Haar averages computed directly
    from the 84 sextic moments; they are sextic forms over |q|^6.
 3. the four classes exhaust the addresses (coset arithmetic, checked on label sets).
 4. every cell of the table, symbolically in the angles (reduction by c^2+s^2=1).
 5. coincidences between the classes: which rays of type c(z,z') agree, and the inverse formula.
Option --break=table / --break=haar must fail.
"""
import sys
from itertools import product

import sympy as sp

from own_base import *

BREAK = [a.split("=")[1] for a in sys.argv[1:] if a.startswith("--break=")]
ok_all = True


def check(name, cond):
    global ok_all
    print(("  ok    " if cond else "  FAIL  ") + name)
    ok_all &= bool(cond)


I = sp.I
c, s, d, t = sp.symbols("c s d t", real=True)      # (c,s) angle phi, (d,t) angle phi'


def red(e):
    e = sp.expand(e)
    e = sp.rem(e, c ** 2 + s ** 2 - 1, c) if e.has(c) else e
    e = sp.expand(e)
    e = sp.rem(e, d ** 2 + t ** 2 - 1, d) if e.has(d) else e
    return sp.expand(e)


def rx(co, si):
    return sp.Matrix([[1, 0, 0], [0, co, -si], [0, si, co]])


RH = sp.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
RK = [sp.eye(3), sp.diag(1, -1, -1), sp.diag(-1, 1, -1), sp.diag(-1, -1, 1)]


# ---------------------------------------------------------------- 1. matrices from quaternions
print("1. matrices")
check("rho(h) sends i->j->k->i", sp.Matrix(rot(H1)) == RH)
check("rho(i), rho(j), rho(k)", [sp.Matrix(rot(k)) for k in K4] == RK)


def smul(x, y):
    a0, b0, c0, d0 = x
    e0, f0, g0, h0 = y
    return (a0 * e0 - b0 * f0 - c0 * g0 - d0 * h0, a0 * f0 + b0 * e0 + c0 * h0 - d0 * g0,
            a0 * g0 - b0 * h0 + c0 * e0 + d0 * f0, a0 * h0 + b0 * g0 - c0 * f0 + d0 * e0)


def srot(q):
    qb = (q[0], -q[1], -q[2], -q[3])
    n = sum(x * x for x in q)
    cols = [smul(smul(q, v), qb)[1:] for v in ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))]
    return sp.Matrix(3, 3, lambda r, k: sp.cancel(sp.expand(cols[k][r]) / sp.expand(n)))


a, b, a1, b1 = sp.symbols("a b a1 b1", real=True)
CO = lambda x, y: (x * x - y * y) / (x * x + y * y)
SI = lambda x, y: 2 * x * y / (x * x + y * y)
g, gp = (a, b, 0, 0), (a1, b1, 0, 0)
gpb = (a1, -b1, 0, 0)
claimed = sp.Matrix([[0, -t, d], [c, -s * d, -s * t], [s, c * d, c * t]])
sub = {c: CO(a, b), s: SI(a, b), d: CO(a1, b1), t: SI(a1, b1)}
got = srot(smul(smul(g, (1, 1, 1, 1)), gpb))
check("rho(g h g'^-1) is the matrix of 4.1", sp.simplify(got - claimed.subs(sub)) == sp.zeros(3, 3))
got = srot(smul(g, (0, 0, 1, 0)))
claimed_j = sp.Matrix([[-1, 0, 0], [0, c, s], [0, s, -c]])
check("rho(g j) is the matrix of 4.1", sp.simplify(got - claimed_j.subs(sub)) == sp.zeros(3, 3))
check("both from Rx(phi) RH Rx(phi')^T, Rx(phi) diag", (rx(c, s) * RH * rx(d, t).T - claimed) == sp.zeros(3, 3)
      and rx(c, s) * RK[2] == claimed_j)


# ---------------------------------------------------------------- 2. the six polynomials
print("2. the six polynomials")


def F0(R):
    return R[0, 0] * (R[1, 1] ** 2 + R[2, 2] ** 2 - R[1, 2] ** 2 - R[2, 1] ** 2) \
        - 2 * (R[1, 1] * R[2, 2] + R[1, 2] * R[2, 1])


def F2(R):
    return R[1, 0] * R[1, 1] * R[1, 2]


def F3(R):
    return R[2, 0] * R[2, 1] * R[2, 2]


def G(R):
    return R[0, 0] * (R[1, 2] + R[2, 1])


def GA(R):
    return R[1, 2] * R[2, 1] * (R[1, 1] - R[2, 2])


def GB(R):
    return R[1, 2] * R[2, 1] * (R[1, 2] + R[2, 1])


POLY = {"F0": F0, "F2": F2, "F3": F3, "G": G, "GA": GA, "GB": GB}
r = sp.Matrix(3, 3, lambda i, j: sp.Symbol("r%d%d" % (i + 1, j + 1)))
SGN = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
q = sp.symbols("q0:4", real=True)
n2 = sum(x * x for x in q)
qb = (q[0], -q[1], -q[2], -q[3])
colsq = [smul(smul(q, v), qb)[1:] for v in ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))]
RQ = sp.Matrix(3, 3, lambda i, k: sp.expand(colsq[k][i]))   # |q|^2 R


def haar_of(polyR):
    """exact Haar average of a polynomial of degree <= 3 in the entries of R"""
    P = sp.Poly(polyR, *list(r))
    tot = 0
    for mon, co in P.terms():
        deg = sum(mon)
        assert deg <= 3
        e = co
        for idx, k in enumerate(mon):
            e *= RQ[idx // 3, idx % 3] ** k
        e = sp.Poly(sp.expand(e * n2 ** (3 - deg)), *q)
        assert e.is_zero or e.homogeneous_order() == 6
        for m6, c6 in e.terms():
            tot += c6 * sp.Rational(haar192(m6), 192)
    return sp.nsimplify(tot)


for nm, f in POLY.items():
    P = sp.Poly(f(r), *list(r))
    flips = []
    for mon, co in P.terms():
        rows = [sum(mon[3 * i + j] for j in range(3)) for i in range(3)]
        fl = [("1", "i", "j", "k")[u] for u in range(4)
              if (SGN[u][0] ** rows[0]) * (SGN[u][1] ** rows[1]) * (SGN[u][2] ** rows[2]) == -1]
        flips.append(fl)
    h0 = haar_of(f(r) + (r[0, 0] ** 2 if "haar" in BREAK else 0))
    check("%s: degree %d, each monomial flips under some left rho(k) %s, Haar average %s"
          % (nm, P.total_degree(), sorted(set(map(tuple, flips))), h0),
          all(flips) and h0 == 0 and P.total_degree() <= 3)
check("control: the average of r11^2 is 1/3, of the permanent 0, of the constant 1",
      haar_of(r[0, 0] ** 2) == sp.Rational(1, 3) and haar_of(r.per()) == 0 and haar_of(sp.Integer(1)) == 1)


# ---------------------------------------------------------------- 3. classes
print("3. the four classes exhaust the addresses")
samples = [((2, 1), (3, 1), (3, 2)), ((2, 1), (-1, 2), (4, 1)), ((2, 1), (2, 1), (5, 2)), ((2, 1), (3, 2), (4, 7))]
bad = 0
cnt = 0
for gs in samples:
    for es in product(range(3), repeat=3):
        ys = [label(g0, e0) for g0, e0 in zip(gs, es)]
        d0 = set(addresses(ys))
        S1 = set(TET)
        S2, S3, S4 = set(), set(), set()
        for x in range(3):
            for m in range(3):
                if m != es[x]:
                    for k in K4:
                        z = ray(mul(label(gs[x], m), k))
                        S2 |= {z, ray(conj(z))}
            for x2 in range(3):
                if x2 == x:
                    continue
                gx = (gs[x][0], gs[x][1], 0, 0)
                gy = (gs[x2][0], -gs[x2][1], 0, 0)
                if es[x] == es[x2]:
                    S3.add(ray(mul(gx, gy)))
                if (es[x] - es[x2]) % 3 == 1:
                    z = ray(mul(mul(gx, H1), gy))
                    S4 |= {z, ray(conj(z))}
        cnt += 1
        if (S1 | S2 | S3 | S4) != d0 or (S4 & (S1 | S2 | S3)):
            bad += 1
check("union of the classes is the address set and class D is disjoint from the rest (%d label sets)" % cnt, bad == 0)


# ---------------------------------------------------------------- 4. table
print("4. the table")
z, zp = c + I * s, d + I * t
sx, sxp = 2 * s * c, 2 * t * d
if "table" in BREAK:
    sx = 2 * s * c + s
Cm = claimed
rowsD = [("D: c", Cm, (sx * sxp, sx * sxp * z / 4, 0, -sx * sxp * z * zp / 4)),
         ("D: c^-1", Cm.T, (sx * sxp, sx * sxp * I * zp / 4, 0, -sx * sxp * z * zp / 4))]


def four(R):
    return (F0(R), F3(R) + I * F2(R), G(R), GB(R) - I * GA(R))


for nm, R, want in rowsD:
    v = four(R)
    check(nm, all(red(x - y) == 0 for x, y in zip(v, want)))
wj = (0, 0, -2 * s, s * (1 - z ** 2))
for u, sg in ((2, 1), (3, -1)):
    R = rx(c, s) * RK[u]
    v = four(R)
    check("B: g*%s and its inverse (a half turn: symmetric matrix)" % "1ijk"[u],
          all(red(x - sg * y) == 0 for x, y in zip(v, wj)) and R == R.T)
allzero = True
for m in range(3):
    for u in range(4):
        if m == 0 and u >= 2:
            continue
        R = rx(c, s) * RH ** m * RK[u]
        for Q in (R, R.T):
            allzero &= all(red(x) == 0 for x in four(Q))
check("the other B rays (m=1,2 all k; m=0 with k=1,i) and all inverses: zero; m=0,k=1 is also class C", allzero)
allzero = True
for m in range(3):
    for u in range(4):
        R = RH ** m * RK[u]
        allzero &= all(sp.expand(x) == 0 for x in four(R))
check("A: the twelve rays of T: zero", allzero)

# ---------------------------------------------------------------- 5. coincidences
print("5. rays of type c(z,z') = g h g'^-1")
# inverse: c(z,z')^-1 = c(i z', -i z)  <->  phi -> phi'+90, phi' -> phi-90
inv = claimed.subs({c: -t, s: d, d: s, t: -c}, simultaneous=True)
check("c(z,z')^-1 = c(i z', -i z)", (inv - claimed.T).applyfunc(sp.expand) == sp.zeros(3, 3))
check("c(z,z') determines z (first column) and z' (first row)",
      list(claimed[:, 0]) == [0, c, s] and list(claimed[0, :]) == [0, -t, d])
# e = (0,1,2): pairs (2,1),(3,2),(1,3).  Equal or mutually inverse only if ...
z1, z2, z3 = sp.symbols("z1 z2 z3")
prs = {(2, 1): (z2, z1), (3, 2): (z3, z2), (1, 3): (z1, z3)}
keys = list(prs)
msgs = []
good = True
for i0 in range(3):
    for j0 in range(i0):
        p, p2 = prs[keys[i0]], prs[keys[j0]]
        eq = sp.solve([p[0] - p2[0], p[1] - p2[1]], [z1, z2, z3], dict=True)
        # equal -> all z equal
        s0 = eq[0]
        vals = [zz.subs(s0) for zz in (z1, z2, z3)]
        good &= len(set(vals)) == 1
        iq = sp.solve([p2[0] - I * p[1], p2[1] + I * p[0]], [z1, z2, z3], dict=True)
        vals = [zz.subs(iq[0]) for zz in (z1, z2, z3)]
        good &= any(v == 0 for v in vals)      # some z is forced to be 0: impossible on the unit circle
        msgs.append((keys[i0], keys[j0], vals))
check("e=(0,1,2): two of the three pairs give one ray only if z1=z2=z3; they are never inverse to each other", good)
print("        (inverse pairs would force)", msgs)
# e1=e2 != e3: pairs (1,3),(2,3) or (3,1),(3,2)
good = True
for P, Q in (((z1, z3), (z2, z3)), ((z3, z1), (z3, z2))):
    iq = sp.solve([Q[0] - I * P[1], Q[1] + I * P[0]], [z1, z2, z3], dict=True)[0]
    good &= sp.simplify(z1.subs(iq) - z2.subs(iq)) == 0
check("e1=e2!=e3: inverse to each other only if z1=z2", good)
check("c = c^-1 exactly when z = i z'", sp.solve([z1 - I * z2, z2 + I * z1], [z1], dict=True) == [{z1: I * z2}])

print("RESULT: as stated" if ok_all else "RESULT: FAILED")
sys.exit(0 if ok_all else 1)
