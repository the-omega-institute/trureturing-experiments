"""Third reader: part B (4.2 of the review): the weights on the rays g_x h g_x'^-1 vanish.

 1. (E1) (E2) (G) (last column) against direct sums over the rays of real label sets, for random
    symmetric weights; the case z_2 = -z_3, where g_2 j = g_3 k is one ray, is reported separately.
 2. the case distinction and the identities for "two equal".
 3. the elimination of the review, step by step, as polynomial identities.
 4. a second elimination of my own (ratio of side lengths of the triangle z1 z2 z3).
 5. all pairs of rational points on the circle up to a bound: rank of the 4x3 system.
Option --break=e3 (drop E3'), --break=sign (wrong sign in E2) must fail.
"""
import random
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


# ---- exact complex numbers as pairs of Fractions
def cm(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def ca(*xs):
    return (sum(x[0] for x in xs), sum(x[1] for x in xs))


def cr(t, x):
    return (t * x[0], t * x[1])


CI = (Fr(0), Fr(1))


def F_all(R):
    f0 = R[0][0] * (R[1][1] ** 2 + R[2][2] ** 2 - R[1][2] ** 2 - R[2][1] ** 2) - 2 * (R[1][1] * R[2][2] + R[1][2] * R[2][1])
    f2 = R[1][0] * R[1][1] * R[1][2]
    f3 = R[2][0] * R[2][1] * R[2][2]
    g = R[0][0] * (R[1][2] + R[2][1])
    ga = R[1][2] * R[2][1] * (R[1][1] - R[2][2])
    gb = R[1][2] * R[2][1] * (R[1][2] + R[2][1])
    return f0, (f3, f2), g, (gb, -ga)


print("1. the four sums against the rays of real label sets")
rnd = random.Random(11692)
GS = [(2, 1), (3, 1), (-1, 2), (1, 3), (1, 2), (3, -1), (2, -1), (3, 2), (5, 1), (4, 7), (1, 8), (5, 2)]


def z_of(g):
    c, s = cs(g)
    return (c, s)


bad = {"E1": 0, "E2": 0, "G": 0, "last": 0}
bad_ray_def = 0
ncoinc = 0
nsets = 0
for trial in range(700):
    gs = [rnd.choice(GS) for _ in range(3)]
    es = [rnd.randrange(3) for _ in range(3)]
    if trial % 7 == 0:                         # force the shape z2 = -z3
        es = [0, 1, 2]
        gs[2] = (-gs[1][1], gs[1][0])
    ys = [label(g, e) for g, e in zip(gs, es)]
    d = addresses(ys)
    mu = {}
    for a in d:
        b = ray(conj(a))
        if b in mu:
            mu[a] = mu[b]
        else:
            mu[a] = Fr(rnd.randrange(-20, 21), rnd.randrange(1, 9))
    # direct sums over the rays
    S0, S23, SG, SL = Fr(0), (Fr(0), Fr(0)), Fr(0), (Fr(0), Fr(0))
    for a, w in mu.items():
        f0, f32, g, gg = F_all(rot(a))
        S0 += w * f0
        S23 = ca(S23, cr(w, f32))
        SG += w * g
        SL = ca(SL, cr(w, gg))
    # formula side: lambda for the distinct class-D pairs of rays
    sx = [2 * cs(g)[0] * cs(g)[1] for g in gs]
    zz = [z_of(g) for g in gs]
    seen = {}
    T1, T2, T3 = Fr(0), (Fr(0), Fr(0)), (Fr(0), Fr(0))
    for x in range(3):
        for y in range(3):
            if (es[x] - es[y]) % 3 == 1:
                a = ray(mul(mul((gs[x][0], gs[x][1], 0, 0), H1), (gs[y][0], -gs[y][1], 0, 0)))
                key = min(a, ray(conj(a)))
                if key in seen:
                    continue                    # same pair of rays: count once
                seen[key] = (x, y)
                lam = sx[x] * sx[y] * mu[a]
                if a == ray(conj(a)):
                    lam /= 2
                T1 += lam
                sgn = -1 if "sign" in BREAK else 1
                T2 = ca(T2, cr(lam, ca(zz[x], cr(sgn, cm(CI, zz[y])))))
                T3 = ca(T3, cr(lam, cm(zz[x], zz[y])))
    # D_x by rays, each pair of rays {g_x j, g_x k} counted once
    seenD = set()
    TG, TL = Fr(0), (Fr(0), Fr(0))
    TG_naive = Fr(0)
    for x in range(3):
        if es[x] == 0:
            continue
        rj, rk = label(gs[x], 0, QJ), label(gs[x], 0, QK)
        D = cs(gs[x])[1] * (mu[rj] - mu[rk])
        TG_naive += D
        key = frozenset((rj, rk))
        if key in seenD:
            continue
        seenD.add(key)
        TG += D
        z2 = cm(zz[x], zz[x])
        TL = ca(TL, cr(D, (1 - z2[0], -z2[1])))
    nsets += 1
    bad["E1"] += S0 != 2 * T1
    bad["E2"] += S23 != cr(Fr(1, 4), T2)
    bad["G"] += SG != -2 * TG
    bad["last"] += SL != ca(TL, cr(Fr(-1, 2), T3))
    if TG_naive != TG:
        bad_ray_def += 1
    if len(seenD) < sum(1 for e in es if e):
        ncoinc += 1
check("sum F0 = 2 (E1); sum (F3+iF2) = (E2)/4; sum G = -2 sum D; sum (GB-iGA) = sum D(1-z^2) - (1/2) sum lambda z z'"
      " on %d random label sets %s" % (nsets, bad), not any(bad.values()))
print("        label sets where two of the pairs {g_x j, g_x k} are the same two rays: %d; in %d of them the literal"
      % (ncoinc, bad_ray_def))
print("        'D_2 + D_3' of the review (weights taken from the rays) counts them twice")

print("2. two of the z equal")
z1, z2, z3, l21, l32, l13 = sp.symbols("z1 z2 z3 l21 l32 l13")
I = sp.I
E1 = l21 + l32 + l13
E2 = l21 * (z2 + I * z1) + l32 * (z3 + I * z2) + l13 * (z1 + I * z3)
check("z1=z2", sp.expand(E2.subs(z2, z1) - (1 + I) * z1 * E1 - (l32 + I * l13) * (z3 - z1)) == 0)
check("z2=z3", sp.expand(E2.subs(z3, z2) - (1 + I) * z2 * E1 - (I * l21 + l13) * (z1 - z2)) == 0)
check("z1=z3", sp.expand(E2.subs(z3, z1) - (1 + I) * z1 * E1 - (l21 + I * l32) * (z2 - z1)) == 0)
l1, l2 = sp.symbols("l1 l2")
check("e1=e2!=e3, pairs (1,3),(2,3) and (3,1),(3,2)",
      sp.expand((l1 * (z1 + I * z3) + l2 * (z2 + I * z3)).subs(l2, -l1) - l1 * (z1 - z2)) == 0 and
      sp.expand((l1 * (z3 + I * z1) + l2 * (z3 + I * z2)).subs(l2, -l1) - I * l1 * (z1 - z2)) == 0)

print("3. the review's elimination")
X, Y = sp.symbols("X Y", real=True)
A, B = 1 + X ** 2, 1 + Y ** 2
al = sp.Symbol("al", real=True)
u = (X + I) ** 2 / A
v = (Y + I) ** 2 / B
check("X=cot(alpha/2): e^{i alpha}=(X+i)^2/(1+X^2), 1-cos alpha=2/(1+X^2); at X=0 they give -1 and 2",
      sp.simplify(sp.re(sp.expand_complex(u)) - (X ** 2 - 1) / A) == 0 and
      sp.simplify(1 - (X ** 2 - 1) / A - 2 / A) == 0 and u.subs(X, 0) == -1 and (2 / A).subs(X, 0) == 2)
L21, L13 = 2 / A, -2 / B
L32 = sp.together(-L21 - L13)
check("lambda_32 = cos alpha - cos beta", sp.simplify(L32 - ((X ** 2 - 1) / A - (Y ** 2 - 1) / B)) == 0)
e1m = sp.simplify(L21 * (1 - (Y ** 2 - 1) / B) + L13 * (1 - (X ** 2 - 1) / A))
check("they solve (E1)-(E3')", e1m == 0)
E2n = L21 * (u + I) + L32 * (v + I * u) + L13 * (1 + I * v)
red = B * (Y - I) * (X + 1) + (A - B) * (X * Y + 1 + X - Y) - A * (X - I) * (Y - 1)
check("(E2) = 2(1+i)(X+i)(Y+i)/(A^2 B^2) * reduced equation",
      sp.expand(sp.together(E2n * A ** 2 * B ** 2) - 2 * (1 + I) * (X + I) * (Y + I) * red) == 0
      or sp.simplify(E2n * A ** 2 * B ** 2 - 2 * (1 + I) * (X + I) * (Y + I) * red) == 0)
redx = sp.expand(red)
im = sp.expand(redx.coeff(I, 1)) if False else sp.im(sp.expand_complex(red))
re_ = sp.re(sp.expand_complex(red))
im, re_ = sp.expand(im), sp.expand(re_)
check("imaginary part is A(Y-1) - B(X+1)", sp.expand(im - (A * (Y - 1) - B * (X + 1))) == 0)
P1 = X ** 2 * Y + X ** 2 - 2 * Y ** 2 + Y - 1
P2 = X * Y ** 2 + 2 * X ** 2 - Y ** 2 + X + 1
W = sp.Symbol("W")
# real part with B(X+1)=A(Y-1)=W
check("real part becomes (Y-X)W + (A-B)(XY+1+X-Y)",
      sp.expand(re_ - (B * Y * (X + 1) + (A - B) * (X * Y + 1 + X - Y) - A * X * (Y - 1))) == 0)
check("W = B(X+1) gives the first equation, W = A(Y-1) the second (after division by X-Y)",
      sp.expand(((Y - X) * B * (X + 1) + (A - B) * (X * Y + 1 + X - Y)) - (X - Y) * P1) == 0 and
      sp.expand(((Y - X) * A * (Y - 1) + (A - B) * (X * Y + 1 + X - Y)) - (X - Y) * P2) == 0)
check("(Y+1)*second - 2*first = (Y^2+1)(X(Y+1)-(Y-3))",
      sp.expand((Y + 1) * P2 - 2 * P1 - (Y ** 2 + 1) * (X * (Y + 1) - (Y - 3))) == 0)
check("Y=-1 is impossible; X=(Y-3)/(Y+1) in the first gives -2(Y-1)(Y^2+Y+4)/(Y+1)",
      sp.simplify(P1.subs(X, (Y - 3) / (Y + 1)) + 2 * (Y - 1) * (Y ** 2 + Y + 4) / (Y + 1)) == 0
      and sp.discriminant(Y ** 2 + Y + 4, Y) == -15)
check("(X,Y)=(-1,1) solves the reduced equation", sp.expand(red.subs({X: -1, Y: 1})) == 0)
gb = sp.groebner([im, sp.cancel(sp.expand(re_ + 0))], X, Y, order="lex")
sols = sp.solve_poly_system([P1, P2], X, Y)
realsols = [s for s in sols if all(sp.im(sp.nsimplify(sp.N(t, 30), rational=False)) == 0 or t.is_real for t in s)]
check("the two equations have the only real solution (-1,1): %s" % [tuple(map(str, s)) for s in sols],
      [tuple(s) for s in sols if all(t.is_real for t in s)] == [(-1, 1)])

print("4. a second elimination (side lengths)")
# a=z2-z1, b=z3-z2, c=z1-z3, a+b+c=0.  (E1)-(E3'): l21|c|^2 + l13|a|^2 = 0.
# (E1),(E2): -l21(b+ia) + l13(c+ib) = 0.  With l21=|a|^2, l13=-|c|^2 and k=c/a, r=|k|^2:
k, kb, rr = sp.symbols("k kb r")
aa = sp.Symbol("a")
expr = (1 * (-(1 + k) + I) + rr * (k - I * (1 + k)))      # |a|^2(b+ia)+|c|^2(c+ib), divided by |a|^2 a, b=-(1+k)a
check("|a|^2(b+ia)+|c|^2(c+ib)=0 divided by |a|^2 a:  k((1-i)r-1) = i r + 1 - i",
      sp.expand(expr - (k * ((1 - I) * rr - 1) - (I * rr + 1 - I))) == 0)
r = sp.Symbol("r", real=True)
modeq = sp.expand(r * sp.expand(((1 - I) * r - 1) * ((1 + I) * r - 1)) - sp.expand((I * r + 1 - I) * (-I * r + 1 + I)))
check("squared moduli: 2r^3-3r^2+3r-2 = (r-1)(2r^2-r+2), discriminant of the quadratic %s"
      % sp.discriminant(2 * r ** 2 - r + 2, r),
      sp.expand(modeq - (r - 1) * (2 * r ** 2 - r + 2)) == 0 and sp.discriminant(2 * r ** 2 - r + 2, r) < 0)
check("r=1 gives k = i, i.e. z1-z3 = i(z2-z1): right isosceles triangle, z3=-z2, z2=-i z1, z3=i z1",
      sp.simplify((I * 1 + 1 - I) / ((1 - I) - 1) - I) == 0 and sp.expand((z1 - I * z1) - I * (-I * z1 - z1)) == 0)
# on the circle with z1=1, z1-z3=i(z2-1): z3=1-i z2+i; |z3|=1
ph = sp.Symbol("ph", real=True)
zz2 = sp.cos(ph) + I * sp.sin(ph)
zz3 = 1 - I * zz2 + I
m2 = sp.simplify(sp.expand_complex(sp.expand(zz3 * sp.conjugate(zz3))))
check("|1+i-i z2|^2 = 3+2 sin-2 cos, equal to 1 only for z2=1 or z2=-i",
      sp.simplify(m2 - (3 + 2 * sp.sin(ph) - 2 * sp.cos(ph))) == 0
      and sp.simplify((sp.sin(ph) - sp.cos(ph) + 1).subs(ph, -sp.pi / 2)) == 0
      and set(sp.solveset(sp.sin(ph) - sp.cos(ph) + 1, ph, sp.Interval.Ropen(0, 2 * sp.pi))) == {0, 3 * sp.pi / 2})

print("5. rational points on the circle")


def pts(bound):
    s = set()
    for a in range(0, bound + 1):
        for b in range(0, bound + 1):
            if a == b == 0 or gcd(a, b) != 1:
                continue
            for sa in (1, -1):
                n = a * a + b * b
                re0, im0 = a * a - b * b, 2 * a * b * sa
                s.add((Fr(re0, n), Fr(im0, n)))
                s.add((Fr(-im0, n), Fr(re0, n)))
                s.add((Fr(-re0, n), Fr(-im0, n)))
                s.add((Fr(im0, n), Fr(-re0, n)))
    return sorted(s)


PT = pts(16)
one = (Fr(1), Fr(0))


def det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


coll = []
exc = []
tot = 0
for uu in PT:
    if uu == one:
        continue
    for vv in PT:
        if vv == one or vv == uu:
            continue
        tot += 1
        # columns l21, l32, l13
        p21 = (uu[0], uu[1] + 1)                    # u + i
        p32 = (vv[0] - uu[1], vv[1] + uu[0])        # v + i u
        p13 = (1 - vv[1], vv[0])                    # 1 + i v
        m = [[1, 1, 1], [p21[0], p32[0], p13[0]], [p21[1], p32[1], p13[1]]]
        # det of (E1),(E2) = cross product, computed cheaply
        dt = (p32[0] - p21[0]) * (p13[1] - p21[1]) - (p32[1] - p21[1]) * (p13[0] - p21[0])
        if dt != 0:
            continue
        coll.append((uu, vv))
        r3 = [vv[0], 1, uu[0]]                      # (E3'): cos beta, 1, cos alpha
        if "e3" in BREAK:
            exc.append((uu, vv))
            continue
        minors = [det3([m[0], m[1], r3]), det3([m[0], m[2], r3])]
        if all(x == 0 for x in minors):
            exc.append((uu, vv))
print("        %d points, %d ordered pairs (z2/z1, z3/z1), (E1)(E2) dependent for %d of them" % (len(PT), tot, len(coll)))
print("        exceptions with (E3'):", [tuple(tuple(map(str, t)) for t in e) for e in exc[:4]])
check("the only exception is z2=-i z1, z3=i z1", exc == [((Fr(0), Fr(-1)), (Fr(0), Fr(1)))])
# there the full (E3) decides
lam = (1, 0, -1)
val = ca(cr(lam[0], (Fr(0), Fr(-1))), cr(lam[2], (Fr(0), Fr(1))))
check("at the exception lambda=(1,0,-1) solves (E1)(E2)(E3') but sum lambda z z' = -2i z1^2, while its right side is 0",
      val == (0, -2))
# and there g2 j and g3 k are the same ray
hit = 0
for g in ((2, 1), (4, 3), (5, 2), (7, 3)):
    z = g
    g2 = (z[0] + z[1], z[1] - z[0])       # times (1-i): angle -90
    g3 = (z[0] - z[1], z[1] + z[0])       # times (1+i): angle +90
    c1, s1 = cs(z)
    assert cs(g2) == (s1, -c1) and cs(g3) == (-s1, c1)
    hit += label(g2, 0, QJ) == label(g3, 0, QK) and label(g2, 0, QK) == label(g3, 0, QJ)
check("at the exception g2 j = g3 k and g2 k = g3 j as rays (so D_2 must be counted once)", hit == 4)

print("RESULT: as stated" if ok_all else "RESULT: FAILED")
sys.exit(0 if ok_all else 1)
