"""Third reader: parts C and D (4.3, 4.4 of the review), exact.

 1. the matrix coefficients used in the table of 4.3, as explicit polynomials in R, against D^l(R)f = f o R^-1.
 2. every cell of the five-row table, symbolically in the angle.
 3. sums over the label pairs of random symmetric p against the five equations (27 choices of e).
 4. elimination of t: exactly (1)-(4); and (1)-(4) split into three systems, one for each m:
        sum_{x: e_x != m} s_x bh_{x,m} = 0 ,   sum_{x: e_x != m} q_x bh_{x,m} = 1/6 .
 5. consequences: solvability, the closed form 1/(3 s_x (tan phi_x - tan phi_w)), signs; the note's closed form.
 6. random laws (neither symmetric nor coset uniform) of real label sets: the bh solve the systems.
Options --break=table, --break=split, --break=law must fail.
"""
import random
import sys
from itertools import product, permutations

import sympy as sp

from own_base import *

BREAK = [a.split("=")[1] for a in sys.argv[1:] if a.startswith("--break=")]
ok_all = True


def check(name, cond):
    global ok_all
    print(("  ok    " if cond else "  FAIL  ") + name)
    ok_all &= bool(cond)


# ------------------------------------------------ polynomials in the entries of R (R[i][j], columns = images)
def Yc(R, a):
    return R[1][a] * R[2][a]


def W3(R):
    t = 0
    for a in range(3):
        b, c = (a + 1) % 3, (a + 2) % 3
        t += R[0][a] * (R[1][b] * R[1][c] - R[2][b] * R[2][c])
    return t


def perm(R):
    return sum(R[0][p[0]] * R[1][p[1]] * R[2][p[2]] for p in permutations(range(3)))


def ff(R):
    return R[1][1] * R[2][2] + R[1][2] * R[2][1]


def Mblock(R):
    """2 x (matrix of D^2(R) on E) with rows/cols eps1 = (2x^2-y^2-z^2)/sqrt3, eps2 = y^2-z^2:
    returned as (M11, M12/sqrt3, M21/sqrt3, M22) so that everything stays rational."""
    S = [[R[i][j] * R[i][j] for j in range(3)] for i in range(3)]
    e1, e2 = (2, -1, -1), (0, 1, -1)
    bil = lambda u, v: sum(u[i] * S[i][j] * v[j] for i in range(3) for j in range(3))
    # <eps_i, D eps_j> = (1/2) eps_i^T S eps_j  (norm^2 of coefficient vectors is 2);  eps1 carries 1/sqrt3
    return bil(e1, e1) * sp.Rational(1, 6), bil(e1, e2) * sp.Rational(1, 6), bil(e2, e1) * sp.Rational(1, 6), \
        bil(e2, e2) * sp.Rational(1, 2)


# five rows.  Complex numbers of Q(omega) are written as (re, im/sqrt3)
def rows(R):
    m11, m12, m21, m22 = Mblock(R)
    beta = ((m11 - m22) * sp.Rational(1, 2), (m21 + m12) * sp.Rational(1, 2))
    r2 = 1 - perm(R)
    # E -> f : zeta = z1 + i z2 -> z1*sqrt3*R21R31 + z2*(R22R32-R23R33) = Im((A+iB) zeta) with B = sqrt3 R21R31, A = ...
    r3 = (Yc(R, 1) - Yc(R, 2), Yc(R, 0))          # (A, B/sqrt3)
    r4 = W3(R)
    r5 = R[0][0] - ff(R)
    return beta, r2, r3, r4, r5


print("1. the matrix coefficients from the definition D(R)f = f o R^-1")
x, y, z = sp.symbols("x y z")
Rs = sp.Matrix(3, 3, lambda i, j: sp.Symbol("r%d%d" % (i + 1, j + 1)))
RL = [[Rs[i, j] for j in range(3)] for i in range(3)]
V = sp.Matrix([x, y, z])
inv = Rs.T * V             # R^-1 (x,y,z)


def act(f):
    return sp.expand(f.subs({x: inv[0], y: inv[1], z: inv[2]}, simultaneous=True))


P = sp.Poly(act(2 * y * z), x, y, z)
check("<f,D^2 f> = R22R33+R23R32", sp.expand(P.coeff_monomial(y * z) / 2 - ff(RL)) == 0)
P = sp.Poly(act(x * y * z), x, y, z)
check("<v,D^3 v> = permanent", sp.expand(P.coeff_monomial(x * y * z) - perm(RL)) == 0)
check("<w,D^3 v> = coefficient(xy^2) - coefficient(xz^2)",
      sp.expand(P.coeff_monomial(x * y ** 2) - P.coeff_monomial(x * z ** 2) - W3(RL)) == 0)
P = sp.Poly(act(y ** 2 - z ** 2), x, y, z)
check("<f,D^2 eps2> = R22R32-R23R33", sp.expand(P.coeff_monomial(y * z) / 2 - (Yc(RL, 1) - Yc(RL, 2))) == 0)
P = sp.Poly(act(2 * x ** 2 - y ** 2 - z ** 2), x, y, z)
check("<f,D^2 eps1> = (2 Y1-Y2-Y3)/sqrt3 = sqrt3 Y1 because Y1+Y2+Y3=0",
      sp.expand(P.coeff_monomial(y * z) / 2 - (2 * Yc(RL, 0) - Yc(RL, 1) - Yc(RL, 2))) == 0)
# rho(h) acts on E as omega with eps1->1, eps2->+i
RH = [[0, 0, 1], [1, 0, 0], [0, 1, 0]]
m = Mblock(RH)
check("D^2(rho(h)) on E is multiplication by omega (eps1=1, eps2=+i): %s" % (m,),
      m == (sp.Rational(-1, 2), sp.Rational(-1, 2), sp.Rational(1, 2), sp.Rational(-1, 2)))

# ------------------------------------------------ 2. table
print("2. the five-row table")
c, s = sp.symbols("c s", real=True)


def red(e):
    e = sp.expand(e)
    return sp.expand(sp.rem(e, c ** 2 + s ** 2 - 1, c)) if e.has(c) else e


Rx = sp.Matrix([[1, 0, 0], [0, c, -s], [0, s, c]])
RHm = sp.Matrix(RH)
RK = [sp.eye(3), sp.diag(1, -1, -1), sp.diag(-1, 1, -1), sp.diag(-1, -1, 1)]
ETA = [1, 1, -1, -1]
qx, sx = s ** 2, 2 * s * c
OM = [(sp.Integer(1), sp.Integer(0)), (sp.Rational(-1, 2), sp.Rational(1, 2)), (sp.Rational(-1, 2), sp.Rational(-1, 2))]
sig, sigp = 1, -1
if "table" in BREAK:
    sigp = 1
tolist = lambda M: [[M[i, j] for j in range(3)] for i in range(3)]


def want(m, k, inverse):
    w = OM[m]
    beta = (qx * w[0], -qx * w[1])                          # q conj(omega^m)
    if not inverse:
        return beta, 2 * qx, (sig * sx * w[0], sig * sx * w[1]), sigp * sx, (2 * ETA[k] * qx if m == 0 else 0)
    e = -ETA[k] if m == 0 else 0
    return beta, 2 * qx, (sig * e * sx, 0), sigp * e * sx, (2 * ETA[k] * qx if m == 0 else 0)


def flat(t):
    out = []
    for u in t:
        out += list(u) if isinstance(u, tuple) else [u]
    return out


good = True
for m in range(3):
    for k in range(4):
        R = Rx * RHm ** m * RK[k]
        for Q, iv in ((R, False), (R.T, True)):
            got = flat(rows(tolist(Q)))
            good &= all(red(a - b) == 0 for a, b in zip(got, flat(want(m, k, iv))))
check("class B, all m, k, and inverses", good)
got = flat(rows(tolist(Rx)))
check("class C (rotation by psi about i)", all(red(a - b) == 0 for a, b in zip(got, [s ** 2, 0, 2 * s ** 2, sig * 2 * s * c, 0, -2 * s * c, 2 * s ** 2])))
good = True
for m in range(3):
    for k in range(4):
        good &= all(sp.expand(t) == 0 for t in flat(rows(tolist(RHm ** m * RK[k]))))
check("class A (T): all zero", good)


# ------------------------------------------------ the split functions
def Am(R, m):
    i, j = ((1, 2), (0, 1), (2, 0))[m]
    return (-W3(R) + 2 * (Yc(R, i) - Yc(R, j))) * sp.Rational(1, 3)


def Nm(R, m):
    ent = (((0, 0), (1, 2), (2, 1)), ((0, 2), (1, 1), (2, 0)), ((0, 1), (1, 0), (2, 2)))[m]
    return sum(R[i][j] ** 2 for i, j in ent)


def Qm(R, m):
    return (Nm(R, m) - 1) * sp.Rational(1, 3) + (1 - perm(R)) * sp.Rational(1, 6)


def Kk(R):
    return R[0][0] - ff(R)


def F0(R):
    return R[0][0] * (R[1][1] ** 2 + R[2][2] ** 2 - R[1][2] ** 2 - R[2][1] ** 2) - 2 * (R[1][1] * R[2][2] + R[1][2] * R[2][1])


TR = lambda R: [[R[j][i] for j in range(3)] for i in range(3)]


def As(R, m):
    return (Am(R, m) + Am(TR(R), m)) * sp.Rational(1, 2)


def Bs(R, m):
    b = Qm(R, m)
    if m == 0:
        b = b - Kk(R) * sp.Rational(1, 2) + F0(R) * sp.Rational(1, 4)
    return b


print("3. the split functions A_m, B_m (degree <= 3 in R)")
d, t = sp.symbols("d t", real=True)


def red2(e):
    e = red(e)
    return sp.expand(sp.rem(sp.expand(e), d ** 2 + t ** 2 - 1, d)) if e.has(d) else e


good = True
for m in range(3):
    for k in range(4):
        for Q in (Rx * RHm ** m * RK[k], (Rx * RHm ** m * RK[k]).T):
            QL = tolist(Q)
            for n in range(3):
                if m == n == 0:
                    wa, wb = (0, 0) if k < 2 else (sx, 2 * qx)
                elif m == n:
                    wa, wb = sx / 2, qx
                else:
                    wa, wb = 0, 0
                good &= red(As(QL, n) - wa) == 0 and red(Bs(QL, n) - wb) == 0
check("class B: (A_m,B_m) = (s/2, q) on g h^m K and its inverse (m=1,2), (s, 2q) on {gj,gk} (m=0), zero elsewhere", good)
good = all(red(As(tolist(Rx), n)) == 0 and red(Bs(tolist(Rx), n)) == 0 for n in range(3))
good &= all(sp.expand(As(tolist(RHm ** m * RK[k]), n)) == 0 and sp.expand(Bs(tolist(RHm ** m * RK[k]), n)) == 0
            for m in range(3) for k in range(4) for n in range(3))
check("classes A and C: zero", good)
Cm = Rx * RHm * sp.Matrix([[1, 0, 0], [0, d, -t], [0, t, d]]).T
vals = [(red2(As(tolist(Cm), n)), red2(Bs(tolist(Cm), n))) for n in range(3)]
wantD = [(0, 0), (s * d * (c * d - s * t), s ** 2 * d ** 2), (c * t * (c * d - s * t), c ** 2 * t ** 2)]
check("class D, c = g h g'^-1: m=0 gives (0,0); m=1: sin.cos'.(cos(phi+phi'), sin.cos'); m=2: cos.sin'.(cos(phi+phi'), cos.sin')",
      all(red2(a[0] - b[0]) == 0 and red2(a[1] - b[1]) == 0 for a, b in zip(vals, wantD)))


def haar_poly(expr):
    """average over SO(3) of a polynomial of degree <=3 in r_ij, from the 84 moments"""
    q = sp.symbols("q0:4", real=True)
    n2 = sum(v * v for v in q)

    def sm(X, Y):
        a, b, cc, dd = X
        e, f, g, h = Y
        return (a * e - b * f - cc * g - dd * h, a * f + b * e + cc * h - dd * g,
                a * g - b * h + cc * e + dd * f, a * h + b * g - cc * f + dd * e)
    qb = (q[0], -q[1], -q[2], -q[3])
    cols = [sm(sm(q, v), qb)[1:] for v in ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))]
    RQ = [[sp.expand(cols[k][i]) for k in range(3)] for i in range(3)]
    PP = sp.Poly(sp.expand(expr), *list(Rs))
    tot = sp.Integer(0)
    for mon, co in PP.terms():
        deg = sum(mon)
        assert deg <= 3
        e = co * n2 ** (3 - deg)
        for idx, kk in enumerate(mon):
            e *= RQ[idx // 3][idx % 3] ** kk
        for m6, c6 in sp.Poly(sp.expand(e), *q).terms():
            tot += c6 * sp.Rational(haar192(m6), 192)
    return tot


avA = [haar_poly(As(RL, n)) for n in range(3)]
avB = [haar_poly(Bs(RL, n)) for n in range(3)]
check("Haar averages: A_m -> %s, B_m -> %s" % (avA, avB), avA == [0, 0, 0] and avB == [sp.Rational(1, 6)] * 3)

# ------------------------------------------------ 3b. random symmetric p
print("4. random symmetric p with zero weight on class-D pairs: the five sums")
rnd = random.Random(420)
GS = [(2, 1), (3, 1), (-1, 2), (1, 3), (1, 2), (3, -1), (2, -1), (3, 2), (5, 1), (4, 7), (1, 8), (5, 2)]


def fcm(a, b):               # (re, im/sqrt3) multiplication
    return (a[0] * b[0] - 3 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def fconj(a):
    return (a[0], -a[1])


OMF = [(Fr(1), Fr(0)), (Fr(-1, 2), Fr(1, 2)), (Fr(-1, 2), Fr(-1, 2))]


def frow(R):
    """rows() with Fractions"""
    S = [[R[i][j] ** 2 for j in range(3)] for i in range(3)]
    e1, e2 = (2, -1, -1), (0, 1, -1)
    bil = lambda u, v: sum(u[i] * S[i][j] * v[j] for i in range(3) for j in range(3))
    m11, m12, m21, m22 = bil(e1, e1) / 6, bil(e1, e2) / 6, bil(e2, e1) / 6, bil(e2, e2) / 2
    return [(m11 - m22) / 2, (m21 + m12) / 2, 1 - perm(R), Yc(R, 1) - Yc(R, 2), Yc(R, 0), W3(R), R[0][0] - ff(R)]


nbad = 0
nn = 0
elim_bad = 0
for es in product(range(3), repeat=3):
    for rep in range(3):
        gs = [rnd.choice(GS) for _ in range(3)]
        ys = [label(g, e) for g, e in zip(gs, es)]
        lab = OLD + ys
        p = {}
        for i in range(11):
            for j in range(i + 1):
                w = Fr(rnd.randrange(-9, 10), rnd.randrange(1, 6))
                if i >= 8 and j >= 8 and es[i - 8] != es[j - 8]:
                    w = Fr(0)
                p[i, j] = p[j, i] = w
        tot = [Fr(0)] * 7
        for (i, j), w in p.items():
            if w:
                r = frow(rot(ray(mul(lab[i], conj(lab[j])))))
                tot = [a + w * b for a, b in zip(tot, r)]
        # b_{x,m}, b'_x
        bb = [[Fr(0)] * 3 for _ in range(3)]
        bp = [Fr(0)] * 3
        for xx in range(3):
            for u in range(8):
                a = ray(mul(ys[xx], conj(OLD[u])))
                found = 0
                for mm in range(3):
                    for k in range(4):
                        if ray(mul(label(gs[xx], mm), K4[k])) == a:
                            found += 1
                            bb[xx][mm] += p[8 + xx, u]
                            if mm == 0:
                                bp[xx] += ETA[k] * p[8 + xx, u]
                assert found == 1
            assert bb[xx][es[xx]] == 0
        C = [cs(g) for g in gs]
        q = [v[1] ** 2 for v in C]
        S = [2 * v[0] * v[1] for v in C]
        T = Fr(0)
        for a1 in range(3):
            for a2 in range(3):
                if a1 != a2 and es[a1] == es[a2]:
                    sd = C[a1][1] * C[a2][0] - C[a1][0] * C[a2][1]
                    T += p[8 + a1, 8 + a2] * sd ** 2
        beta = [(sum(bb[xx][mm] * OMF[mm][0] for mm in range(3)), sum(bb[xx][mm] * OMF[mm][1] for mm in range(3))) for xx in range(3)]
        B = [sum(bb[xx]) for xx in range(3)]
        w1 = (2 * sum(q[i] * beta[i][0] for i in range(3)) + T, -2 * sum(q[i] * beta[i][1] for i in range(3)))
        w2 = 4 * sum(q[i] * B[i] for i in range(3)) + 2 * T
        w3 = (sum(S[i] * (beta[i][0] - bp[i]) for i in range(3)), sum(S[i] * beta[i][1] for i in range(3)))
        w4 = -sum(S[i] * (B[i] - bp[i]) for i in range(3))
        w5 = 4 * sum(q[i] * bp[i] for i in range(3)) + 2 * T
        nn += 1
        nbad += tot != [w1[0], w1[1], w2, w3[0], w3[1], w4, w5]
        # elimination of t:  uh_x = 2(beta_x - b'_x)
        uh = [(2 * (beta[i][0] - bp[i]), 2 * beta[i][1]) for i in range(3)]
        bh = [[2 * bb[i][0] - 2 * bp[i], 2 * bb[i][1], 2 * bb[i][2]] for i in range(3)]
        lhs1 = (sum(q[i] * uh[i][0] for i in range(3)), sum(q[i] * uh[i][1] for i in range(3)))
        ok = lhs1 == (w1[0] - w5 / 2, -w1[1])
        ok &= (sum(S[i] * uh[i][0] for i in range(3)), sum(S[i] * uh[i][1] for i in range(3))) == (2 * w3[0], 2 * w3[1])
        reom = [fcm(fconj(OMF[es[i]]), uh[i])[0] for i in range(3)]
        ok &= all(sum(bh[i]) == -2 * reom[i] for i in range(3))
        ok &= sum(S[i] * reom[i] for i in range(3)) == w4
        ok &= sum(q[i] * reom[i] for i in range(3)) == -(w2 - w5) / 4
        # the split form
        sg = [sum(S[i] * bh[i][mm] for i in range(3)) for mm in range(3)]
        kp = [sum(q[i] * bh[i][mm] for i in range(3)) for mm in range(3)]
        third = Fr(1, 2) if "split" in BREAK else Fr(1, 3)
        # (2),(3) <-> sg ; (1),(4) <-> kp : discrete Fourier inversion
        for mm in range(3):
            a = fcm(fconj(OMF[mm]), (2 * w3[0], 2 * w3[1]))[0]
            ok &= sg[mm] == third * (-2 * w4 + 2 * a)
            a = fcm(fconj(OMF[mm]), lhs1)[0]
            ok &= kp[mm] == third * ((w2 - w5) / 2 + 2 * a)
        elim_bad += not ok
check("five sums equal the five expressions of 4.3 (%d random cases, all 27 e)" % nn, nbad == 0)
check("eliminating t gives the left sides of (1)-(4) with uh_x = 2(beta_x - b'_x), sum_m bh = -2 Re(omega^-e uh);"
      " and sum_x s_x bh_{x,m}, sum_x q_x bh_{x,m} are their Fourier components", elim_bad == 0)
print("        so (1)-(4) <=> for each m: sum_x s_x bh_{x,m} = 0 and sum_x q_x bh_{x,m} = 1/6  (from (4): (w2-w5)/2 = 1/2, times 1/3)")

# ------------------------------------------------ 5. closed forms
print("5. closed form and signs")
f1, f2, f3 = sp.symbols("f1 f2 f3", real=True)
T1, T2, s1, s2 = sp.symbols("T1 T2 s1 s2", real=True)
sol = sp.solve([s1 * a + s2 * b for a, b in [sp.symbols("b1 b2")]] + [T1 * s1 * sp.Symbol("b1") / 2 + T2 * s2 * sp.Symbol("b2") / 2 - sp.Rational(1, 6)],
               sp.symbols("b1 b2"), dict=True)[0]
check("2x2 system (q = s tan/2): bh_x = 1/(3 s_x (T_x - T_w))",
      sp.simplify(sol[sp.Symbol("b1")] - 1 / (3 * s1 * (T1 - T2))) == 0 and sp.simplify(sol[sp.Symbol("b2")] - 1 / (3 * s2 * (T2 - T1))) == 0)


def note_closed_form(gs, es):
    """b_{x,m} of the note, section 6, computed in Q(sqrt-3) from (5.3), (4.1)"""
    C = [cs(g) for g in gs]
    q = [v[1] ** 2 for v in C]
    S = [2 * v[0] * v[1] for v in C]
    n = [q[(i + 1) % 3] * S[(i + 2) % 3] - q[(i + 2) % 3] * S[(i + 1) % 3] for i in range(3)]
    add = lambda L: (sum(v[0] for v in L), sum(v[1] for v in L))
    sc = lambda t, v: (t * v[0], t * v[1])
    PP = add([sc(S[i] * n[i], fconj(OMF[es[i]])) for i in range(3)])
    QQ = add([sc(q[i] * n[i], fconj(OMF[es[i]])) for i in range(3)])
    im = fcm(fconj(PP), QQ)[1]                    # Im / sqrt3
    # z = sqrt(-1) conj(P)/(4 Im) ; sqrt(-1) = (sqrt(-3))/sqrt3 ; Im = sqrt3*im  ->  z = sqrt(-3) conj(P) / (12 im)
    zz = sc(Fr(1) / (12 * im), fcm((Fr(0), Fr(1)), fconj(PP)))
    out = {}
    for i in range(3):
        be = sc(n[i] / 2, zz)
        w = fcm(fconj(OMF[es[i]]), be)
        Bx = -2 * w[0]
        diff = 2 * w[1]                          # (2/sqrt3) Im
        out[i, (es[i] + 1) % 3] = (Bx + diff) / 2
        out[i, (es[i] + 2) % 3] = (Bx - diff) / 2
    return out


def my_closed_form(gs, es):
    """b_{x,m} = 1/(6 sin2phi_x (tan phi_x - tan phi_w)), w the label whose e is neither e_x nor m"""
    C = [cs(g) for g in gs]
    out = {}
    for i in range(3):
        for mm in range(3):
            if mm == es[i]:
                continue
            w = next(j for j in range(3) if es[j] not in (es[i], mm))
            out[i, mm] = 1 / (6 * 2 * C[i][0] * C[i][1] * (C[i][1] / C[i][0] - C[w][1] / C[w][0]))
    return out


nf = 0
neg_hist = {}
bad = 0
signbad = 0
for gs in product(GS + [(12, 5), (4, 3), (7, 1), (9, 8)], repeat=3):
    if any(same_mod_pi(gs[i], gs[j]) for i in range(3) for j in range(i)):
        continue
    es = rnd.choice(list(permutations(range(3))))
    A, Bf = note_closed_form(gs, es), my_closed_form(gs, es)
    nf += 1
    bad += A != Bf
    neg = sorted(k for k in Bf if Bf[k] < 0)
    neg_hist[len(neg)] = neg_hist.get(len(neg), 0) + 1
    # predicted: for every pair with tan of the same sign, the one with the smaller |tan| at m = e of the third
    tn = [cs(g)[1] / cs(g)[0] for g in gs]
    pr = []
    for i in range(3):
        for j in range(i):
            if tn[i] * tn[j] > 0:
                k = 3 - i - j
                lo = i if abs(tn[i]) < abs(tn[j]) else j
                pr.append((lo, es[k]))
    signbad += sorted(pr) != neg
check("the note's closed form equals 1/(6 sin 2phi_x (tan phi_x - tan phi_w)) (%d triples)" % nf, bad == 0)
check("negative ones: exactly the smaller |tan| of every pair with tangents of one sign; how many of six are negative: %s"
      % neg_hist, signbad == 0 and set(neg_hist) <= {1, 3})
ex = my_closed_form(((12, 5), (4, 3), (4, -3)), (0, 1, 2))
check("first example of the note: %s" % {k: str(v) for k, v in ex.items()},
      ex == {(0, 1): Fr(28561, 760320), (0, 2): Fr(-28561, 414720), (1, 0): Fr(625, 13824), (1, 2): Fr(10625, 82944),
             (2, 0): Fr(625, 13824), (2, 1): Fr(10625, 152064)})

# ------------------------------------------------ 6. random laws
print("6. random laws, neither symmetric nor coset uniform")
nl = 0
lbad = 0
nonsym = 0
for trial in range(60):
    gs = [rnd.choice(GS + [(12, 5), (4, 3), (4, -3), (15, 8)]) for _ in range(3)]
    if any(same_mod_pi(gs[i], gs[j]) for i in range(3) for j in range(i)):
        continue
    es = rnd.choice(list(permutations(range(3))))
    ys = [label(g, e) for g, e in zip(gs, es)]
    dd = addresses(ys)
    rs_ = sorted(dd)
    n = len(rs_)
    # [M | -haar] nullspace
    M = flint.fmpz_mat([[monos(a)[i] for a in rs_] + [-HAAR[i]] for i in range(84)])
    X, nul = M.nullspace()
    basis = [[int(X[i, j]) for i in range(n + 1)] for j in range(nul)]
    while True:
        co = [rnd.randrange(-3, 4) for _ in range(nul)]
        last = sum(cf * b[-1] for cf, b in zip(co, basis))
        if last:
            break
    nu = [Fr(sum(cf * b[i] for cf, b in zip(co, basis)), last * 192) for i in range(n)]
    mu = {a: nu[i] * norm(a) ** 3 for i, a in enumerate(rs_)}
    if "law" in BREAK:
        a0 = label(gs[0], (es[0] + 1) % 3)
        mu[a0] += Fr(1, 7)
    assert "law" in BREAK or sum(mu.values()) == 1
    nonsym += any(mu[a] != mu[ray(conj(a))] for a in mu)
    cf = my_closed_form(gs, es)
    nl += 1
    for (xx, mm), v in cf.items():
        left = [ray(mul(label(gs[xx], mm), k)) for k in K4]
        if mm == 0:
            grp = {left[2], left[3]}
            lbad += sum(mu[a] for a in grp) != v
        else:
            grp = set(left) | {ray(conj(a)) for a in left}
            assert len(grp) == 8
            lbad += sum(mu[a] for a in grp) != 2 * v
    for xx in range(3):
        for x2 in range(3):
            if (es[xx] - es[x2]) % 3 == 1:
                a = ray(mul(mul((gs[xx][0], gs[xx][1], 0, 0), H1), (gs[x2][0], -gs[x2][1], 0, 0)))
                lbad += mu[a] + mu[ray(conj(a))] != 0
check("%d random exact laws (%d of them not symmetric): total weights on the six groups equal the closed form,"
      " class-D pairs sum to zero" % (nl, nonsym), lbad == 0 and nl > 20 and nonsym > 0)

print("RESULT: as stated" if ok_all else "RESULT: FAILED")
sys.exit(0 if ok_all else 1)
