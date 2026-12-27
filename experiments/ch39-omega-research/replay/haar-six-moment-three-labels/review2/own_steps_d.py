"""Third reader: part E (4.5 of the review, Theorem 3'), exact.

 labels y_x = g_x k_x h^{e_x}, k_x = j^{kappa_x}.
 1. the two ray identities and the shift rule for the class-D addresses.
 2. new-old addresses do not depend on kappa; conjugation by j; parity normalisation for distinct e.
 3. equal e, different kappa: the half turn g_x g_x' j.
 4. class-D weights when e1=e2!=e3 and kappa1 != kappa2: the only bad shape is the one where the two rays
    are inverse to each other (then (E1) alone kills the weight): no rationality needed.
 5. a polynomial supported on the rotations about i: excludes the last branch without rationality.
 6. rational unit labels: sums and differences of two angles are never odd multiples of 90 degrees.
 7. the systems for m=0,1,2 on random symmetric p for all kappa (class-D pairs included in the sums).
Options --break=shift, --break=plus must fail.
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


def smul(X, Y):
    a, b, c, d = X
    e, f, g, h = Y
    return tuple(sp.expand(t) for t in (a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g,
                                        a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e))


def par(X, Y):
    """same ray (symbolically): all 2x2 minors vanish"""
    return all(sp.expand(X[i] * Y[j] - X[j] * Y[i]) == 0 for i in range(4) for j in range(i))


a, b, a1, b1 = sp.symbols("a b a1 b1", real=True)
g, gp = (a, b, 0, 0), (a1, b1, 0, 0)
sconj = lambda X: (X[0], -X[1], -X[2], -X[3])
H = (1, 1, 1, 1)


def prod(*xs):
    r = xs[0]
    for t in xs[1:]:
        r = smul(r, t)
    return r


print("1. ray identities")
check("g j h g'^-1 = g h (g' i^-1)^-1", par(prod(g, QJ, H, sconj(gp)), prod(g, H, sconj(smul(gp, sconj(QI))))))
check("g h j g'^-1 = (g i) h (g' i)^-1", par(prod(g, H, QJ, sconj(gp)), prod(g, QI, H, sconj(smul(gp, QI)))))
good = True
ipow = lambda n: [ONE, QI, (-1, 0, 0, 0), (0, -1, 0, 0)][n % 4]
for kx, kxp in product(range(2), repeat=2):
    lhs = prod(g, QJ if kx else ONE, H, sconj(QJ if kxp else ONE), sconj(gp))
    sh1, sh2 = kxp, (kx + kxp) % 2
    if "shift" in BREAK:
        sh2 = kx
    good &= par(lhs, prod(g, ipow(sh1), H, sconj(smul(gp, ipow(sh2)))))
check("class-D address = c(phi_x + kappa_x' pi, phi_x' + (kappa_x + kappa_x') pi) for the four (kappa_x, kappa_x')", good)
check("g j g'^-1 and g j^-1 g'^-1 are the ray of g g' j (half turn)",
      par(prod(g, QJ, sconj(gp)), prod(g, gp, QJ)) and par(prod(g, sconj(QJ), sconj(gp)), prod(g, gp, QJ)))

print("2. address sets")
rnd = random.Random(5)
GS = [(2, 1), (3, 1), (-1, 2), (1, 3), (1, 2), (3, -1), (2, -1), (3, 2), (5, 1), (4, 7), (1, 8), (5, 2), (12, 5), (4, 3)]


def new_old(ys):
    s = set()
    for y in ys:
        for u in OLD:
            r = ray(mul(y, conj(u)))
            s |= {r, ray(conj(r))}
    return s


good = True
for _ in range(60):
    gs = [rnd.choice(GS) for _ in range(3)]
    es = [rnd.randrange(3) for _ in range(3)]
    ref = new_old([label(g0, e) for g0, e in zip(gs, es)])
    for kp in product(K4, repeat=3):
        good &= new_old([label(g0, e, k) for g0, e, k in zip(gs, es, kp)]) == ref
check("new-old addresses are the same for all 64 choices of k_x", good)
good = True
for _ in range(150):
    gs = [rnd.choice(GS) for _ in range(3)]
    es = [rnd.randrange(3) for _ in range(3)]
    kp = [rnd.randrange(2) for _ in range(3)]
    A = set(addresses([label(g0, e, QJ if k else ONE) for g0, e, k in zip(gs, es, kp)]))
    B = set(addresses([label((g0[0], -g0[1]), e, ONE if k else QJ) for g0, e, k in zip(gs, es, kp)]))
    good &= {ray(mul(mul(QJ, t), conj(QJ))) for t in A} == B
check("conjugation by j: address set of (phi, kappa) -> address set of (-phi, kappa+1), e unchanged", good)
good = True
npar = 0
for _ in range(400):
    gs = [rnd.choice(GS) for _ in range(3)]
    es = rnd.choice(list(permutations(range(3))))
    kp = [rnd.randrange(2) for _ in range(3)]
    A = set(addresses([label(g0, e, QJ if k else ONE) for g0, e, k in zip(gs, es, kp)]))
    if sum(kp) % 2:
        A = {ray(mul(mul(QJ, t), conj(QJ))) for t in A}
        gs = [(g0[0], -g0[1]) for g0 in gs]
        kp = [1 - k for k in kp]
        npar += 1
    # theta_x = kappa of the label with e = e_x - 1
    th = [kp[es.index((es[x] - 1) % 3)] for x in range(3)]
    g2 = [(-g0[1], g0[0]) if t else g0 for g0, t in zip(gs, th)]
    good &= A == set(addresses([label(g0, e) for g0, e in zip(g2, es)]))
check("distinct e: after making the number of j's even (%d of 400 needed the conjugation) the address set is that of"
      " g_x i^theta_x h^{e_x}, theta_x = kappa of the label with e = e_x-1" % npar, good)


def my_closed_form(gs, es):
    C = [cs(g) for g in gs]
    out = {}
    for i in range(3):
        for mm in range(3):
            if mm != es[i]:
                w = next(j for j in range(3) if es[j] not in (es[i], mm))
                out[i, mm] = 1 / (6 * 2 * C[i][0] * C[i][1] * (C[i][1] / C[i][0] - C[w][1] / C[w][0]))
    return out


good = True
for _ in range(200):
    gs = [rnd.choice(GS) for _ in range(3)]
    if any(same_mod_pi(gs[i], gs[j]) for i in range(3) for j in range(i)):
        continue
    es = rnd.choice(list(permutations(range(3))))
    c0 = my_closed_form(gs, es)
    good &= c0 == my_closed_form([(g0[0], -g0[1]) for g0 in gs], es)
    good &= c0 == my_closed_form([(-g0[1], g0[0]) if rnd.random() < .5 else g0 for g0 in gs], es)
check("the closed form is unchanged by phi -> -phi (all three) and by phi_x -> phi_x + pi (needed for 'the same numbers', not said in 4.5)", good)

print("3./4. class-D weights when e1=e2!=e3 and kappa1!=kappa2")
z1, z2, z3, l1, l2, ep = sp.symbols("z1 z2 z3 l1 l2 ep")
I = sp.I
# orientation e1-e3=1: c(ep z1, ep z3), c(ep z2, -ep z3); orientation e3-e1=1: c(z3, ep z1), c(-z3, -ep z2)
o1 = sp.expand((l1 * (ep * z1 + I * ep * z3) + l2 * (ep * z2 - I * ep * z3)).subs(l2, -l1) - ep * l1 * (z1 - z2 + 2 * I * z3))
o2 = sp.expand((l1 * (z3 + I * ep * z1) + l2 * (-z3 - I * ep * z2)).subs(l2, -l1) - l1 * (2 * z3 + I * ep * (z1 + z2)))
check("(E1),(E2) give lambda (z1-z2+2i z3) = 0, resp. lambda (2 z3 + i ep (z1+z2)) = 0", o1 == 0 and o2 == 0)
# |z1-z2| <= 2 with equality only for z2=-z1: so z1=-i z3, z2 = i z3.  inverse of c(z,z') is c(iz',-iz)
s1 = {z1: -I * z3, z2: I * z3}
inv = lambda p: (sp.expand(I * p[1]), sp.expand(-I * p[0]))
P13, P23 = (ep * z1, ep * z3), (ep * z2, -ep * z3)
c1 = all(sp.expand(u.subs(s1) - v.subs(s1)) == 0 for u, v in zip(inv(P13), P23)) and sp.expand((z1 - z2 + 2 * I * z3).subs(s1)) == 0
s2 = {z1: I * ep * z3, z2: I * ep * z3}            # 2 z3 + i ep*2*(i ep z3) = 2 z3 - 2 ep^2 z3 = 0
P31, P32 = (z3, ep * z1), (-z3, -ep * z2)
r2 = lambda e: sp.expand(sp.expand(e).subs(ep ** 2, 1))
c2 = all(r2(u.subs(s2) - v.subs(s2)) == 0 for u, v in zip(inv(P31), P32)) and r2((2 * z3 + I * ep * (z1 + z2)).subs(s2)) == 0
check("at the only solutions on the unit circle the two rays are inverse to each other", c1 and c2)
# and conversely the two rays are inverse to each other only there; they are never equal (z' resp. z of opposite sign)
print("        then they form ONE pair {c, c^-1}; F0 is s_x s_x' on both, so (E1) alone gives weight 0.")
print("        Hence the class-D weights vanish for all real angles with s_x != 0; 4.5 excludes this shape by rationality, which is not needed.")

print("5. rotations about i")
c, s, d, t = sp.symbols("c s d t", real=True)


def red(e):
    e = sp.expand(e)
    e = sp.expand(sp.rem(e, c ** 2 + s ** 2 - 1, c)) if e.has(c) else e
    return sp.expand(sp.rem(e, d ** 2 + t ** 2 - 1, d)) if e.has(d) else e


def Bplus(R):
    N0 = R[0, 0] ** 2 + R[1, 2] ** 2 + R[2, 1] ** 2
    Q0 = (N0 - 1) / sp.Integer(3) + (1 - R.per()) / sp.Integer(6)
    K = R[0, 0] - (R[1, 1] * R[2, 2] + R[1, 2] * R[2, 1])
    F0 = R[0, 0] * (R[1, 1] ** 2 + R[2, 2] ** 2 - R[1, 2] ** 2 - R[2, 1] ** 2) - 2 * (R[1, 1] * R[2, 2] + R[1, 2] * R[2, 1])
    sg = -1 if "plus" in BREAK else 1
    return Q0 + sg * K / 2 - sg * F0 / 4


Rx = sp.Matrix([[1, 0, 0], [0, c, -s], [0, s, c]])
Rx2 = sp.Matrix([[1, 0, 0], [0, d, -t], [0, t, d]])
RH = sp.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
RK = [sp.eye(3), sp.diag(1, -1, -1), sp.diag(-1, 1, -1), sp.diag(-1, -1, 1)]
vals = {}
vals["rotation about i by psi"] = red(Bplus(Rx) - 2 * s ** 2)
vals["half turn g_theta j"] = red(Bplus(Rx * RK[2]))
vals["g h^m k, m=1,2 and inverses"] = sum(abs(red(Bplus(Q))) for m in (1, 2) for k in range(4) for Q in (Rx * RH ** m * RK[k], (Rx * RH ** m * RK[k]).T))
vals["class D"] = red(Bplus(Rx * RH * Rx2.T))
q = sp.symbols("q0:4", real=True)
n2 = sum(v * v for v in q)
cols = [smul(smul(q, v), sconj(q))[1:] for v in ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))]
Rq = [[cols[k][i] for k in range(3)] for i in range(3)]
rs = sp.Matrix(3, 3, lambda i, j: sp.Symbol("r%d%d" % (i + 1, j + 1)))
tot = sp.Integer(0)
for mon, co in sp.Poly(sp.expand(Bplus(rs)), *list(rs)).terms():
    e = co * n2 ** (3 - sum(mon))
    for idx, kk in enumerate(mon):
        e *= Rq[idx // 3][idx % 3] ** kk
    for m6, c6 in sp.Poly(sp.expand(e), *q).terms():
        tot += c6 * sp.Rational(haar192(m6), 192)
check("B_+ : 2 sin^2 psi on rotations about i, 0 on everything else (differences %s), Haar average %s" % (list(vals.values()), tot),
      all(v == 0 for v in vals.values()) and tot == sp.Rational(1, 6))
print("        so for every law  sum over rotations about i of mu(a) sin^2(psi_a) = 1/12.")
print("        e = (0,0,0), two half turns psi = psi' mod pi: then phi_1 = phi_2 mod pi, the only rotations about i are 1 and i,")
print("        the left side is 0: contradiction for all real angles; 4.5 uses rationality here, which is not needed.")

print("6. rational unit labels")
bad = 0
cnt = 0
P = [(x, y) for x in range(-60, 61) for y in range(-60, 61) if gcd(x, y) == 1 and round((x * x + y * y) ** .5) ** 2 == x * x + y * y and x * y]
for g0 in P[::3]:
    for g1 in P[::7]:
        for sg in (1, -1):
            u = (g0[0] * g1[0] - sg * g0[1] * g1[1], g0[1] * g1[0] + sg * g0[0] * g1[1])
            cnt += 1
            bad += abs(u[0]) == abs(u[1])
check("a^2+b^2 a square: g g' and g g'^-1 never on the diagonal |a|=|b| (%d pairs; proof: norm would be 2 times a square)" % cnt, bad == 0)
bad = [g0 for g0 in P if 4 * g0[0] * g0[1] * (g0[0] ** 2 - g0[1] ** 2) == 0]
check("rational unit g with ab != 0 has s != 0", not bad)

print("7. the systems for m = 0,1,2 with kappa, random symmetric p including class-D pairs")


def perm(R):
    return sum(R[0][p[0]] * R[1][p[1]] * R[2][p[2]] for p in permutations(range(3)))


def Yc(R, k):
    return R[1][k] * R[2][k]


def W3(R):
    return sum(R[0][k] * (R[1][(k + 1) % 3] * R[1][(k + 2) % 3] - R[2][(k + 1) % 3] * R[2][(k + 2) % 3]) for k in range(3))


def Am(R, m):
    i, j = ((1, 2), (0, 1), (2, 0))[m]
    return (-W3(R) + 2 * (Yc(R, i) - Yc(R, j))) / 3


def Bm(R, m):
    ent = (((0, 0), (1, 2), (2, 1)), ((0, 2), (1, 1), (2, 0)), ((0, 1), (1, 0), (2, 2)))[m]
    v = (sum(R[i][j] ** 2 for i, j in ent) - 1) / 3 + (1 - perm(R)) / 6
    if m == 0:
        ff = R[1][1] * R[2][2] + R[1][2] * R[2][1]
        F0 = R[0][0] * (R[1][1] ** 2 + R[2][2] ** 2 - R[1][2] ** 2 - R[2][1] ** 2) - 2 * ff
        v += -(R[0][0] - ff) / 2 + F0 / 4
    return v


nn = 0
bad = 0
for es in product(range(3), repeat=3):
    for kp in product(range(2), repeat=3):
        gs = [rnd.choice(GS) for _ in range(3)]
        ys = [label(g0, e, QJ if k else ONE) for g0, e, k in zip(gs, es, kp)]
        lab = OLD + ys
        SA, SB = [Fr(0)] * 3, [Fr(0)] * 3
        WA, WB = [Fr(0)] * 3, [Fr(0)] * 3
        C = [cs(g0) for g0 in gs]
        for i in range(11):
            for j in range(i + 1):
                w = Fr(rnd.randrange(-9, 10), rnd.randrange(1, 6)) * (1 if i == j else 2)   # p(i,j)+p(j,i)
                R = rot(ray(mul(lab[i], conj(lab[j]))))
                RT = [[R[v][u] for v in range(3)] for u in range(3)]
                for m in range(3):
                    SA[m] += w * (Am(R, m) + Am(RT, m)) / 2
                    SB[m] += w * Bm(R, m)
                if i < 8:
                    continue
                x = i - 8
                co, si = C[x]
                if j < 8:
                    r = ray(mul(ys[x], conj(OLD[j])))
                    m = next(m for m in range(3) if any(ray(mul(label(gs[x], m), k)) == r for k in K4))
                    if m:
                        WA[m] += w * si * co
                        WB[m] += w * si * si
                    elif r in (label(gs[x], 0, QJ), label(gs[x], 0, QK)):
                        WA[0] += w * 2 * si * co
                        WB[0] += w * 2 * si * si
                    continue
                y = j - 8
                if x == y:
                    continue
                if es[x] == es[y]:
                    if kp[x] != kp[y]:
                        co2, si2 = cs((gs[x][0] * gs[y][0] - gs[x][1] * gs[y][1], gs[x][0] * gs[y][1] + gs[x][1] * gs[y][0]))
                        WA[0] += w * 2 * si2 * co2
                        WB[0] += w * 2 * si2 * si2
                    continue
                u, v = (x, y) if (es[x] - es[y]) % 3 == 1 else (y, x)
                e1, e2 = (-1) ** kp[v], (-1) ** (kp[u] + kp[v])
                cu, su = e1 * C[u][0], e1 * C[u][1]
                cv, sv = e2 * C[v][0], e2 * C[v][1]
                cc = cu * cv - su * sv
                WA[1] += w * su * cv * cc
                WB[1] += w * su * su * cv * cv
                WA[2] += w * cu * sv * cc
                WB[2] += w * cu * cu * sv * sv
        nn += 1
        bad += SA != WA or SB != WB
check("sums of A_m, B_m over all pairs = groups at m + half turns (only m=0) + class D (only m=1,2): %d cases, all e and kappa" % nn, bad == 0)

print("RESULT: as stated" if ok_all else "RESULT: FAILED")
sys.exit(0 if ok_all else 1)
