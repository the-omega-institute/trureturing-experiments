"""Theorem 2, the exact ingredients, own derivation."""
from tk import *
import sympy as sp
ok = True


def say(name, cond, extra=""):
    global ok
    ok &= bool(cond)
    print(("ok   " if cond else "FAIL ") + name, extra)


w, x, y, z = sp.symbols('w x y z')
R = rot((w, x, y, z))
PER = sp.expand(perm3(R))                    # |q|^6 per(q)
Pp = sp.Poly(PER, w, x, y, z)
say("|q|^6 per(q) is a sextic form, even in w",
    all(sum(m) == 6 and m[0] % 2 == 0 for m in Pp.monoms()))
lap = sum(sp.diff(PER, v, 2) for v in (w, x, y, z))
say("|q|^6 per(q) is harmonic on R^4", sp.expand(lap) == 0)
mean = sum(Fr(int(c)) * haar(m) for m, c in zip(Pp.monoms(), Pp.coeffs()))
say("Haar mean of per is 0", mean == 0)
say("per = 1 on T, -1 on O\\T", all(per(t) == 1 for t in T12)
    and all(per(o) == -1 for o in OT))
q = (w, x, y, z)
inv = True
for t in T12:
    for a in (qmul(t, q), qmul(q, t)):
        v = sp.expand(sp.Poly(PER, w, x, y, z).as_expr().subs(
            dict(zip((w, x, y, z), a)), simultaneous=True))
        inv &= sp.expand(v - PER * nrm(t) ** 3) == 0
say("per(tq) = per(qt) = per(q) for t in T", inv)

# model: harmonic cubics; coefficient of xyz in f(Rx) is per(R);
# xyz is orthogonal to the other six basis vectors
X = sp.symbols('X0:3')
def mean3(p):
    """mean over the unit 2-sphere of a degree 6 polynomial"""
    s = Fr(0)
    for m, c in sp.Poly(p, *X).terms():
        if any(e % 2 for e in m):
            continue
        r = 1
        for e in m:
            r *= dfact(e - 1)
        s += Fr(int(sp.numer(c)), int(sp.denom(c))) * Fr(r, 3 * 5 * 7)
    return s
a, b, c = X
basis = [a*b*c, a*(b**2-c**2), b*(c**2-a**2), c*(a**2-b**2),
         a*(2*a**2-3*b**2-3*c**2), b*(2*b**2-3*a**2-3*c**2),
         c*(2*c**2-3*a**2-3*b**2)]
say("the 7 cubics are harmonic", all(sp.expand(sum(sp.diff(f, v, 2) for v in X))
                                   == 0 for f in basis))
G = [[mean3(sp.expand(f*g)) for g in basis] for f in basis]
say("Gram matrix is diagonal, so xyz is orthogonal to the other six",
    all((G[i][j] == 0) == (i != j) for i in range(7) for j in range(7)))
bad = 0
for qq in [(4, 3, 0, 0), (1, 2, 3, 4), (3, -1, 5, 2), (7, 1, 1, -2)]:
    M = rot(qq)
    N = nrm(qq)
    L = [sum(M[i][j] * X[j] for j in range(3)) for i in range(3)]
    f = sp.expand(L[0]*L[1]*L[2])
    ip = mean3(sp.expand(f * a*b*c)) / G[0][0]
    if ip / N**3 != per(qq):
        bad += 1
say("per(q) = <f, D(q) f> / <f, f> with f = xyz (4 samples, exact)", bad == 0)

# per(a conj b) = <v_a, v_b>, v_a(x) = f(R(a)^-1 x)
bad = 0
S = [(4, 3, 0, 0), (1, 2, 3, 4), (3, -1, 5, 2), (1, 1, 1, 1), (2, 0, 1, -1)]
def vec(qq):
    M = rot(conj(qq))
    # f o R(a) or f o R(a)^-1 : choose D(a^-1) f, (D(g)f)(x) = f(R(g)^-1 x)
    M = rot(qq)
    L = [sum(M[i][j] * X[j] for j in range(3)) for i in range(3)]
    return sp.expand(L[0]*L[1]*L[2]), nrm(qq)**3
V = [vec(s) for s in S]
for i in range(5):
    for j in range(5):
        ip = mean3(sp.expand(V[i][0]*V[j][0])) / G[0][0] / (V[i][1]*V[j][1])
        if ip != per(qmul(S[i], conj(S[j]))):
            bad += 1
say("Gram identity per(a conj b) = <v_a, v_b> (25 pairs, exact)", bad == 0)

# reproducing kernel of cubic forms on S^3:  K = 32 t^3 - 12 t |q|^2
t = sp.symbols('t')
e2, e4, e6 = Fr(1, 4), Fr(1, 8), Fr(5, 64)
say("mean of K(z,.)^2 is 20 and K(z,z) = 20",
    1024*e6 - 768*e4 + 144*e2 == 20 and 32 - 12 == 20)
# reproducing property on all 20 cubic monomials, z = (1,2,3,4)/sqrt30 -> use
# homogeneity: <K(z,.), m> = m(z)
M3 = [(i, j, k, 3-i-j-k) for i in range(4) for j in range(4-i) for k in range(4-i-j)]
def mean4(p):
    s = Fr(0)
    for m, c in sp.Poly(p, w, x, y, z).terms():
        s += Fr(int(c)) * haar(m)
    return s
zz = (1, 2, 3, 4)
ip = sum(u*v for u, v in zip(zz, q))
Kz = 32*ip**3 - 12*ip*nrm(q)*nrm(zz)       # homogeneous of degree 3 in z
bad = sum(1 for m in M3 if mean4(sp.expand(Kz * w**m[0]*x**m[1]*y**m[2]*z**m[3]))
          != zz[0]**m[0]*zz[1]**m[1]*zz[2]**m[2]*zz[3]**m[3])
say("K reproduces all 20 cubic monomials", len(M3) == 20 and bad == 0)
Kp = sp.Poly(sp.expand(Kz**2), w, x, y, z)
say("K(z,.)^2 contains odd powers of w (so the 84-monomial form of the law "
    "is used)", any(m[0] % 2 for m in Kp.monoms()))
# thresholds
c = sp.symbols('c', real=True)
r1 = max(sp.solve(1 + c - 2*c**2 - 10*c, c))
r2 = max(sp.solve(2*(1 + c - 2*c**2) - 10*c, c))
r3 = max(sp.solve(3*c + sp.Rational(3, 2) - sp.Rational(9, 2)*c**2 - 10*c, c))
print("     thresholds k=1,2,3:", [sp.N(r, 6) for r in (r1, r2, r3)],
      sp.simplify(r2 - (sp.sqrt(6)/2 - 1)) == 0)
ok &= sp.simplify(r2 - (sp.sqrt(6)/2 - 1)) == 0
say("k=2 gives the largest", sp.N(r2) > sp.N(r3) > sp.N(r1))
print("     per((143+24i)/145) =", per((143, 24, 0, 0)), float(per((143, 24, 0, 0))))
print("     per(1+i), per(gh), per(g^-1h) =", per((1, 1, 0, 0)),
      per(qmul((4, 3, 0, 0), H)), per(qmul((4, -3, 0, 0), H)))
print("RESULT:", "as stated" if ok else "FAILED")
