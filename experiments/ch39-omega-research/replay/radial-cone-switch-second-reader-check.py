#!/usr/bin/env python3
"""Second-reader check of radial-cone-switch-family.md, written from the definitions.

Checks the members with 12 and 24 clique vertices (hidden law by exact rational sums over occupancy
partitions; the arm contains one square root, so tables and q are evaluated with 60-digit
arithmetic), the two mixtures with exact rational sums over the 1728 terminal triples, and the
equality cases of the conjectured inequality.  Uses none of the certificate's code.  Needs mpmath.
Ends with RESULT: as stated (exit 0) or RESULT: FAILED (exit 1).

    python3 radial-cone-switch-second-reader-check.py
"""
import sys
import itertools, math
from fractions import Fraction as Fr
from mpmath import mp, mpf, sqrt
mp.dps = 60
rays = [(c, j) for c in range(3) for j in range(4)]
def rel(u, v): return 0 if u == v else (2 if u[0] == v[0] else 1)
R = [[rel(u, v) for v in rays] for u in rays]

def partitions(n, k, mx=None):
    mx = n if mx is None else mx
    if k == 0:
        if n == 0: yield ()
        return
    for a in range(min(n, mx), -1, -1):
        for rest in partitions(n - a, k - 1, a): yield (a,) + rest

def hidden_law(n, Xb, Xh):
    """(p_e, p_p, p_d): all three hidden vertices equal, exactly a given pair equal, all different."""
    Z = Fr(0); se = Fr(0); s2 = Fr(0)
    for part in partitions(n, 12):
        mult = math.factorial(12)
        for v in set(part): mult //= math.factorial(part.count(v))
        w = Fr(math.factorial(n))
        for a in part: w /= math.factorial(a)
        w *= Xb ** sum(a * (a - 1) // 2 for a in part)
        p1 = sum(Xh ** a for a in part); p2 = sum(Xh ** (2 * a) for a in part); p3 = sum(Xh ** (3 * a) for a in part)
        Z += mult * w * p1 ** 3; se += mult * w * p3; s2 += mult * w * p2 * p1
    pe = se / Z; pi2 = s2 / Z                      # pi2 = Pr(h_A = h_B)
    pp = pi2 - pe; pd = 1 - pe - 3 * pp
    return pe, pp, pd, pi2

def member(n, Xb, Xh):
    pe, pp, pd, pi2 = hidden_law(n, Xb, Xh)
    Lh = (12 * pi2 - 1) / 11
    u = 1 / sqrt(mpf(Lh.numerator) / Lh.denominator)
    arm = [1 + mpf(8) / 5 * u, 1 + u / 10, 1 - mpf(4) / 5 * u]
    K = [[arm[R[h][t]] / 12 for t in range(12)] for h in range(12)]
    # pair table from the definition: hidden pair law (equal with probability pi2, else uniform over unequal pairs)
    f = lambda x: mpf(x.numerator) / x.denominator
    s0 = s2 = mpf(0)
    for h in range(12):
        for g in range(12):
            w = f(pi2) / 12 if h == g else f(1 - pi2) / 132
            for t in range(12):
                for s in range(12):
                    if R[t][s] == 0: s0 += w * K[h][t] * K[g][s]
                    elif R[t][s] == 2: s2 += w * K[h][t] * K[g][s]
    # q from the definition: sum over hidden patterns
    orth = [(a, b, c) for a in range(12) for b in range(12) for c in range(12) if R[a][b] == 2 and R[a][c] == 2 and R[b][c] == 2]
    def qcond(h):
        return sum(K[h[0]][a] * K[h[1]][b] * K[h[2]][c] for a, b, c in orth)
    q = mpf(0)
    for h in itertools.product(range(12), repeat=3):
        k = len(set(h))
        w = f(pe) / 12 if k == 1 else (f(pp) / 132 if k == 2 else f(pd) / 1320)
        q += w * qcond(h)
    cone = arm[0] >= arm[1] >= arm[2] >= 0 and arm[0] + arm[2] >= 2 * arm[1]
    return Lh, arm, cone, s0, s2, q

ok = True
for n, Xb, Xh, qs in ((12, Fr(638351, 500000), Fr(11, 6), "0.0393063701932"), (24, Fr(5880757, 5000000), Fr(7, 5), "0.0396350746462")):
    Lh, arm, cone, s0, s2, q = member(n, Xb, Xh)
    good = Lh > Fr(16, 25) and cone and abs(s0 - mpf(23) / 200) < mpf(10) ** -50 and abs(s2 - mpf(9) / 40) < mpf(10) ** -50 and abs(q - mpf(qs)) < mpf(10) ** -12 and q > mpf("0.0388555174")
    ok &= bool(good)
    print("n = %d: Lambda_h - 16/25 = %.2e, arm z = %s, in cone %s, table errors %s, %s, q = %s  %s" % (n, float(Lh - Fr(16, 25)), mp.nstr(arm[2], 6), cone, mp.nstr(s0 - mpf(23) / 200, 3), mp.nstr(s2 - mpf(9) / 40, 3), mp.nstr(q, 15), "[ok]" if good else "[FAIL]"))

# the three laws U, S, T and the mixture, by direct enumeration with rational arithmetic
def classes(law):                                   # law: dict triple -> weight; returns (s0, s2 per pair averaged, q, class masses p1..p6)
    Z = sum(law.values())
    s0 = sum(w for (a, b, c), w in law.items() if R[a][b] == 0) / Z
    s2 = sum(w for (a, b, c), w in law.items() if R[a][b] == 2) / Z
    q = sum(w for (a, b, c), w in law.items() if R[a][b] == 2 and R[a][c] == 2 and R[b][c] == 2) / Z
    P = [Fr(0)] * 6
    for (a, b, c), w in law.items():
        r = sorted((R[a][b], R[a][c], R[b][c]))
        k = {(0, 0, 0): 0, (0, 2, 2): 1, (0, 1, 1): 2, (2, 2, 2): 3, (1, 1, 2): 4, (1, 1, 1): 5}[tuple(r)]   # E, F, G, O, H, K
        P[k] += w / Z
    return s0, s2, q, P
T3 = list(itertools.product(range(12), repeat=3))
U = {t: Fr(1) for t in T3}
e = [Fr(2), Fr(1), Fr(0)]
Sl = {(a, b, c): sum(e[R[h][a]] * e[R[h][b]] * e[R[h][c]] for h in range(12)) for a, b, c in T3}
Tl = {(a, b, c): e[R[a][b]] * e[R[a][c]] * e[R[b][c]] for a, b, c in T3}
res = [classes(x) for x in (U, Sl, Tl)]
wts = [Fr(12, 25), Fr(7, 16), Fr(33, 400)]
mix = [sum(w * r[i] for w, r in zip(wts, res)) for i in range(3)]
good = mix == [Fr(23, 200), Fr(9, 40), Fr(41, 1000)] and sum(wts) == 1
ok &= good
print("mixture 12/25 U + 7/16 S + 33/400 T: same ray %s, same coset other ray %s, q = %s  %s" % (mix[0], mix[1], mix[2], "[ok]" if good else "[FAIL]"))
def D120(P): return 24 * P[0] + 32 * P[1] + 2 * P[2] + 6 * P[4] - 84 * P[3] - 9 * P[5]
vals = [D120(r[3]) for r in res]
good = vals == [0, 0, 0]
ok &= good
print("the inequality on U, S, T: left minus right = %s  %s" % (vals, "[ok]" if good else "[FAIL]"))
# star with (8/3,1,0) arms mixed with U
e2 = [Fr(8, 3), Fr(1), Fr(0)]
S2 = {(a, b, c): sum(e2[R[h][a]] * e2[R[h][b]] * e2[R[h][c]] for h in range(12)) for a, b, c in T3}
r2 = classes(S2)
m2 = [Fr(16, 25) * r2[i] + Fr(9, 25) * res[0][i] for i in range(3)]
good = m2 == [Fr(23, 200), Fr(9, 40), Fr(129, 3200)]
ok &= good
print("16/25 star(8/3,1,0) + 9/25 U: %s, %s, q = %s  %s" % (m2[0], m2[1], m2[2], "[ok]" if good else "[FAIL]"))
# under the tables the inequality reads q <= 41/1000: check the affine identity on the three laws and one more
for name, r in (("U", res[0]), ("S", res[1]), ("T", res[2]), ("star 8/3", r2)):
    s0, s2, q, P = r
    Lam = s0 - s2 / 3; M = (4 * s2 - 1 + 3 * Lam) / 2
    lhs = Fr(1, 24) - Fr(3, 40) * Lam + Fr(7, 30) * M - q
    good = 120 * lhs == D120(P); ok &= good
    print("  affine form on %s: 120 D = %s  %s" % (name, D120(P), "[ok]" if good else "[FAIL]"))
print("limit value: (2520 + 963)/86400 =", Fr(2520 + 963, 86400), "= 129/3200:", Fr(3483, 86400) == Fr(129, 3200))
print("RESULT:", "as stated" if ok else "FAILED")
sys.exit(0 if ok else 1)
