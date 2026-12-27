"""Second reader: exact version of the "wrong sign" control of local_exact.py, for each of the 16 active pairs,
and a direct test of the rounding helpers up/lo/Qr of local_lemma.py (source taken from the reviewed file).

Multipliers S live in a 2-dimensional space, so mu_m = g_m . c with g_m in Q(t)^2.  An all-positive multiplier exists
iff the 16 vectors g_m lie in an open half-plane.  If some positive combination a g_i + b g_j + g_k = 0 (a, b > 0)
or a g_i + g_k = 0 exists, there is none (exact certificate)."""
import re, os
from fractions import Fraction as Fr
from local import P1, P2, sg, act, c, OK as LOCAL_OK
import random

g = {m: (sg[m] * P1[m], sg[m] * P2[m]) for m in act}


def cross(u, v):
    return u[0] * v[1] - u[1] * v[0]


def certificate(V):
    """returns (i,j,k) with V_k strictly inside the cone opposite to cone(V_i,V_j), exact signs; None if not found"""
    L = list(V)
    for i in L:
        for j in L:
            if j <= i:
                continue
            d = cross(V[i], V[j]).sign()
            if d == 0:
                continue
            for k in L:
                if k in (i, j):
                    continue
                # -V_k = a V_i + b V_j :  a = -cross(V_k,V_j)/cross(V_i,V_j),  b = -cross(V_i,V_k)/cross(V_i,V_j)
                a = -cross(V[k], V[j]).sign() * d
                b = -cross(V[i], V[k]).sign() * d
                if a > 0 and b > 0:
                    return i, j, k
    return None


print("true signs: certificate of non-existence:", certificate(g), "(must be None; local.py exhibits a positive multiplier)")
ok = certificate(g) is None and LOCAL_OK
bad = []
for f in act:
    V = dict(g)
    V[f] = (-g[f][0], -g[f][1])
    z = certificate(V)
    if z is None:
        bad.append(c.PAIRS[f])
print("one sign flipped: no positive multiplier exists (exact) for %d of 16 pairs; exceptions:" % (16 - len(bad)), bad)
# exceptions = extreme rays: there an all-positive multiplier still exists on the other side of that ray

# rounding helpers
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "local_lemma.py")).read()
from flint import arb, fmpq, ctx
from fractions import Fraction
ns = {"arb": arb, "fmpq": fmpq, "ctx": ctx, "Fraction": Fraction}
exec(src[src.index("def up(a)"):src.index("t = QT.gen()")], ns)
ctx.prec = 300
rng = random.Random(7)
n = 0
for _ in range(20000):
    mid = fmpq(rng.randint(-10 ** 12, 10 ** 12), rng.randint(1, 10 ** 9)); rad = fmpq(rng.randint(0, 10 ** 6), rng.randint(1, 10 ** 15))
    ctx.prec = rng.choice((20, 53, 128, 300))
    a = arb(mid, rad)
    u, l = ns["up"](a), ns["lo"](a)
    # the ball contains [mid-rad, mid+rad]; up/lo must be outside of it
    assert u >= mid + rad and l <= mid - rad
    n += 1
ctx.prec = 300
print("up/lo: %d random balls, always outward" % n)
print("RESULT: as stated" if ok else "RESULT: FAIL")

# explicit positive multipliers for the exceptions (rational direction, exact signs)
import math
for f in act:
    if c.PAIRS[f] not in bad:
        continue
    V = {m: (g[m] if m != f else (-g[m][0], -g[m][1])) for m in act}
    fl = {m: (float(v[0]), float(v[1])) for m, v in V.items()}
    best = max((min(x * math.cos(2 * math.pi * k / 7200) + y * math.sin(2 * math.pi * k / 7200) for x, y in fl.values()), k) for k in range(7200))
    th = 2 * math.pi * best[1] / 7200
    q1, q2 = Fr(math.cos(th)).limit_denominator(10 ** 4), Fr(math.sin(th)).limit_denominator(10 ** 4)
    mus = {m: V[m][0] * q1 + V[m][1] * q2 for m in act}
    print("flipping %s: direction (%s, %s): all 16 multipliers > 0 (exact): %s ; smallest %.4f ; largest-min over 7200 directions %.4f"
          % (c.PAIRS[f], q1, q2, all(v.sign() > 0 for v in mus.values()), min(float(v.iv()) for v in mus.values()), best[0]))
