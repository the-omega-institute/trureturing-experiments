"""Independent exact census: for which integer rays g do the ten labels U + {g, h}, h = e g conj(e) u,
admit real address weights realising the Haar sixth moment?  Written without using any other program of this directory.
A law exists iff the vector of Haar moments lies in the span of the moment vectors of the address rays
(exact ranks over Q with python-flint)."""
import sys
from itertools import product
from math import gcd
from flint import fmpq, fmpq_mat

def mul(p, q):
    a, b, c, d = p; e, f, g, h = q
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g, a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)
def conj(p): return (p[0], -p[1], -p[2], -p[3])
def ray(p):
    g = 0
    for x in p: g = gcd(g, abs(x))
    p = tuple(x // g for x in p)
    for x in p:
        if x: return p if x > 0 else tuple(-y for y in p)
OLD = [(1, s, t, u) for s in (1, -1) for t in (1, -1) for u in (1, -1)]
MONO = [m for m in product(range(7), repeat=4) if sum(m) == 6]
assert len(MONO) == 84
def dfact(n):
    r = 1
    while n > 1: r *= n; n -= 2
    return r
def haar(m):
    if any(x % 2 for x in m): return fmpq(0)
    r = 1
    for x in m: r *= dfact(x - 1)
    return fmpq(r, 192)
B = [haar(m) for m in MONO]
def feasible(g, h):
    labels = OLD + [g, h]
    rays = sorted({ray(mul(x, conj(y))) for x in labels for y in labels})
    cols = []
    for q in rays:
        n3 = sum(x*x for x in q) ** 3
        cols.append([fmpq(q[0]**m[0] * q[1]**m[1] * q[2]**m[2] * q[3]**m[3], n3) for m in MONO])
    A = fmpq_mat(84, len(rays), [cols[j][i] for i in range(84) for j in range(len(rays))])
    Ab = fmpq_mat(84, len(rays) + 1, [(cols[j][i] if j < len(rays) else B[i]) for i in range(84) for j in range(len(rays) + 1)])
    return A.rank() == Ab.rank(), len(rays), A.rank()
I, J, K = (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
def add(p, q): return tuple(x + y for x, y in zip(p, q))
def neg(p): return tuple(-x for x in p)
ES = [(add(I, J), K), (add(I, neg(J)), K), (add(I, K), J), (add(I, neg(K)), J), (add(J, K), I), (add(J, neg(K)), I)]
ONE = (1, 0, 0, 0)
def rays_upto(bound):
    return sorted({ray(p) for p in product(range(-bound, bound + 1), repeat=4) if any(p)})
ok = True
# 1. controls: the eight old labels alone do not realise the sixth moment; the known positive case does
f, n, r = feasible(OLD[0], OLD[1]); print('eight labels alone: law', f, '| rays', n, '| rank', r); ok &= (not f)
e, u = ES[0]
g = mul(e, OLD[0]); h = mul(mul(e, g), conj(e))
f, n, r = feasible(g, h); print('g = (i+j)(1+i+j+k), h = e g conj(e): law', f, '| rays', n, '| rank', r); ok &= f
# 2. census for the twelve maps of class five
bound = int(sys.argv[1]) if len(sys.argv) > 1 else 3
R = rays_upto(bound)
print('integer rays with |coord| <=', bound, ':', len(R))
for e, w in ES:
    expect = {ray(mul(e, c)) for c in OLD}
    for u in (ONE, w):
        got = set()
        for g in R:
            h = mul(mul(mul(e, g), conj(e)), u)
            if feasible(g, h)[0]: got.add(g)
        good = got == {x for x in expect if x in set(R)} and len(expect) == 8 and expect <= set(R)
        ok &= good
        print('e =', e, 'u =', u, ': rays with a law', len(got), '| equal to the eight rays e c:', good)
# 3. the fifteen maps h = v1 g v2: no law anywhere in the census
V = [ONE, I, J, K]
tot = 0
for v1 in V:
    for v2 in V:
        if v1 == ONE and v2 == ONE: continue
        for g in R:
            if feasible(g, mul(mul(v1, g), v2))[0]: tot += 1
print('fifteen maps h = v1 g v2: rays with a law', tot); ok &= (tot == 0)
print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
