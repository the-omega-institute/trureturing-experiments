"""Main-line check of two sentences added to the staged note (sections 6 and 7):
which of the fifteen cosets share rays.  Exact integer quaternions, rays up to sign and scale."""
from math import gcd
from itertools import product, combinations

def mul(p, q):
    a, b, c, d = p; e, f, g, h = q
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g, a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)
def conj(p): return (p[0], -p[1], -p[2], -p[3])
def ray(p):
    g = 0
    for x in p: g = gcd(g, abs(x))
    p = tuple(x // g for x in p)
    for x in p:
        if x != 0:
            return p if x > 0 else tuple(-y for y in p)
K = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
H = (1, 1, 1, 1)          # 2h
def hpow(m):
    r = (1, 0, 0, 0)
    for _ in range(m % 3): r = mul(r, H)
    return r

def cosets(gs, es):
    out = {}
    for j in range(3):
        out[('T', j)] = frozenset(ray(mul(hpow(j), k)) for k in K)
    for x, (g, e) in enumerate(zip(gs, es)):
        for m in range(3):
            if m == e: continue
            c = frozenset(ray(mul(mul(g, hpow(m)), k)) for k in K)
            out[('L', x, m)] = c
            out[('R', x, m)] = frozenset(ray(conj(p)) for p in c)
    return out

def report(gs, es, verbose=False):
    """True iff: (1) every ray of g_x h^m K with m != 0 lies in exactly one of the fifteen cosets;
    (2) g_x j and g_x k lie in exactly two, g_x K and its inverse;
    (3) every other shared ray is a rotation about the i axis, shared by g_x K and the inverse of g_x' K
        with x != x' and g_x' on the ray of conj(g_x) or conj(g_x) i."""
    cs = cosets(gs, es)
    assert len(cs) == 15 and all(len(c) == 4 for c in cs.values())
    where = {}
    for n, c in cs.items():
        for r in c: where.setdefault(r, []).append(n)
    ok = True
    for x, (g, e) in enumerate(zip(gs, es)):
        for m in range(3):
            if m == e: continue
            for side in 'LR':
                for r in cs[(side, x, m)]:
                    if m != 0:
                        ok &= (where[r] == [(side, x, m)])
        if e != 0:
            for k in K[2:]:
                r = ray(mul(g, k))
                ok &= (sorted(where[r]) == [('L', x, 0), ('R', x, 0)])
    extra = 0
    for r, ns in where.items():
        if len(ns) == 1: continue
        if len(ns) == 2 and ns[0][0] == 'L' and ns[1][0] == 'R' and ns[0][1:] == ns[1][1:] and ns[0][2] == 0 and r[0] == 0 and r[1] == 0:
            continue                      # g_x j, g_x k
        good = (len(ns) == 2 and r[2] == 0 and r[3] == 0 and {ns[0][0], ns[1][0]} == {'L', 'R'}
                and ns[0][2] == 0 and ns[1][2] == 0 and ns[0][1] != ns[1][1])
        if good:
            x, y = ns[0][1], ns[1][1]
            cx = ray(conj(gs[x]))
            good = ray(gs[y]) in (cx, ray(mul(conj(gs[x]), K[1])))
        ok &= good; extra += 1
        if verbose or not good: print('   shared', r, ns, 'opposite angles' if good else 'UNEXPECTED')
    return ok, extra

def angle_class(g):       # rotation about i by 2 arg(a + b i); class mod pi <-> ray of g up to right factor i
    a, b = g[0], g[1]
    return frozenset([ray((a, b, 0, 0)), ray((-b, a, 0, 0))])

tests = 0; bad = 0
ex = [((12, 5, 0, 0), (4, 3, 0, 0), (4, -3, 0, 0)), ((4, 3, 0, 0), (4, -3, 0, 0), (12, 5, 0, 0))]
for gs in ex:
    r, n = report(gs, (0, 1, 2), verbose=True); tests += 1; bad += (not r)
    print('example', gs, 'ok' if r else 'FAILED', '| extra shared rays:', n)
pool = [(a, b, 0, 0) for a in range(-7, 8) for b in range(-7, 8)
        if a*b != 0 and abs(a) != abs(b) and gcd(a, b) == 1]
import random
withextra = 0
random.seed(20261227)
for _ in range(4000):
    gs = tuple(random.choice(pool) for _ in range(3))
    if len({angle_class(g) for g in gs}) < 3: continue
    for es in product(range(3), repeat=3):
        if len(set(es)) < 3: continue
        tests += 1
        r, n = report(gs, es); withextra += (n > 0)
        if not r: bad += 1; print('FAILED', gs, es)
# control: equal angle classes must produce an unexpected overlap
ctrl, _ = report(((4, 3, 0, 0), (3, -4, 0, 0), (12, 5, 0, 0)), (0, 1, 2))
print('tests', tests, 'bad', bad, '| sets with opposite-angle sharing', withextra, '| control with two equal classes rejected:', not ctrl)
print('RESULT:', 'as stated' if bad == 0 and not ctrl else 'FAILED')
