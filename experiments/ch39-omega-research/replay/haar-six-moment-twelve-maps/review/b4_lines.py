"""Section 9.4 of the reviewed note: the three lines and the point.
(a) the four maps carry the eight lines and four points of theorem A to the representatives;
(b) every hand formula of 9.4 as an identity in (s,t);
(c) an independent decision: over Q(x) and at every real (indeed algebraic) parameter the rows c2, c3, f1, f2, e1, ... are inconsistent, by the gcd of the 9x9 minors of the augmented matrix."""
from flint import fmpz_poly, fmpq_poly
from quart190 import *
R = Report()
MAP = {'s': sigma, 't': lambda g: (g[0], -g[1], -g[2], g[3]), 'r': lambda g: mul(g, I), 'k': lambda g: mul(g, K)}
def plk(p, q): return canon(tuple(p[i]*q[j] - p[j]*q[i] for i in range(4) for j in range(i + 1, 4)))
LN = {'b=c=0': ((1, 0, 0, 0), (0, 0, 0, 1)), 'a=d=0': ((0, 1, 0, 0), (0, 0, 1, 0)), 'b=c,d=0': ((1, 0, 0, 0), (0, 1, 1, 0)), 'a=0,b=-c': ((0, 0, 0, 1), (0, 1, -1, 0)), 'c=0,d=a': ((0, 1, 0, 0), (1, 0, 0, 1)), 'b=0,d=-a': ((0, 0, 1, 0), (1, 0, 0, -1)), 'c=0,d=-a': ((0, 1, 0, 0), (1, 0, 0, -1)), 'b=0,d=a': ((0, 0, 1, 0), (1, 0, 0, 1))}
REP = {'(s,0,0,t)': ((1, 0, 0, 0), (0, 0, 0, 1)), '(s,t,t,0)': ((1, 0, 0, 0), (0, 1, 1, 0)), '(s,t,0,-s)': ((1, 0, 0, -1), (0, 1, 0, 0))}
orb = {}
for nm, l in REP.items():
    cur = {plk(*l): l}
    while True:
        new = dict(cur)
        for x in list(cur.values()):
            for f in MAP.values(): y = (f(x[0]), f(x[1])); new.setdefault(plk(*y), y)
        if len(new) == len(cur): break
        cur = new
    orb[nm] = set(cur)
al = {plk(*l) for l in LN.values()}
R('the orbits of the three representative lines cover the eight lines', al <= set().union(*orb.values()), {k: [n for n, l in LN.items() if plk(*l) in v] for k, v in orb.items()})
def ray(g): return canon(tuple(int(v) for v in g))
po = {ray((0, 1, 1, 2))}
while True:
    n2 = po | {ray(f(g)) for f in MAP.values() for g in po}
    if n2 == po: break
    po = n2
R('the orbit of (0,1,1,2) contains the four points of theorem A', {ray(x) for x in ((0, 1, 1, 2), (0, 1, 1, -2), (2, 1, -1, 0), (2, -1, 1, 0))} <= po, sorted(po))
# (b) hand formulas; s = a, t = b as polynomial variables
s, t = G[0], G[1]; ix = {c: i for i, c in enumerate(QCOL)}
def rows_at(q):
    q = tuple(lift(x) for x in q); n = norm(q); T = table([[lift(x) for x in r] for r in Mmat(q)], n); return {k: {c: v for c, v in T[k].items() if v != 0} for k in QORDER}, n
r, n = rows_at((s, 0, 0, t))
R('(s,0,0,t): row c2 is identically 0, right side N^2: 0 = 1', r['c2'] == {} and n == s*s + t*t)
r, n = rows_at((s, t, t, 0))
R('(s,t,t,0): c2 is 2 s^3 t X = N^2 with X = Z02 - Z12', n == s*s + 2*t*t and r['c2'] == {'Z02': 2*s**3*t*1, 'Z12': -2*s**3*t} , {k: str(v) for k, v in r['c2'].items()})
R('   f1 is N X = 2 s t Y (times 2 s t)', r['f1'] == {'Z02': -2*s*t*n, 'Z12': 2*s*t*n, 'al': 4*s*s*t*t, 'be': 4*s*s*t*t})
R('   f2 is Y times (s_01 + s_12 - 2 s_20), which vanishes only for s^2 = t^2', set(r['f2']) == {'al', 'be'} and r['f2']['al'] == r['f2']['be'], str(r['f2']['al'].factor()))
R('   e1 is a multiple of (s^2 - 2 t^2) X + s t Y', set(r['e1']) == {'Z02', 'Z12', 'al', 'be'} and r['e1']['Z02'] == -r['e1']['Z12'] and r['e1']['al'] == r['e1']['be'] and r['e1']['Z02']*s*t == r['e1']['al']*(s*s - 2*t*t), {k: str(v.factor()) for k, v in r['e1'].items()})
# with Y = N X / (2 s t): (s^2 - 2 t^2) + N/2 = 0, i.e. 2(s^2 - 2t^2) + s^2 + 2t^2 = 3 s^2 - 2 t^2
R('   e1 and f1 together: 3 s^2 = 2 t^2', 2*(s*s - 2*t*t) + n == 3*s*s - 2*t*t)
r, n = rows_at((s, t, 0, -s))
R('(s,t,0,-s): c2 is 2 s t^3 X = N^2', n == 2*s*s + t*t and set(r['c2']) == {'Z02', 'Z12'} and r['c2']['Z02'] == -r['c2']['Z12'] and r['c2']['Z02'] in (2*s*t**3, -2*s*t**3), {k: str(v) for k, v in r['c2'].items()})
sg = 1 if r['c2']['Z02'] == 2*s*t**3 else -1
R('   f1 is N X = 2 s t Y', set(r['f1']) == {'Z02', 'Z12', 'al', 'be'} and r['f1']['al'] == r['f1']['be'] and r['f1']['Z02'] == -r['f1']['Z12'] and r['f1']['Z02']*2*s*t == -r['f1']['al']*n*sg, {k: str(v.factor()) for k, v in r['f1'].items()})
R('   f2 is Y times a form vanishing only for s^2 = t^2', set(r['f2']) == {'al', 'be'} and r['f2']['al'] == r['f2']['be'], str(r['f2']['al'].factor()))
R('   e1 is (2 s^2 - t^2) X = s t Y', r['e1']['Z02'] == -r['e1']['Z12'] and r['e1']['al'] == r['e1']['be'] and r['e1']['Z02']*s*t == -r['e1']['al']*(2*s*s - t*t)*sg, {k: str(v.factor()) for k, v in r['e1'].items()})
R('   e1 and f1 together: 2 s^2 = 3 t^2', 2*(2*s*s - t*t) - n == 2*s*s - 3*t*t)
r, n = rows_at((0, 1, 1, 2)); f = lambda k: {c: Fraction(int(v.to_dict()[(0, 0, 0, 0)]), int(n.to_dict()[(0, 0, 0, 0)])**2) for c, v in r[k].items()}
R('(0,1,1,2): c2 -4/9 (Z02 + Z12) = 1; f1 2/3 (Z02 + Z12) + 4/9 (al + be) = 0; f2 -1/3 (al + be) = 0', f('c2') == {'Z02': Fraction(-4, 9), 'Z12': Fraction(-4, 9)} and f('f1') == {'Z02': Fraction(2, 3), 'Z12': Fraction(2, 3), 'al': Fraction(4, 9), 'be': Fraction(4, 9)} and f('f2') == {'al': Fraction(-1, 3), 'be': Fraction(-1, 3)}, {k: {c: str(v) for c, v in f(k).items()} for k in ('c2', 'f1', 'f2')})
# (c) independent decision on the whole line, all 12 rows: polynomial left kernel.  y A = 0 and y b = F(x): the common zeros of all such F
def lpoly(e, pt):
    s_ = fmpz_poly([0])
    for m, v in pdict(e).items():
        q = fmpz_poly([v])
        for i in range(4):
            if m[i]: q = q*pt[i]**m[i]
        s_ += q
    return s_
x = fmpz_poly([0, 1]); o = fmpz_poly([1]); z0 = fmpz_poly([0]); QP = qpoly()
def leftkernel(A):
    """basis over Q[x] of the left kernel module {y : y A = 0} by unimodular row reduction of (A | I) (Hermite form)."""
    m, k = len(A), len(A[0]); W = [[fmpq_poly(v) for v in A[i]] + [fmpq_poly([int(i == j)]) for j in range(m)] for i in range(m)]; r0 = 0
    for c in range(k):
        while True:
            nz = [i for i in range(r0, m) if W[i][c] != 0]
            if not nz: break
            i0 = min(nz, key=lambda i: W[i][c].degree()); W[r0], W[i0] = W[i0], W[r0]; done = True
            for i in range(r0 + 1, m):
                if W[i][c] != 0:
                    q = W[i][c]//W[r0][c]; W[i] = [u - q*v for u, v in zip(W[i], W[r0])]
                    if W[i][c] != 0: done = False
            if done: r0 += 1; break
        if r0 == m: break
    return [w[k:] for w in W[r0:]], r0
for nm, pt in (('(1,0,0,x)', (o, z0, z0, x)), ('(1,x,x,0)', (o, x, x, z0)), ('(1,x,0,-1)', (o, x, z0, -o))):
    A = [[lpoly(e, pt) for e in rw] for rw in QP]; nn = lpoly(NN, pt); ker, rk = leftkernel(A); g = fmpq_poly([0])
    for y in ker:
        assert all(sum((y[i]*fmpq_poly(A[i][j]) for i in range(12)), fmpq_poly([0])) == 0 for j in range(8))
        g = g.gcd(y[QORDER.index('c2')] - 2*y[QORDER.index('c3')])
    # y A = 0 and y b = N^2 (y_c2 - 2 y_c3): the ideal of all such values is generated by N^2 * g.  A solution at x needs N^2 g = 0.
    ok = True; bad = []
    if g.degree() > 0:
        for fac, mu in g.factor()[1]: bad.append(str(fac))
    R('line %s: generic rank %d; Q[x]-ideal of forced equations y_c2 - 2 y_c3 has generator of degree %d' % (nm, rk, g.degree()), g != 0 and g.degree() == 0, 'extra parameters to look at: %s' % bad)
for nm, q in (('(0,0,0,1) on (s,0,0,t)', (0, 0, 0, 1)), ('(0,1,1,0) on (s,t,t,0)', (0, 1, 1, 0)), ('(0,1,0,0) on (s,t,0,-s)', (0, 1, 0, 0)), ('(0,1,1,2)', (0, 1, 1, 2))): R('point at infinity %s: no solution' % nm, not qsolvable(q))
R.end()
