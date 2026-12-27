"""Section 9.5 of the reviewed note: the plane a = b.
Input: the reviewed certificates (../cert_law.txt).  They are multiplied out with MY rows (quart190.table) by plain-Python dictionaries;
then the statement about the 17 x 17 grid is examined: degrees, homogeneity, and what the grid alone proves."""
import os, re
from quart190 import *
R = Report(); HERE = os.path.dirname(os.path.abspath(__file__))
# ---- plain polynomials in (a,c,d): {(i,j,k): int}
def pmul(f, g):
    out = {}
    for m, v in f.items():
        for l, w in g.items():
            k = (m[0] + l[0], m[1] + l[1], m[2] + l[2]); out[k] = out.get(k, 0) + v*w
    return {k: v for k, v in out.items() if v}
def padd(f, g, s=1):
    out = dict(f)
    for k, v in g.items(): out[k] = out.get(k, 0) + s*v
    return {k: v for k, v in out.items() if v}
class PP:
    """wrapper so that q190.Mmat and quart190.table run on plain dictionaries"""
    __slots__ = ('f',)
    def __init__(s, f): s.f = f
    def c(o): return o.f if isinstance(o, PP) else ({(0, 0, 0): o} if o else {})
    def __add__(s, o): return PP(padd(s.f, PP.c(o)))
    __radd__ = __add__
    def __neg__(s): return PP({k: -v for k, v in s.f.items()})
    def __sub__(s, o): return PP(padd(s.f, PP.c(o), -1))
    def __rsub__(s, o): return PP(padd(PP.c(o), s.f, -1))
    def __mul__(s, o): return PP(pmul(s.f, PP.c(o)))
    __rmul__ = __mul__
a, c, d = PP({(1, 0, 0): 1}), PP({(0, 1, 0): 1}), PP({(0, 0, 1): 1}); g = (a, a, c, d); n = norm(g)
R('N on the plane is 2 a^2 + c^2 + d^2', n.f == {(2, 0, 0): 2, (0, 2, 0): 1, (0, 0, 2): 1})
T = table(Mmat(g), n); ROW4 = {k: {x: PP.c(v) for x, v in T[k].items() if PP.c(v)} for k in QORDER}
QP = dict(zip(QORDER, qpoly()))
# my table carries a factor N in a1 and a4 (all rows quartic); the certificates use these two rows without it (degree 2).  Their right side is 0, so nothing changes.
T1 = table(Mmat(g), PP({(0, 0, 0): 1})); ROW = {k: ({x: PP.c(v) for x, v in T1[k].items() if PP.c(v)} if k in ('a1', 'a4') else ROW4[k]) for k in QORDER}
R('rows a1, a4: my quartic form = N times the quadratic form used by the certificates', all(pmul(n.f, ROW[k][x]) == ROW4[k][x] for k in ('a1', 'a4') for x in ROW4[k]) and all(set(ROW[k]) == set(ROW4[k]) for k in ROW))
def sub_plane(e):
    out = {}
    for m, v in pdict(e).items(): k = (m[0] + m[1], m[2], m[3]); out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v}
R('my rows on (a,a,c,d): the plain-Python evaluation agrees with the polynomial library', all(sub_plane(QP[k][j]) == ROW4[k].get(x, {}) for k in QORDER for j, x in enumerate(QCOL)))
# ---- certificates
C = {}; cur = None
for ln in open(os.path.join(HERE, '..', 'cert_law.txt')):
    if ln.startswith('#') or not ln.strip(): continue
    if ln.startswith('['):
        m = re.match(r'\[(\w+)\] multiplier (\d+) ; target (.*)$', ln.strip()); cur = C.setdefault(m.group(1), dict(mult=int(m.group(2)), target=m.group(3), y={})); continue
    k, i, j, l, v = ln.split(); y = cur['y'].setdefault(k, {}); key = (int(i), int(j), int(l)); assert key not in y; y[key] = int(v)
R('three certificates', set(C) == {'P1', 'P2', 'P4'} and all(set(v['y']) <= set(QORDER) for v in C.values()), {k: (v['mult'], v['target'], sum(len(y) for y in v['y'].values())) for k, v in C.items()})
n3 = n*n*n; TG = {'P1': (n3*n*c*d*(c*c - d*d)).f, 'P2': (n3*a*c*c*c*(a*a - c*c)).f, 'P4': (n3*n*a*a*(c*c - d*d)).f}
def linrow(k): return 2 if k in ('a1', 'a4') else 0
for nm, ce in C.items():
    ok = True
    for x in QCOL:
        s = {}
        for k, y in ce['y'].items():
            if x in ROW[k]: s = padd(s, pmul(y, ROW[k][x]))
        ok = ok and s == {}
    r = {}
    for k, y in ce['y'].items():
        if QRHS[k]: r = padd(r, {m: v*QRHS[k] for m, v in y.items()})
    R('certificate %s with my rows: the eight columns vanish, y_c2 - 2 y_c3 = %d * %s' % (nm, ce['mult'], ce['target']), ok and r == {m: v*ce['mult'] for m, v in TG[nm].items()})
    dg = {k: {sum(m) for m in y} for k, y in ce['y'].items()}
    R('   %s: every y_k is homogeneous' % nm, all(len(v) == 1 for v in dg.values()), {k: min(v) for k, v in dg.items()})
rd = {k: {sum(m) for x in v.values() for m in x} for k, v in ROW.items()}
# degree bookkeeping: rows a1, a4 are N R_ij * Z so they carry the factor N; the note's program uses them with degree 2 or 4?
print('degrees of the rows on the plane:', {k: sorted(v) for k, v in rd.items()})
tot = {(nm, k): min({sum(m) for m in y}) + min(rd[k]) for nm, ce in C.items() for k, y in ce['y'].items()}
print('total degrees y_k * row:', sorted(set(tot.values())), {k: v for k, v in tot.items() if v != 16})
# the grid statement.  Dehomogenise a = 1: each of the 9 identities is a polynomial in (c,d) of degree <= D in each variable; it is zero iff it vanishes on (D+1) x (D+1) points.
def degs(k, y): return [max(m[i] for m in y) for i in (1, 2)]
Dmax = 0
for nm, ce in C.items():
    for x in QCOL:
        for k, y in ce['y'].items():
            if x in ROW[k]:
                dy = degs(k, y); dr = degs(k, ROW[k][x]); Dmax = max(Dmax, dy[0] + dr[0], dy[1] + dr[1])
    Dmax = max([Dmax] + [m[i] for m in TG[nm] for i in (1, 2)])
R('largest possible degree in c or in d after a = 1, before cancellation: %d; a 17 x 17 grid (-8..8) suffices iff this is <= 16' % Dmax, Dmax <= 16)
bad = 0
def ev(f, c0, d0): return sum(v*c0**m[1]*d0**m[2] for m, v in f.items())
for c0 in range(-8, 9):
    for d0 in range(-8, 9):
        rv = {k: {x: ev(f, c0, d0) for x, f in ROW[k].items()} for k in QORDER}
        for nm, ce in C.items():
            yv = {k: ev(y, c0, d0) for k, y in ce['y'].items()}
            if any(sum(yv[k]*rv[k].get(x, 0) for k in yv) for x in QCOL) or sum(yv[k]*QRHS[k] for k in yv) != ce['mult']*ev(TG[nm], c0, d0): bad += 1
R('grid evaluation -8..8 x -8..8 at a = 1: all identities hold', bad == 0)
R('grid alone is a proof only together with homogeneity: homogeneous identity F(a,c,d) = a^D F(1,c/a,d/a), so F(1,.,.) = 0 gives F = 0, a = 0 included', all(len({sum(m) for m in y}) == 1 for ce in C.values() for y in ce['y'].values()))
# ---- common zeros.  a = 0: c d (c^2 - d^2) = 0.   a != 0: c^2 = d^2 and (c = 0 or a^2 = c^2)
Z9 = [(0, 0, 1, 0), (0, 0, 0, 1), (0, 0, 1, 1), (0, 0, 1, -1), (1, 1, 0, 0)] + [(1, 1, s, t) for s in (1, -1) for t in (1, -1)]
val = lambda q: tuple(ev3 for ev3 in (q[2]*q[3]*(q[2]**2 - q[3]**2), q[0]*q[2]**3*(q[0]**2 - q[2]**2), q[0]**2*(q[2]**2 - q[3]**2)))
R('the nine rays are common zeros; the small integer rays with a = b, |entries| <= 12, give no others', all(val(q) == (0, 0, 0) for q in Z9) and {canon((x, x, y, z)) for x in range(0, 13) for y in range(-12, 13) for z in range(-12, 13) if (x or y or z) and val((x, x, y, z)) == (0, 0, 0)} == {canon(q) for q in Z9})
hur = {canon(x) for x in U + V}
R('six of the nine are Hurwitz rays and unsolvable; the other three (1,1,0,0), (0,0,1,+-1) are solvable', sorted(canon(q) for q in Z9 if canon(q) not in hur) == sorted([(1, 1, 0, 0), (0, 0, 1, 1), (0, 0, 1, -1)]) and all(qsolvable(q) == (canon(q) not in hur) for q in Z9))
# ---- transitivity on the planes, the eight rays
MAP = {'s': sigma, 't': lambda q: (q[0], -q[1], -q[2], q[3]), 'r': lambda q: mul(q, I), 'k': lambda q: mul(q, K)}
def imgs(nv):      # plane as a covector up to sign; image under an orthogonal map q -> f(q) is the covector f(nv)
    cur = {canon(nv)}
    while True:
        new = cur | {canon(f(x)) for f in MAP.values() for x in cur}
        if new == cur: return cur
        cur = new
PLN = [(1, -1, 0, 0), (1, 1, 0, 0), (1, 0, -1, 0), (1, 0, 1, 0), (0, 1, 0, -1), (0, 1, 0, 1), (0, 0, 1, -1), (0, 0, 1, 1)]
orth = all(norm(f(G)) == NN for f in MAP.values())
R('the four maps are orthogonal and act transitively on the eight planes', orth and imgs((1, -1, 0, 0)) == {canon(x) for x in PLN})
E8 = {canon(mul(E, x)) for x in U}
R('e U = {1+-i, 1+-j, i+-k, j+-k} is permuted by the four maps', E8 == {canon(x) for x in ((1, 1, 0, 0), (1, -1, 0, 0), (1, 0, 1, 0), (1, 0, -1, 0), (0, 1, 0, 1), (0, 1, 0, -1), (0, 0, 1, 1), (0, 0, 1, -1))} and all({canon(f(x)) for x in E8} == E8 for f in MAP.values()))
R.end()
