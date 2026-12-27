"""Sections 3, 5, 6 of the reviewed note.  Section 3 is redone on the parametrised quadric Phi = 0 (not by division by Phi)."""
import random
from flint import fmpz_poly, fmpq_poly
from rows190 import *
from collections import Counter
R = Report(); RP, RM = rows_plus(), rows_minus(); a, b, c, d = G; N = NN; rnd = random.Random(31)
Pi = (a**2 - b**2)*(a**2 - c**2)*(b**2 - d**2)*(c**2 - d**2); Phi = a*b - a*c + b*d + c*d
# ================= section 3
C4 = fmpz_mpoly_ctx.get(('u1', 'u2', 'v1', 'v2'), 'degrevlex'); u1, u2, v1, v2 = C4.gens(); Z4 = C4.from_dict({})
par = (2*u1*v1, u2*(v2 - v1), -u2*(v1 + v2), 2*u1*v2); sb = lambda e: e.compose(*par, ctx=C4) if e != 0 else Z4
vv = v1**2 + v2**2; uu = 2*u1**2 + u2**2
R('parametrisation: Phi = 0; (b-c, b+c) = 2 u2 (v2, -v1), (a, d) = 2 u1 (v1, v2); N = 2 (v1^2+v2^2)(2 u1^2+u2^2)', sb(Phi) == 0 and par[1] - par[2] == 2*u2*v2 and par[1] + par[2] == -2*u2*v1 and sb(N) == 2*vv*uu)
# surjectivity over R: Phi = <(a,d),(b-c,b+c)>.  If (a,d) != 0 take v = (a,d), u1 = 1/2; then (b-c,b+c) is a real multiple of (v2,-v1).  If (a,d) = 0 take v orthogonal to (b-c,b+c), u1 = 0.
M = [[sb(x) for x in r] for r in Mmat(G)]; n = sb(N); t = [M[i][0] + M[i][1] for i in range(3)]              # t_i = sqrt2 N n_i
w2 = t[0]*t[0] - t[1]*t[1]                                                                                  # 2 N^2 omega
R('R21 = -R20, n_2 = 0, 2 R20^2 + R22^2 = 1', M[2][1] == -M[2][0] and t[2] == 0 and 2*M[2][0]**2 + M[2][2]**2 == n**2)
R('2 N^2 omega = -32 v1 v2 (v1^2 - v2^2)(2 u1^2 + u2^2)^2 as printed', w2 == -32*v1*v2*(v1**2 - v2**2)*uu**2)
r = M[2][0]; s = [[x*x for x in q] for q in M]; p_, q_ = s[0][0] - s[2][2], s[1][1] - s[2][2]
R('R02 R11 + R00 R12 = r omega,  p - q = r^2 omega', 2*n*(M[0][2]*M[1][1] + M[0][0]*M[1][2]) == r*w2 and 2*n*n*(p_ - q_) == r*r*w2)
row = {k: [sb(e) for e in RP[k]] for k in ('A-S', 'A-4', 'A-2')}; iz, iw, il = 1, 3, 6
# RP rows: Z entries * N^3, lambda * N^6; A-2 divided by N.   lambda -> -lambda as in the note.
R('(A-4): (1 - r^2) r (Z02 - Z12) = 0', row['A-4'][iz] == (n*n - r*r)*r and row['A-4'][iw] == -(n*n - r*r)*r and row['A-4'][il] == 0)
R('(A-S): r[(2q-p) Z02 - (2p-q) Z12] = 2 lambda omega^2', row['A-S'][iz] == r*(2*q_ - p_) and row['A-S'][iw] == -r*(2*p_ - q_) and 4*row['A-S'][il] == 2*n*n*w2*w2)
R('(A-2): R02 R11 Z02 + R00 R12 Z12 = - lambda omega^2', row['A-2'][iz] == M[0][2]*M[1][1] and row['A-2'][iw] == M[0][0]*M[1][2] and 4*n*row['A-2'][il] == -n*n*w2*w2)
R('with Z02 = Z12 = z the left sides are -3 r^3 omega z and r omega z', 2*n*n*(row['A-S'][iz] + row['A-S'][iw]) == -3*r*r*r*w2 and 2*n*(row['A-2'][iz] + row['A-2'][iw]) == r*w2)
# so 2 lambda om^2 = -3 r^3 om z, - lambda om^2 = r om z  ->  2 lambda om^2 = 3 r^2 lambda om^2:  r^2 = 2/3 > 1/2.  Reality is used only in r^2 <= 1/2.
lines4 = {'v1=0': (u1, u2, Z4, v2), 'v2=0': (u1, u2, v1, Z4), 'v1=v2': (u1, u2, v1, v1), 'v1=-v2': (u1, u2, v1, -v1)}; got = {}
for k, sbt in lines4.items(): got[k] = [e.compose(*sbt, ctx=C4) for e in par]
R('omega = 0 is the union of the four lines (3.2)', got['v1=0'][0] == 0 and got['v1=0'][1] == -got['v1=0'][2] and got['v2=0'][3] == 0 and got['v2=0'][1] == got['v2=0'][2] and got['v1=v2'][1] == 0 and got['v1=v2'][3] == got['v1=v2'][0] and got['v1=-v2'][2] == 0 and got['v1=-v2'][3] == -got['v1=-v2'][0])
ps = Lz(mul(G, conj(sigma(G))), ID3); L4 = {'a=0,b=-c': (PZ, b, -b, d), 'b=c,d=0': (a, b, b, PZ), 'b=0,d=a': (a, PZ, c, a), 'c=0,d=-a': (a, b, PZ, -a)}
R('psi = 0 identically on the four lines (3.2)', all(compose(lift(e), q) == 0 for q in L4.values() for e in ps))
R('there h is the ray g or the ray k g', all(lift(x) == lift(y) for x, y in zip(sigma(L4['b=c,d=0']), L4['b=c,d=0'])) and all(lift(x) == -lift(y) for x, y in zip(sigma(L4['a=0,b=-c']), L4['a=0,b=-c'])) and all(any(all(lift(x) == e*lift(y) for x, y in zip(sigma(q), mul(K, q))) for e in (1, -1)) for q in (L4['b=0,d=a'], L4['c=0,d=-a'])))
# ================= section 5: Theta = 0
MAP = {'s': sigma, 't': lambda g: (g[0], -g[1], -g[2], g[3]), 'r': lambda g: mul(g, I), 'k': lambda g: mul(g, K)}
def words(gens, L):
    for l in range(L + 1): yield from itertools.product(gens, repeat=l)
pl = {'b=c': lambda x, y, z: (x, y, y, z), 'b=-c': lambda x, y, z: (x, y, -y, z), 'a=d': lambda x, y, z: (x, y, z, x), 'a=-d': lambda x, y, z: (x, y, z, -x)}; C3 = fmpz_mpoly_ctx.get(('x', 'y', 'z'), 'degrevlex'); X3 = C3.gens(); found = {}
for nm, f in pl.items():
    for w in words('trk', 2):
        g = f(*X3)
        for q in w: g = MAP[q](g)
        if g[1] == g[2]: found.setdefault(nm, w)
R('tau, rho, kappa carry each of b = +-c, a = +-d to b = c', len(found) == 4, found)
def lpoly(e, pt):
    s_ = fmpz_poly([0])
    for m, v in pdict(e).items():
        q = fmpz_poly([v])
        for i in range(4):
            if m[i]: q = q*pt[i]**m[i]
        s_ += q
    return s_
x = fmpz_poly([0, 1]); o = fmpz_poly([1]); z0 = fmpz_poly([0])
def bareiss(M_):
    M_ = [list(r_) for r_ in M_]; n_ = len(M_); sg = 1; pr = fmpz_poly([1])
    for k in range(n_ - 1):
        i0 = next((i for i in range(k, n_) if M_[i][k] != 0), None)
        if i0 is None: return z0
        if i0 != k: M_[k], M_[i0] = M_[i0], M_[k]; sg = -sg
        for i in range(k + 1, n_):
            for j in range(k + 1, n_): M_[i][j] = (M_[i][j]*M_[k][k] - M_[i][k]*M_[k][j])//pr
        pr = M_[k][k]
    return M_[-1][-1]*sg
for bl, rows, claim in (('N_Z', RP, x**5*(x**2 - 1)*(x**2 - 4)), ('N_m', RM, x**5*(x**2 - 1)**3*(x**2 - 4))):
    L = [[lpoly(e, (z0, o, o, x)) for e in v[:6]] for v in rows.values()]; g = z0; cnt = 0
    for sub in itertools.combinations(range(len(L)), 6):                                  # all 6x6 minors
        dt = bareiss([L[i] for i in sub]); cnt += 1
        if dt != 0: g = g.gcd(dt)
    g = g//g.content() if g != 0 else g
    R('line (0,1,1,x), %s: gcd over Q[x] of all %d minors of order 6 is the printed one' % (bl, cnt), g == claim or g == -claim, 'gcd = %s' % (g.factor(),))
    R('   ... rank 5 at x = +-2', all(fmpz_mat([[int(subst(e, (0, 1, 1, t_))) for e in v[:6]] for v in rows.values()]).rank() == 5 for t_ in (2, -2)))
def ray(g): return canon(tuple(int(v) for v in g))
orb = {ray((0, 1, 1, 2))}
while True:
    new = orb | {ray(MAP[w](g)) for w in 'strk' for g in orb}
    if new == orb: break
    orb = new
P8 = {ray(g) for g in ((0, 1, 1, 2), (0, 1, 1, -2), (2, 1, -1, 0), (2, -1, 1, 0), (1, 2, 0, -1), (1, -2, 0, -1), (1, 0, 2, 1), (1, 0, -2, 1))}
R('orbit of (0,1,1,2) = the eight points', orb == P8)
# lines as Pluecker vectors
def plk(p, q): return canon(tuple(p[i]*q[j] - p[j]*q[i] for i in range(4) for j in range(i + 1, 4)))
LN = {'b=c=0': ((1, 0, 0, 0), (0, 0, 0, 1)), 'a=d=0': ((0, 1, 0, 0), (0, 0, 1, 0)), 'b=c,d=0': ((1, 0, 0, 0), (0, 1, 1, 0)), 'a=0,b=-c': ((0, 0, 0, 1), (0, 1, -1, 0)), 'c=0,d=a': ((0, 1, 0, 0), (1, 0, 0, 1)), 'b=0,d=-a': ((0, 0, 1, 0), (1, 0, 0, -1)), 'c=0,d=-a': ((0, 1, 0, 0), (1, 0, 0, -1)), 'b=0,d=a': ((0, 0, 1, 0), (1, 0, 0, 1))}
def lorbit(ls, gens='strk'):
    cur = {plk(*l): l for l in ls}
    while True:
        new = dict(cur)
        for l in list(cur.values()):
            for w in gens: l2 = (MAP[w](l[0]), MAP[w](l[1])); new.setdefault(plk(*l2), l2)
        if len(new) == len(cur): return set(cur)
        cur = new
six = {plk(*LN[k]) for k in list(LN)[:6]}; eight = {plk(*l) for l in LN.values()}
R('orbits of {b=c=0}, {b=c,d=0} under sigma, tau, rho, kappa = the first six lines', lorbit([LN['b=c=0'], LN['b=c,d=0']]) == six)
R('orbit of the first six and the lines (3.2) under sigma, tau, kappa stays inside the eight lines', lorbit(list(LN.values()), 'stk') == eight)
# ================= section 6: the converse, as polynomial identities
FP = {'a=b': (a, a, c, d), 'a=-b': (a, -a, c, d), 'a=c': (a, b, a, d), 'a=-c': (a, b, -a, d), 'b=d': (a, b, c, b), 'b=-d': (a, b, c, -b), 'c=d': (a, b, c, c), 'c=-d': (a, b, c, -c)}
def constker(rows, q, m):
    """constant kernel vectors (column combinations) along the family q: solve on random points, verify as an identity."""
    pts = [tuple(rnd.randint(-40, 40) for _ in range(4)) for _ in range(6)]; A = []
    for p0 in pts: g = tuple(int(subst(lift(e), p0)) if not isinstance(e, int) else e for e in q); A += [[int(subst(e, g)) for e in v[:m]] for v in rows.values()]
    ker, k = fmpz_mat(A).nullspace(); vs = [[int(ker[i, j]) for i in range(m)] for j in range(k)]
    assert all(sum((compose(v[i], q)*w[i] for i in range(m) if w[i]), PZ) == 0 for w in vs for v in rows.values()); return [canon(w) for w in vs]
km = {k: constker(RM, q, 6) for k, q in FP.items()}
R('N_m has a constant kernel vector on each of the eight planes; on a = b it is (1,0,0,1,1,0)', all(len(v) == 1 for v in km.values()) and km['a=b'] == [(1, 0, 0, 1, 1, 0)], km)
FL = {k: tuple(lift(x0)*a + lift(y0)*b for x0, y0 in zip(*l)) for k, l in LN.items()}
kp = {k: constker(RP, FL[k], 6) for k in list(LN)[:6]}; kmm = {k: constker(RM, FL[k], 6) for k in list(LN)[:6]}
inspan = lambda vs, w: fmpz_mat([list(v) for v in vs] + [list(w)]).rank() == len(vs)
R('first six lines: Z20 = Z21 = 1 is in the kernel of N_Z, Z20 = -Z21 = 1 in the kernel of N_m', all(kp[k] and inspan(kp[k], (0, 0, 0, 0, 1, 1)) for k in kp) and all(kmm[k] and inspan(kmm[k], (0, 0, 0, 0, 1, -1)) for k in kmm))
# exact statement of theorem A at random rays of each stratum and off it
def ranks(g): return tuple(fmpz_mat([[int(subst(e, g)) for e in v[:m]] for v in rows.values()]).rank() for rows, m in ((RP, 7), (RM, 6), (RP, 6)))
tab = {k: Counter(ranks(tuple(p0*x0 + q0*y0 for x0, y0 in zip(*l)))[:2] for p0 in range(1, 12) for q0 in range(-11, 12) if q0 and math.gcd(p0, q0) == 1) for k, l in LN.items()}
print('ranks (N_p, N_m) on the lines, 1 <= p <= 11, |q| <= 11:', {k: dict(v) for k, v in tab.items()})
EXP = {'b=c=0': (6, 5), 'a=d=0': (6, 5), 'b=c,d=0': (3, 3), 'a=0,b=-c': (3, 3), 'c=0,d=a': (4, 3), 'b=0,d=-a': (4, 3), 'c=0,d=-a': (6, 6), 'b=0,d=a': (6, 6)}
R('general ranks on the eight lines as in the table of section 6 (the largest value found)', all(max(tab[k]) == EXP[k] for k in EXP))
R('ranks at the points: (6,5) at (0,1,1,+-2), (2,+-1,-+1,0); (5,5) at the four others', all(ranks(g)[:2] == (6, 5) for g in ((0, 1, 1, 2), (0, 1, 1, -2), (2, 1, -1, 0), (2, -1, 1, 0))) and all(ranks(g)[:2] == (5, 5) for g in ((1, 2, 0, -1), (1, -2, 0, -1), (1, 0, 2, 1), (1, 0, -2, 1))))
R.end()
