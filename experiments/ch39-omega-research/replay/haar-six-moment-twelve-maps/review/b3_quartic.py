"""Section 9.3: the twelve quartic equations.  (a) every printed row is the Gamma-orbit sum of the printed function; (b) right sides;
(c) the twelve functions are ALL Gamma-invariant quartic forms that vanish at i, j and have orbit sum 0 on the four rays of U, so the twelve equations lose nothing;
(d) equivariance; (e) agreement with the full 35 equations at integer rays."""
import random
from quart190 import *
R = Report(); a, b, c, d = G; n = NN; M = [[lift(x) for x in r] for r in Mmat(G)]
dot = lambda p, q: sum((x*y for x, y in zip(p[1:], q[1:])), p[0]*q[0])
R('<g hbar, e> = 0 for h = sigma(g) and for h = sigma(g) k', dot(mul(G, conj(sigma(G))), E) == 0 and dot(mul(G, conj(mul(sigma(G), K))), E) == 0)
R('<q,e>^2 is invariant under q -> qbar and sigma', dot(conj(G), E)**2 == dot(G, E)**2 == dot(sigma(G), E)**2)
hur = [x for x in U + V if dot(x, E)]; orbit = {canon(y) for y in ((1, 1, 1, 1), conj((1, 1, 1, 1)), sigma((1, 1, 1, 1)), sigma(conj((1, 1, 1, 1))))}
R('Hurwitz rays with <q,e> != 0: i, j and one Gamma-orbit of four rays of U', {canon(x) for x in hur} == orbit | {I, J} and len(orbit) == 4 and orbit <= {canon(x) for x in U})
# ---- the functions, typed from the table (quartic forms: linear ones carry a factor |q|^2)
sq = lambda x: x*x
Pif = lambda A, i, j: A[UP1[i]][UP2[j]]*A[UP2[i]][UP1[j]]
FN = {'a1': lambda A, n: n*(A[0][0] + A[1][1]), 'a4': lambda A, n: n*(A[0][2] + A[2][0] - A[1][2] - A[2][1]),
      'c1': lambda A, n: Pif(A, 0, 0) + Pif(A, 1, 1), 'c2': lambda A, n: Pif(A, 2, 2), 'c3': lambda A, n: Pif(A, 0, 1) + Pif(A, 1, 0), 'c4': lambda A, n: Pif(A, 0, 2) + Pif(A, 2, 0) - Pif(A, 1, 2) - Pif(A, 2, 1),
      'f1': lambda A, n: sq(A[2][2]) + n*A[2][2], 'f2': lambda A, n: sq(A[0][0]) + sq(A[1][1]) - 2*sq(A[2][2]), 'f3': lambda A, n: n*(A[0][1] + A[1][0]) + sq(A[2][2]) - n*n,
      'e1': lambda A, n: A[2][0]*A[2][1], 'e2': lambda A, n: A[0][1]*A[0][2] - A[1][2]*A[1][0], 'e3': lambda A, n: A[1][1]*A[1][2] - A[0][2]*A[0][0]}
gam = lambda q: [q, conj(q), sigma(q), sigma(conj(q))]
R('the twelve functions vanish at i and j', all(f(Mmat(x), 1) == 0 for f in FN.values() for x in (I, J)))
R('their sums over the four rays of U vanish', all(sum(f(Rint(x), 1) for x in orbit) == 0 for f in FN.values()))
alC = [x for x in U if all(Rint(x)[i][j] for i, j in ((1, 0), (2, 1), (0, 2)))]; beC = [x for x in U if all(Rint(x)[i][j] for i, j in ((0, 1), (1, 2), (2, 0)))]
R('alpha / beta classes: 4 + 4 labels', len(alC) == 4 and len(beC) == 4 and not set(alC) & set(beC))
T = dict(zip(QORDER, qpoly())); fac = {}; ok = True
for k, f in FN.items():
    for x in U:
        S = PZ
        for q in gam(mul(G, x)): S = S + f(Mmat(q), norm(q))                    # |g c|^2 = 4 N: S is 16 times the value for the unit label
        Rc = Rint(x); co = [Rc[0][1], Rc[0][2], Rc[1][0], Rc[1][2], Rc[2][0], Rc[2][1], int(x in alC), int(x in beC)]
        want = sum((T[k][j]*co[j] for j in range(8) if co[j]), PZ)
        if want == 0: ok = ok and S == 0; continue
        m0 = next(iter(pdict(want))); t = Fraction(pdict(S).get(m0, 0), 16*pdict(want)[m0]); ok = ok and S*t.denominator == want*(16*t.numerator) and t > 0
        fac.setdefault(k, set()).add(t)
R('row k at the coefficients of R_c equals the Gamma-orbit sum of function k at g c, up to one positive factor per row (all 8 labels)', ok and all(len(v) == 1 for v in fac.values()), {k: int(min(v)) for k, v in fac.items()})
rh = {k: 96*haar((b + c)**2*lift(f(M, n)))/2/min(fac[k]) for k, f in FN.items()}
R('right sides after nu -> 96 nu: 1 (c2), -2 (c3), 0 (others)', all(rh[k] == QRHS[k] for k in QORDER), {k: str(v) for k, v in rh.items() if v})
# ---- (c) completeness
m4 = {m: i for i, m in enumerate(MONO4)}
def vec(e):
    v = [0]*35
    for m, x in pdict(e).items(): v[m4[m]] = x
    return v
def act(e, f): return e.compose(*[lift(x) for x in f(G)], ctx=CTX)
inv = []
for m in MONO4:
    e = CTX.from_dict({m: 1}); inv.append(vec(e + act(e, conj) + act(e, sigma) + act(e, lambda q: sigma(conj(q)))))
Bi = fmpz_mat(inv); rk = Bi.rank(); rref, den, _ = Bi.rref(); basis = [[int(rref[i, j]) for j in range(35)] for i in range(rk)]
ev = lambda v, q: sum(x*monoval(q, m) for x, m in zip(v, MONO4) if x)
cond = fmpz_mat([[ev(v, I) for v in basis], [ev(v, J) for v in basis], [sum(ev(v, x) for x in orbit) for v in basis]])
def orbsum(f):                                                       # e1, e2, e3 are not Gamma-invariant themselves; their equations are those of the orbit sums
    S = PZ
    for q in gam(G): S = S + lift(f(Mmat(q), norm(q)))
    return S
R('a1 ... f3 are Gamma-invariant; e1, e2, e3 are not (they stand for their orbit sums)', all((orbsum(f) == 4*lift(f(M, n))) == (k[0] != 'e') for k, f in FN.items()))
fv = fmpz_mat([vec(orbsum(f)) for f in FN.values()])
R('the Gamma-invariant quartic forms have dimension %d, the conditions at i, j, U have rank %d, and the twelve orbit sums are independent and span the rest' % (rk, cond.rank()), fv.rank() == 12 and rk - cond.rank() == 12 and fmpz_mat([[int(fv[i, j]) for j in range(35)] for i in range(12)] + inv).rank() == rk)
# ---- (d) equivariance under sigma, tau, rho, kappa
MAP = {'s': sigma, 't': lambda g: (g[0], -g[1], -g[2], g[3]), 'r': lambda g: mul(g, I), 'k': lambda g: mul(g, K)}
Dg = {'r': (1, -1, -1), 'k': (-1, -1, 1)}
# nu_c R_c: g -> sigma g: Z -> P Z P, al <-> be;  g -> k g kbar: Z -> K Z K;  g -> g v: Z -> R_v^T Z (R_v diagonal)
def colmap(w, name):
    if name in ('al', 'be'): return ({'al': 'be', 'be': 'al'}[name] if w == 's' else name), 1
    i, j = int(name[1]), int(name[2])
    if w == 's': pi, sg_ = (1, 0, 2), (1, 1, -1); return 'Z%d%d' % (pi[i], pi[j]), sg_[i]*sg_[j]
    if w == 't': K_ = (-1, -1, 1); return name, K_[i]*K_[j]
    return name, Dg[w][i]
ok = True; sgn = {}
for k in QORDER:
    for w in 'strk':
        e0 = None
        for j, cn in enumerate(QCOL):
            c2, s = colmap(w, cn); im = compose(T[k][QCOL.index(c2)], MAP[w](G))*s; e = T[k][j]
            if im == 0 and e == 0: continue
            e1 = 1 if im == e else (-1 if im == -e else None); ok = ok and e1 is not None and e0 in (None, e1); e0 = e1
        sgn[k, w] = e0
R('each row is mapped to +- itself by sigma, tau, rho, kappa; c2, c3 to + themselves', ok and all(sgn[k, w] == 1 for k in ('c2', 'c3') for w in 'strk'))
# ---- (e) full system
H4 = [Fraction(1, 2)*haar((b + c)**2*CTX.from_dict({m: 1})) for m in MONO4]; D4 = math.lcm(*[x.denominator for x in H4]); H4 = [int(x*D4) for x in H4]
def full(g, second=False):
    h = mul(sigma(g), K) if second else sigma(g); lab = U + [g, h]; pts = {canon(mul(x, conj(y))) for x in lab for y in lab}; pts = [q for q in pts if q[1] + q[2]]
    A = [[monoval(q, m) for q in pts] for m in MONO4]; return fmpz_mat(A).rank() == fmpz_mat([r + [x] for r, x in zip(A, H4)]).rank()
rnd = random.Random(3); tst = [g for g in itertools.product(range(-1, 2), repeat=4) if any(g) and canon(g) == g] + [canon(g) for g in ([rnd.randint(-6, 6) for _ in range(4)] for _ in range(400)) if any(g)]
bad = [g for g in tst if full(g) != qsolvable(g)]; good = {g for g in tst if qsolvable(g)}
R('12 equations and the 35 quartic equations agree at %d integer rays (h = sigma g); solvable set %s' % (len(tst), sorted(good)), not bad and good == {canon(mul(E, x)) for x in U})
R('the same 35 equations for h = sigma(g) k', all(full(g, True) == qsolvable(g) for g in tst))
R.end()
