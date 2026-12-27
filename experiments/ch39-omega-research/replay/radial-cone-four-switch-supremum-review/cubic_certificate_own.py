#!/usr/bin/env python3
"""Second reader, part 6: the cubic certificate of Theorem 1 (class H, q < q_s), rebuilt from the text of section 2.

Taken over from radial-cone-class-h-exact-certificate.json: the multipliers without a leading '~', the list of 28 inequalities, the three factors.
Everything else is recomputed.  Differences from the note's program: no orbits (all 1414910 cubic monomials are looked at one by one);
the 60 unknown numbers are found from a 180 x 180 rational system (multiplication matrices of Q(p)), the equations are chosen here;
the laws of the 203 patterns come from tensors over the rays of the blocks; the best constants of Theorem 2 are bracketed from both sides.
Also checked: the statements used in 2.3 (strictness), with "coarser than R" and with the literal reading "not finer than R".
Controls that must fail: --break=root (q_s + 1e-15), --break=mult (one solved number times 1+1e-12), --break=ineq (one inequality reversed)
Last line: RESULT: as stated / RESULT: FAILED
"""
import itertools, json, os, sys, time
from fractions import Fraction as Fr
import numpy as np
from flint import fmpq, fmpq_poly, fmpq_mat, arb, arb_mat, ctx, nmod_mat
ctx.prec = 300
BREAK = next((a.split('=', 1)[1] for a in sys.argv[1:] if a.startswith('--break=')), None)
OK = True; T0 = time.time(); HERE = os.path.dirname(os.path.abspath(__file__))
def check(name, cond, info=''):
    global OK; OK = OK and bool(cond); print(('[ok]   ' if cond else '[FAIL] ') + name + ('   ' + info if info else ''), flush=True)
J = json.load(open(os.path.join(HERE, '..', 'radial-cone-class-h-exact-certificate.json')))
q_ = lambda s: fmpq(Fr(s).numerator, Fr(s).denominator)
# ------------------------------------------------------------------ the field Q(p)
F = fmpq_poly([-2250, 7625, -2255, 288]); X = fmpq_poly([0, 1])
red = lambda f: f % F
QS = fmpq_poly([fmpq(14457173, 354826000), fmpq(-141839, 106447800), fmpq(91932, 554415625)])
if BREAK == 'root': QS = QS + fmpq(1, 10 ** 15)
lo, hi = fmpq(0), fmpq(1)
for _ in range(330):
    m = (lo + hi) / 2
    if F(m) < 0: lo = m
    else: hi = m
P0 = arb(lo).union(arb(hi)); ball = lambda f: sum((arb(c) * P0 ** k for k, c in enumerate(f.coeffs())), arb(0))
disc = lambda a, b, c: b * b - 4 * a * c
check('288t^3-2255t^2+7625t-2250 is strictly increasing (discriminant of the derivative negative) and changes sign in (0,1)', disc(864, -4510, 7625) < 0 and F(fmpq(0)) < 0 < F(fmpq(1)), 'p = %s, q_s = %s' % (P0.str(18, radius=False), ball(QS).str(21, radius=False)))
check('no rational root, so Q(p) has degree 3', all(F(fmpq(a, b)) != 0 for a in range(1, 2251) if 2250 % a == 0 for b in range(1, 289) if 288 % b == 0))
# ------------------------------------------------------------------ 203 patterns
MARK = 'abcxyz'
def parts(l):
    if not l: yield []; return
    for p in parts(l[1:]):
        yield [l[0]] + p
        for i in range(len(p)): yield p[:i] + [l[0] + p[i]] + p[i + 1:]
key = lambda p: '|'.join(sorted(''.join(sorted(b)) for b in p))
PAT = sorted({key(p) for p in parts(list(MARK))}); IX = {p: i for i, p in enumerate(PAT)}; N = len(PAT)
norm = lambda s: key(s.split('|'))
co = np.arange(12) // 4; ID = np.eye(12, dtype=np.int64); SAME = (co[:, None] == co[None, :]).astype(np.int64); SD = SAME - ID; OT = 1 - SAME; KK = 2 * ID + OT
MASS, QP, LP, MP = [], [], [], []
for p in PAT:
    bl = p.split('|'); let = {c: 'ABCDEF'[i] for i, b in enumerate(bl) for c in b}
    ops, sub = [KK, KK, KK] + [np.ones(12, dtype=np.int64)] * len(bl), [let['a'] + let['x'], let['b'] + let['y'], let['c'] + let['z']] + ['ABCDEF'[i] for i in range(len(bl))]
    tot = lambda ex: int(np.einsum(','.join(sub + [t for _, t in ex]) + '->', *(ops + [m for m, _ in ex]), optimize='greedy'))
    pr = [let[u] + let[v] for u, v in ('ab', 'ac', 'bc')]; Z = tot([]); s0 = [tot([(ID, t)]) for t in pr]; s2 = [tot([(SD, t)]) for t in pr]
    MASS.append(Z); QP.append(Fr(tot([(SD, t) for t in pr]), Z)); LP.append([Fr(a, Z) - Fr(b, 3 * Z) for a, b in zip(s0, s2)]); MP.append([Fr(3 * (a + b), 2 * Z) - Fr(1, 2) for a, b in zip(s0, s2)])
check('203 patterns, all masses positive', N == 203 and min(MASS) > 0, '%.1f s' % (time.time() - T0))
# ------------------------------------------------------------------ symmetry: permutations of the terminals, hosts moved along
GR = [dict(zip(MARK, [g[0], g[1], g[2]] + [{'a': 'x', 'b': 'y', 'c': 'z'}[t] for t in g])) for g in itertools.permutations('abc')]
act = lambda g, p: norm(''.join(g.get(c, c) for c in p))
fac = [None] * N
for g, names in enumerate(J['factors']):
    for nm in names:
        if nm != 'rest':
            for h in GR: fac[IX[act(h, nm)]] = g
        else: rest = g
fac = [rest if f is None else f for f in fac]; check('factors: 10, 1 and 192 patterns', [fac.count(g) for g in range(3)] == [10, 1, 192])
# ------------------------------------------------------------------ inequalities as four vectors in the weights w
def join(p, R):
    b = [set(s) for s in p.split('|')]
    for r in R.split('|'):
        hit = [s for s in b if s & set(r)]; b = [s for s in b if not (s & set(r))] + [set().union(*hit)]
    return b
def form(kind, R, apart, ev):
    v = [[fmpq(0)] * N for _ in range(4)]
    for i, p in enumerate(PAT):
        b = join(p, R); con = lambda e: any(e[0] in s and e[1] in s for s in b)
        if apart and con(apart): continue
        e, f = con(ev[0]), con(ev[1]); v[0 if e and f else 1 if not e and not f else 2 if e else 3][i] = fmpq(12 ** len(b), MASS[i])
    return v if kind != 'neg' else [v[2], v[3], v[0], v[1]]                                    # B = v0 v1 - v2 v3 >= 0
def valid(q):
    R = q['wiring'].split('|'); E, F_ = q['events']; good = sorted(''.join(R)) == sorted(MARK)
    if q['kind'] == 'pos': return good and q['apart'] is None
    i, k = q['apart']; return good and q['kind'] == 'neg' and not any(i in b and k in b for b in R) and E[0] == i and F_[0] == k
check('28 inequalities, each literally of the form `pos` or `neg` of Lemma 12', sum(len(f['inequalities']) for f in J['forms']) == 28 and all(valid(q) for f in J['forms'] for q in f['inequalities']), str([len(f['inequalities']) for f in J['forms']]))
# ------------------------------------------------------------------ assemble: every multiplier is a decimal or an unknown
UNK = []; val = {}
def reg(g, kind, name, s):
    if s.startswith('~'): UNK.append((g, kind, name)); val[g, kind, name] = Fr(s[1:])
    else: val[g, kind, name] = Fr(s)
L = [[None] * N for _ in range(3)]; BE = [[[None] * N for _ in range(3)] for _ in range(3)]; GA = [[[None] * N for _ in range(3)] for _ in range(3)]
PAIR = {'ab': 0, 'ac': 1, 'bc': 2}
for g, f in enumerate(J['forms']):
    for nm, s in f['l'].items():
        reg(g, 'l', nm, s)
        for h in GR:
            i = IX[act(h, nm)]; assert L[g][i] in (None, (g, 'l', nm)); L[g][i] = (g, 'l', nm)
    for kd, tab, dst in (('b', f['beta_ab'], BE), ('c', f['gamma_ab'], GA)):
        for nm, s in tab.items():
            reg(g, kd, nm, s)
            for h in GR:
                t = PAIR[''.join(sorted(h['a'] + h['b']))]; i = IX[act(h, nm)]; assert dst[g][t][i] in (None, (g, kd, nm)); dst[g][t][i] = (g, kd, nm)
    for k, q in enumerate(f['inequalities']): reg(g, 'm', k, q['multiplier'])
assert all(x is not None for g in range(3) for x in L[g]) and all(x is not None for D in (BE, GA) for g in range(3) for t in range(3) for x in D[g][t])
FORMS = []
for g, f in enumerate(J['forms']):
    fl = []
    for k, q in enumerate(f['inequalities']):
        im = []
        for h in GR:
            v = form(q['kind'], act(h, q['wiring']), None if q['apart'] is None else ''.join(h[c] for c in q['apart']), [''.join(h[c] for c in e) for e in q['events']])
            if BREAK == 'ineq' and g == 2 and k == 8: v = [v[2], v[3], v[0], v[1]]
            im.append(v)
        fl.append(im)
    FORMS.append(fl)
check('60 unknown numbers', len(UNK) == 60, '%.1f s' % (time.time() - T0)); UI = {u: i for i, u in enumerate(UNK)}
lamD = [[q_(LP[i][t] - Fr(1, 25)) for t in range(3)] for i in range(N)]; muD = [[q_(MP[i][t] - Fr(1, 100)) for t in range(3)] for i in range(N)]; qP = [q_(x) for x in QP]
def Qentry(g, i, j):
    """coefficient of w_i w_j in Q_g as {multiplier: element of Q(p)}"""
    out = {}
    def add(k, c): out[k] = out.get(k, fmpq_poly([0])) + c
    for a, b in ((i, j), (j, i)) if i != j else ((i, i),):
        add(L[g][a], QS - qP[b])
        for t in range(3): add(BE[g][t][a], fmpq_poly([lamD[b][t]])); add(GA[g][t][a], fmpq_poly([muD[b][t]]))
        for k, im in enumerate(FORMS[g]): add((g, 'm', k), fmpq_poly([-sum((v[0][a] * v[1][b] - v[2][a] * v[3][b] for v in im), fmpq(0))]))
    return out
SUP = [norm(s) for s in ('a|b|c|x|y|z', 'a|b|c|xyz', 'abcxyz')] + sorted({act(h, s) for h in GR for s in ('a|bxz|c|y', 'axyz|b|c', 'abxyz|c')}); SI = sorted(IX[s] for s in SUP); check('12 support patterns', len(set(SI)) == 12)
QE = {(g, i, j): Qentry(g, i, j) for g in range(3) for i in SI for j in SI if i <= j}
qe = lambda g, i, j: QE[g, min(i, j), max(i, j)]
def cubic(i, j, k):
    out = {}
    for a, b, c in {(i, j, k), (j, i, k), (k, i, j)} if len({i, j, k}) == 3 else ({(i, i, i)} if i == j == k else ({(i, i, k), (k, i, i)} if i == j else {(i, k, k), (k, i, k)})):
        for key_, v in qe(fac[a], b, c).items(): out[key_] = out.get(key_, fmpq_poly([0])) + v
    return out
MON = list(itertools.combinations_with_replacement(SI, 3)); EQ = [cubic(*m) for m in MON]; check('364 monomials in the 12 support weights', len(MON) == 364)
# choose 60 independent equations modulo a prime with a root of F, then solve over Q(p) by multiplication matrices
pr = 1000003
def rootmod(q): return [t for t in range(q) if (288 * t * t * t - 2255 * t * t + 7625 * t - 2250) % q == 0] if q < 10 ** 5 else None
pr = next(q for q in range(10007, 60000) if all(q % d for d in range(2, int(q ** .5) + 1)) and rootmod(q)); rt = rootmod(pr)[0]
md = lambda f: sum(int(c.p) * pow(int(c.q), -1, pr) * pow(rt, k, pr) for k, c in enumerate(f.coeffs())) % pr
rows = []; ech = []
for n, e in enumerate(EQ):
    r = [0] * 60
    for k, c in e.items():
        if k in UI: r[UI[k]] = md(c)
    for piv, s in ech:
        if r[piv]: f_ = r[piv]; r = [(x - f_ * y) % pr for x, y in zip(r, s)]
    piv = next((i for i, x in enumerate(r) if x), None)
    if piv is not None: inv = pow(r[piv], -1, pr); ech.append((piv, [x * inv % pr for x in r])); rows.append(n)
check('the 364 equations have rank 60 in the 60 unknowns', len(rows) == 60)
def mulmat(f):                                                                                 # columns: f, f*p, f*p^2 reduced
    cols = [red(f * X ** k) for k in range(3)]; return [[(c.coeffs() + [fmpq(0)] * 3)[r] for c in cols] for r in range(3)]
A = [[fmpq(0)] * 180 for _ in range(180)]; b = [[fmpq(0)] for _ in range(180)]
for r, n in enumerate(rows):
    rhs = fmpq_poly([0])
    for k, c in EQ[n].items():
        if k in UI:
            mm = mulmat(c)
            for x in range(3):
                for y in range(3): A[3 * r + x][3 * UI[k] + y] = mm[x][y]
        else: rhs = rhs - c * q_(val[k])
    rc = red(rhs).coeffs() + [fmpq(0)] * 3
    for x in range(3): b[3 * r + x][0] = rc[x]
S = fmpq_mat(A).solve(fmpq_mat(b)); VAL = {k: fmpq_poly([q_(v)]) for k, v in val.items()}
for u, i in UI.items(): VAL[u] = fmpq_poly([S[3 * i, 0], S[3 * i + 1, 0], S[3 * i + 2, 0]])

if BREAK == 'mult': VAL[UNK[7]] = VAL[UNK[7]] * (1 + fmpq(1, 10 ** 12))
dev = max(abs(float(ball(VAL[u]).mid()) - float(val[u])) / abs(float(val[u])) for u in UNK); check('solution unique; agrees with the approximations in the file', dev < 1e-10, 'largest relative difference %.1e ; %.1f s' % (dev, time.time() - T0))
zero = [red(sum((c * VAL[k] for k, c in e.items()), fmpq_poly([0]))) == 0 for e in EQ]; check('all 364 coefficients on the support are exactly 0', all(zero), '%d are not' % zero.count(False))
# ------------------------------------------------------------------ all other monomials, balls
VB = {k: ball(f) for k, f in VAL.items()}
check('multipliers mu > 0', all(VB[k] > 0 for k in VB if k[1] == 'm')); check('l_g >= 0', all(VAL[k] == 0 or VB[k] > 0 for k in VB if k[1] == 'l')); check('l_g(P) > 0 for P in group g', all(VB[L[fac[i]][i]] > 0 for i in range(N)))
qsb = ball(QS); LOW = []
for g in range(3):
    left, right = [], []
    left.append([VB[L[g][i]] for i in range(N)]); right.append([qsb - arb(qP[i]) for i in range(N)])
    for t in range(3):
        left.append([VB[BE[g][t][i]] for i in range(N)]); right.append([arb(lamD[i][t]) for i in range(N)]); left.append([VB[GA[g][t][i]] for i in range(N)]); right.append([arb(muD[i][t]) for i in range(N)])
    for k, im in enumerate(FORMS[g]):
        for v in im:
            left.append([-VB[g, 'm', k] * arb(x) for x in v[0]]); right.append([arb(x) for x in v[1]]); left.append([VB[g, 'm', k] * arb(x) for x in v[2]]); right.append([arb(x) for x in v[3]])
    R = arb_mat(left).transpose() * arb_mat(right); low = np.zeros((N, N)); wid = 0.0
    for i in range(N):
        for j in range(i, N):
            x = R[i, j] + R[j, i] if i != j else R[i, i]; low[i, j] = low[j, i] = float(x.mid()); wid = max(wid, float(x.rad()))
    LOW.append(low); assert wid < 1e-60
print('       quadratic forms done, largest entry %.1f, %.1f s' % (max(abs(x).max() for x in LOW), time.time() - T0), flush=True)
fa = np.array(fac); isS = np.zeros(N, dtype=bool); isS[SI] = True; Qf = np.array(LOW)[fa]          # Qf[i] = matrix of the group of i
cnt = pos = 0; best = (1e9,); sup = 0; types = {}
for i in range(N):
    for j in range(i, N):
        ks = np.arange(j, N)
        if i == j: c = Qf[i][i, ks] + Qf[ks, i, i]; c[0] = Qf[i][i, i]
        else: c = Qf[i][j, ks] + Qf[j][i, ks] + Qf[ks, i, j]; c[0] = Qf[i][j, j] + Qf[j][i, j]
        s = isS[ks] & isS[i] & isS[j]; sup += int(s.sum()); assert (abs(c[s]) < 1e-8).all() or BREAK
        for tp, mask in (('w^3', (ks == i) & (i == j)), ('w^2 w', (ks != i) & (i == j) | (i != j) & (ks == j)), ('w w w', (i != j) & (ks != j))):
            cc = c[mask & ~s]
            if len(cc): types[tp] = min(types.get(tp, 1e9), float(cc.min()))
        c2 = c[~s]; cnt += len(c2); pos += int((c2 > 1e-7).sum())                                  # rounding of three doubles of size < 10^5 is far below 10^-7
        if len(c2) and c2.min() < best[0]: k = ks[~s][c2.argmin()]; best = (float(c2.min()), PAT[i], PAT[j], PAT[k])
check('all other coefficients are positive', cnt == pos and sup == 364 and cnt + sup == 1414910, '%d monomials, %d positive, smallest coefficient %.4e at %s' % (cnt, pos, best[0], ' * '.join(best[1:])))
print('       smallest by type: ' + ', '.join('%s %.4e' % (k, v) for k, v in types.items()) + ' ; in the units of the second program of the note (3, 1, 1/2 times these) %.4e' % min(3 * types['w^3'], types['w^2 w'], types['w w w'] / 2))
check('sizes make the threshold 1e-7 safe', max(abs(x).max() for x in LOW) < 1e6)
print('       %.1f s' % (time.time() - T0))
# ------------------------------------------------------------------ strictness
finer = lambda p, r: all(any(set(b) <= set(c) for c in r.split('|')) for b in p.split('|'))
SN = [PAT[i] for i in SI]; U, Sx = norm('a|b|c|x|y|z'), norm('a|b|c|xyz')
check('numbers of blocks on the support are 6,4,3,2,1, six only for U', sorted({len(s.split('|')) for s in SN}) == [1, 2, 3, 4, 6] and [s for s in SN if len(s.split('|')) == 6] == [U])
check('the tables are not reproduced by U (Lambda=0) nor by S (M=1/25)', LP[IX[U]] == [0, 0, 0] and LP[IX[Sx]] == [Fr(1, 25)] * 3 and MP[IX[Sx]] == [Fr(1, 25)] * 3)
above = lambda r: [s for s in SN if finer(r, s)]
check('above S: S, three B, three W, V; every Lambda >= 1/25; all three equal 1/25 only at S', len(above(Sx)) == 8 and all(min(LP[IX[s]]) >= Fr(1, 25) for s in above(Sx)) and [s for s in above(Sx) if LP[IX[s]] == [Fr(1, 25)] * 3] == [Sx])
other = [r for r in SN if r not in (U, Sx)]
check('R of type A, B, W, V: one pair has Lambda >= 1/5 at all support patterns coarser than R (or equal)', all(any(all(LP[IX[s]][t] >= Fr(1, 5) for s in above(r)) for t in range(3)) for r in other))
lit = [r for r in other if not any(all(LP[IX[s]][t] >= Fr(1, 5) for s in SN if not (finer(s, r) and s != r)) for t in range(3))]
print('       literal reading "not finer than R" (incomparable patterns included) fails for %d of the %d R: %s' % (len(lit), len(other), ' , '.join(lit)))
# ------------------------------------------------------------------ Theorem 2: where the constants come from, and how small they can be
# (1) gives  Lead (q - q_s) <= sum |B_ts| |Lambda_ts - 1/25| + sum |C_ts| |M_ts - 1/100|,  Lead = sum L_g l_g,  B = sum L_g beta_g,  C = sum L_g gamma_g.
# A constant c is admissible iff c Lead +- B is copositive.  Lower bound for c: one pattern alone.  Upper bound: diagonal dominance after scaling, in balls.
Lf = np.array([[float(VB[L[g][i]].mid()) for i in range(N)] for g in range(3)]); Bf = np.array([[float(VB[BE[g][0][i]].mid()) for i in range(N)] for g in range(3)]); Cf = np.array([[float(VB[GA[g][0][i]].mid()) for i in range(N)] for g in range(3)])
sym = lambda V: (V[fa] + V[fa].T) / 2
LL, BB, CC = sym(Lf), sym(Bf), sym(Cf)
def scaling(M):
    """a positive v with (diagonal and negative part of M) v > 0 in every row, by power iteration for the Perron vector; None if there is none"""
    d = np.diag(M).copy()
    if d.min() <= 0: return None
    t = np.maximum(-M, 0); np.fill_diagonal(t, 0); t = t / d[:, None]; v = np.ones(N)
    for _ in range(200): v = t @ v + 1e-3 * np.ones(N); v /= v.max()
    return v if (t @ v < v * (1 - 1e-6)).all() else None
def copositive_balls(c, T, sgn):
    v = scaling(float(c) * LL + sgn * T)
    if v is None: return False
    tab = BE if T is BB else GA; lv = [[VB[L[g][i]] for i in range(N)] for g in range(3)]; tv = [[VB[tab[g][0][i]] for i in range(N)] for g in range(3)]; vb = [arb(float(x)) for x in v]; c = arb(q_(c))
    for i in range(N):
        s = (c * lv[fac[i]][i] + sgn * tv[fac[i]][i]) * vb[i]
        for j in range(N):
            if j != i:
                e = (c * (lv[fac[i]][j] + lv[fac[j]][i]) + sgn * (tv[fac[i]][j] + tv[fac[j]][i])) / 2
                if not e >= 0: s -= abs(e) * vb[j]
        if not s > 0: return False
    return True
for nm, M, tab, given, better, claim in (('Lambda', BB, BE, Fr(500), Fr(391), 444.8), ('M', CC, GA, Fr(350), Fr(274), 314.5)):
    r, i = max((abs(M[i, i]) / LL[i, i], i) for i in range(N)); rb = abs(VB[tab[fac[i]][0][i]]) / VB[L[fac[i]][i]]
    check('%s: the constant %s of Theorem 2 is admissible (balls)' % (nm, given), copositive_balls(given, M, 1) and copositive_balls(given, M, -1))
    check('%s: already %s is admissible (balls); no constant below %s is, because of the pattern %s alone' % (nm, better, rb.str(8, radius=False), PAT[i]), copositive_balls(better, M, 1) and copositive_balls(better, M, -1) and rb < arb(q_(better)))
    print('       so "smallest value about %s" in 2.4 is not the smallest constant: it is %.1f' % (claim, r))
print('       %.1f s' % (time.time() - T0)); print('RESULT: ' + ('as stated' if OK else 'FAILED')); sys.exit(0 if OK else 1)
