#!/usr/bin/env python3
"""Exact check of the finite part of the bound  q < 813/20000 = 0.04065  for the class G.

Class G: edges between two hidden vertices are of same-ray type (x,y,y); edges at a near terminal are
arbitrary cone edges; one cone leaf arm on every near terminal.  The proof is in
radial-cone-four-switch-supremum.md, section 3.

The program uses integers and fractions only.  It checks
  1. the normalised kernels of the 20 kinds of chains and their product form,
  2. that the list of codes is closed under one more chain (every product is a convex combination of codes),
  3. eight linear inequalities, each at every reachable state and every vertex of the region of the leaf arms.
Options that must fail:  --break=qbar | fkg | removal | table | mult | code
Last line:  RESULT: as stated  /  RESULT: FAILED
"""
import itertools, sys, time
from fractions import Fraction as Fr

BREAK = next((a.split('=', 1)[1] for a in sys.argv[1:] if a.startswith('--break=')), None)
t0 = time.time(); ok_all = True


def check(name, ok, info=''):
    global ok_all
    ok_all &= bool(ok)
    print(('[ok]     ' if ok else '[FAILED] ') + name + (('   ' + info) if info else ''), flush=True)


# ---------------------------------------------------------------- rays, relations, functions of three rays
RAY = [(c, l) for c in range(3) for l in range(4)]
rel = lambda a, b: 0 if a == b else (1 if RAY[a][0] != RAY[b][0] else 2)       # same ray, other coset, same coset
CL = {}
for b in range(12):
    for c in range(12):
        CL.setdefault((rel(0, b), rel(0, c), rel(b, c)), []).append((0, b, c))
CN = sorted(CL); NC = len(CN); REP = [CL[r][0] for r in CN]; COUNT = [12 * len(CL[r]) for r in CN]
IDX = {}
for i, r in enumerate(CN):
    IDX[r] = i
EQ = IDX[(0, 0, 0)]
PAIRS = ((0, 1), (0, 2), (1, 2)); K = (2, 1, 0); I = (1, 0, 0)
DELTA = Fr(5, 100000)                                                            # q-bar = 407/10000 - DELTA
if BREAK == 'qbar': DELTA = Fr(9, 100000)
LT, MT = Fr(1, 25), Fr(1, 100)
if BREAK == 'table': MT = Fr(1, 80)
lam = [[Fr(1), Fr(0), Fr(-1, 3)][r[p]] for p in range(3) for r in CN]; lam = [lam[NC * p:NC * (p + 1)] for p in range(3)]
mu = [[Fr(1), Fr(-1, 2), Fr(1)][r[p]] for p in range(3) for r in CN]; mu = [mu[NC * p:NC * (p + 1)] for p in range(3)]
read = [Fr(int(r == (2, 2, 2))) for r in CN]
cost = [Fr(1, 24) - Fr(17, 200) * sum(lam[p][i] for p in range(3)) / 3 + Fr(73, 300) * sum(mu[p][i] for p in range(3)) / 3 - read[i] for i in range(NC)]
FUN = [[cost[i] - DELTA for i in range(NC)]] + [[x - LT for x in lam[p]] for p in range(3)] + [[x - MT for x in mu[p]] for p in range(3)]
check('the function c takes the six values of the archived table', sorted(set(cost)) == sorted({Fr(1, 5), Fr(1, 75), Fr(62, 225), Fr(-103, 150), Fr(23, 450), Fr(-2, 25)}))

# ---------------------------------------------------------------- kinds of chains; normalised laws (value 1 at equal rays)
KIND = [v for v in itertools.product(range(3), repeat=3) if sum(x > 0 for x in v) >= 2]
arm = {0: (1, 1, 1), 1: K, 2: I}


def direct(v):
    w = []
    for r in REP:
        w.append(sum(arm[v[0]][rel(s, r[0])] * arm[v[1]][rel(s, r[1])] * arm[v[2]][rel(s, r[2])] for s in range(12)))
    return [Fr(x, w[EQ]) for x in w]


mul = lambda *fs: [__import__('math').prod(x) for x in zip(*fs)]
pair = lambda p, vals: [Fr(vals[r[p]]) for r in CN]
PC = {'1': (1, 1, 1), 'Q': (1, Fr(2, 3), Fr(2, 3)), 'QQ': (1, Fr(4, 9), Fr(4, 9)), 'K': (1, Fr(1, 2), 0), 'KK': (1, Fr(1, 4), 0), 'I': (1, 0, 0)}
F1 = direct((1, 1, 1)); F2 = mul(F1, F1)
Vf = [Fr(int(i == EQ)) for i in range(NC)]
two = [Fr(int(0 in r and 1 in r)) for r in CN]                                   # two terminals on one ray, the third in another coset
cos = [Fr(int(1 not in r)) for r in CN]                                           # all three in one coset
Rf = [Fr(1, 20) * c + Fr(5, 32) * t + Fr(19, 20) * v for c, t, v in zip(cos, two, Vf)]
Lf = [Fr(5, 128) * t + v for t, v in zip(two, Vf)]
FC = {0: [Fr(1)] * NC, 1: F1, 2: F2, 'R': Rf, 'L': Lf, 'V': Vf}


def factors(v):
    """number of factors F1, and per pair the numbers of factors Q, K, I in the normalised kernel of kind v"""
    T = [t for t in range(3) if v[t]]; big = [t for t in T if v[t] == 2]
    n = {'Q': [0] * 3, 'K': [0] * 3, 'I': [0] * 3}; ed = lambda x, y: PAIRS.index((min(x, y), max(x, y)))
    if len(T) == 3 and not big: return 1, n
    if len(T) == 2: n['QKI'[len(big)]][ed(*T)] = 1; return 0, n
    if len(big) == 1:
        for u in T:
            if u != big[0]: n['K'][ed(u, big[0])] = 1
    else:
        for x, y in itertools.combinations(big, 2): n['I'][ed(x, y)] = 1
        for u in T:
            if v[u] == 1: n['K'][ed(u, big[0])] = 1
    return 0, n


def from_factors(f, n):
    return mul(*([F1] * f + [FC[0]] + [pair(p, PC[z]) for z in 'QKI' for p in range(3) for _ in range(n[z][p])]))


check('kernels of the 20 kinds have the stated product form', len(KIND) == 20 and all(direct(v) == from_factors(*factors(v)) for v in KIND))


def share(x, codes_, law):
    """weights of x as a convex combination of the (one or two) listed laws, or None"""
    A, B = law(codes_[0]), law(codes_[-1]); th = Fr(1)
    for a, b, c in zip(A, B, x):
        if a != b: th = (c - b) / (a - b); break
    if not 0 <= th <= 1 or any(c != th * a + (1 - th) * b for a, b, c in zip(A, B, x)): return None
    return {codes_[0]: th} if len(codes_) == 1 else {codes_[0]: th, codes_[1]: 1 - th}


# products of two pair functions, and one more factor F1: at most two codes whose convex hull contains the product
ORD = ['1', 'Q', 'QQ', 'K', 'KK', 'I']
PM = {('1', c): [c] for c in ORD}
PM.update({('Q', 'Q'): ['QQ'], ('Q', 'QQ'): ['QQ', 'I'], ('QQ', 'QQ'): ['QQ', 'I'], ('Q', 'K'): ['K', 'I'], ('QQ', 'K'): ['K', 'I'], ('Q', 'KK'): ['KK', 'I'],
           ('QQ', 'KK'): ['KK', 'I'], ('K', 'K'): ['KK'], ('K', 'KK'): ['KK', 'I'], ('KK', 'KK'): ['KK', 'I']})
PM.update({(c, 'I'): ['I'] for c in ORD}); PM.update({(b, a): v for (a, b), v in list(PM.items())})
FMUL = {0: [1], 1: [2], 2: [2, 'R'], 'R': ['R', 'L'], 'L': ['L', 'V'], 'V': ['V']}
if BREAK == 'code': FMUL[2] = [2]
PW = {(x, y): share([Fr(a) * b for a, b in zip(PC[x], PC[y])], v, lambda c: [Fr(z) for z in PC[c]]) for (x, y), v in PM.items()}
FW = {f: share(mul(FC[f], F1), v, lambda c: FC[c]) for f, v in FMUL.items()}
check('products of two factors are convex combinations of at most two listed factors', None not in PW.values() and None not in FW.values())
PW = {k: v or {PM[k][0]: Fr(1)} for k, v in PW.items()}; FW = {k: v or {FMUL[k][0]: Fr(1)} for k, v in FW.items()}


def add(D, k, w):
    if w: D[k] = D.get(k, Fr(0)) + w


def canon(f, p):
    """two terminals on one ray: the other two pairs carry one function; two identities: all three on one ray"""
    n = [i for i in range(3) if p[i] == 'I']; ONE = ('V', ('I', 'I', 'I'))
    if f == 'V' or len(n) >= 2: return {ONE: Fr(1)}
    if len(n) == 1:
        o = [i for i in range(3) if i != n[0]]; out = {}
        for c, w in PW[p[o[0]], p[o[1]]].items():
            if c == 'I': add(out, ONE, w); continue
            q = ['I'] * 3; q[o[0]] = '1'; q[o[1]] = c; add(out, (f, tuple(q)), w)
        return out
    return {(f, tuple(p)): Fr(1)}


def times(code, v):
    """code times the normalised kernel of kind v, as {code: weight}"""
    f, n = factors(v); F0, P0 = code; fs = FW[F0] if f else {F0: Fr(1)}; ps = []; out = {}
    for p in range(3):
        c = {P0[p]: Fr(1)}
        for z in 'QKI':
            for _ in range(n[z][p]):
                d = {}
                for x, w in c.items():
                    for y, u in PW[x, z].items(): add(d, y, w * u)
                c = d
        ps.append(c)
    for a, w in fs.items():
        for b in itertools.product(*[c.items() for c in ps]):
            for d, u in canon(a, [x for x, _ in b]).items(): add(out, d, w * u * b[0][1] * b[1][1] * b[2][1])
    return out


def flags(v):
    """star arm t (type 2 at t, the other two groups touched); K-link on a pair; number of chains with an arm of type 2"""
    star = tuple(int(v[t] == 2 and min(v) >= 1) for t in range(3)); link = [0, 0, 0]; T = [t for t in range(3) if v[t]]
    if len(T) == 2 and sorted(v[t] for t in T) == [1, 2]: link[PAIRS.index(tuple(T))] = 1
    return star, tuple(link), int(max(v) == 2)


KF = [flags(v) for v in KIND]
join = lambda f, g: (tuple(map(max, f[0], g[0])), tuple(map(max, f[1], g[1])), min(2, f[2] + g[2]))
start = (((0, 0, 0), (0, 0, 0), 0), (0, ('1', '1', '1'))); states = {start}; todo = [start]; memo = {}
while todo:
    new = []
    for f, c in todo:
        for j, v in enumerate(KIND):
            if (c, j) not in memo: memo[c, j] = times(c, v)
            g = join(f, KF[j])
            for d in memo[c, j]:
                if (g, d) not in states: states.add((g, d)); new.append((g, d))
    todo = new
codes = sorted({c for f, c in states}, key=str)
LAW = {c: mul(FC[c[0]], *[pair(p, PC[c[1][p]]) for p in range(3)]) for c in codes}
BYCODE = {c: [] for c in codes}
for f, c in states: BYCODE[c].append(f)
check('list of states closed under one more chain', len(states) > 100, '%d states, %d laws, %d flag vectors' % (len(states), len(codes), len({f for f, c in states})))
KER = [direct(v) for v in KIND]; good = True
for (c, j), D in memo.items():
    good &= sum(D.values()) == 1 and min(D.values()) > 0 and mul(LAW[c], KER[j]) == [sum(w * LAW[d][i] for d, w in D.items()) for i in range(NC)]
check('every law times every kernel equals its convex combination of listed laws', good and len(memo) == len(codes) * len(KIND), '%d products' % len(memo))

# ---------------------------------------------------------------- leaf arms: I, J/12, K/10 act on one variable
BM = {'I': [[Fr(int(a == b)) for b in range(12)] for a in range(12)], 'J': [[Fr(1, 12)] * 12 for a in range(12)], 'K': [[Fr(K[rel(a, b)], 10) for b in range(12)] for a in range(12)]}


def slot(kind, t):
    """matrix on the 12 classes: average a class function over the ray of terminal t"""
    M = [[Fr(0)] * NC for _ in range(NC)]
    for i, r in enumerate(REP):
        for x in range(12):
            q = list(r); q[t] = x; M[i][IDX[(rel(q[0], q[1]), rel(q[0], q[2]), rel(q[1], q[2]))]] += BM[kind][r[t]][x]
    return M


SL = {(k, t): slot(k, t) for k in 'IJK' for t in range(3)}
app = lambda M, f: [sum(a * b for a, b in zip(row, f)) for row in M]
PULL = {}
for pi in itertools.product('IJK', repeat=3):
    out = []
    for f in FUN:
        for t in range(3): f = app(SL[pi[t], t], f)
        out.append(f)
    PULL[pi] = out
check('eigenvalues of the arms on the two pair functions', app(SL['K', 0], lam[0]) == [x / 5 for x in lam[0]] and app(SL['K', 0], mu[0]) == [-x / 5 for x in mu[0]] and app(SL['J', 0], lam[0]) == [0] * NC)
# integrals over the three rays:  (e, L_ab, L_ac, L_bc, M_ab, M_ac, M_bc)  for every code and every arm type
INT = {(c, pi): [sum(n * v * g for n, v, g in zip(COUNT, LAW[c], f)) for f in PULL[pi]] for c in codes for pi in PULL}


def segment(lo, hi):
    """vertices of the set of arms with 1-i in [lo,hi]"""
    out = []
    for e in dict.fromkeys([Fr(lo), Fr(hi)]):
        out += [{'I': Fr(1)}] if e == 0 else [{'I': 1 - e, 'J': e}, {'I': 1 - e, 'K': e}]
    return out


# ---------------------------------------------------------------- the eight steps
D = lambda s: Fr(s)
ETA = D('0.06'); L1, X1, L2, X2 = D('0.49'), D('0.083'), D('0.315'), D('0.1053')
STEP = [
    # region (1-i_a, 1-i_b, 1-i_c);  multipliers: e | L_ab, L_ac=L_bc | M_ab, M_ac=M_bc
    dict(name='arms: 1-i_c in [0.95,1], the others in [0,1], is impossible', reg=((0, 1), (0, 1), ('0.95', 1)), e=1, T=('0.040702', '-0.033509', '-0.051813', '0.065380')),
    dict(name='arms: 1-i_c in [0.8,0.95], the others in [0,0.95], is impossible', reg=((0, '0.95'), (0, '0.95'), ('0.8', '0.95')), e=1, T=('-0.041023', '0.017221', '-0.013683', '0.017355')),
    dict(name='arms: 1-i_c in [0.06,0.8], the others in [0,0.8], is impossible', reg=((0, '0.8'), (0, '0.8'), ('0.06', '0.8')), e=1, T=('0.056938', '-0.027654', '0.038861', '-0.025921')),
    dict(name='P(L) <= 0.49', kind='L', const=L1, e='0.288775', T=('0.004005', '0.004005', '-0.007078', '-0.007078')),
    dict(name='P(A_c) >= 0.083', kind='A', const=-X1, e='0.262353', T=('0.004627', '-0.003599', '-0.004252', '0.004198'), l=L1, rem=('0', '0.980392')),
    dict(name='P(L) <= 0.315', kind='L', const=L2, e='0.625654', T=('0.002330', '0.002330', '-0.004305', '-0.004305'), l=L1, rem=('1.147189', '1.147189'), x=X1, fkg=('0.111522', '0.111522')),
    dict(name='P(A_c) >= 0.1053', kind='A', const=-X2, e='0.151681', T=('0.004738', '-0.003846', '-0.003010', '0.003978'), l=L2, rem=('0', '0.733832'), x=X1, fkg=('0.032224', '1.055')),
    dict(name='contradiction', const=Fr(0), e=1, T=('-0.000558', '-0.000558', '0.000559', '0.000559'), l=L2, rem=('0.622466', '0.622466'), x=X2, fkg=('0.637099', '0.637099')),
]
if BREAK == 'mult': STEP[-1]['fkg'] = ('0.537099', '0.637099')


def flagpart(s, f):
    star, link, n = f; v = s.get('const', Fr(0))
    if s.get('kind') == 'L': v -= int(n > 0)
    if s.get('kind') == 'A': v += star[2]
    if 'l' in s and BREAK != 'removal':
        for p in range(3):
            if link[p]: v += D(s['rem'][0 if p == 0 else 1]) * ((1 - s['l']) if n > 1 else -s['l'])
    if 'x' in s and BREAK != 'fkg':
        for t in range(3):
            b = star[(t + 1) % 3] or star[(t + 2) % 3]
            if b: v -= D(s['fkg'][1 if t == 2 else 0]) * (star[t] - s['x'])
    return v


eps = None
for s in STEP:
    reg = s.get('reg', ((0, ETA),) * 3); T = [D(x) for x in s['T']]; co = [D(s['e']), T[0], T[1], T[1], T[2], T[3], T[3]]
    fmin = {c: min(flagpart(s, f) for f in BYCODE[c]) for c in codes}; low = None; nv = 0
    val = {(c, pi): sum(a * b for a, b in zip(co, INT[c, pi])) for c in codes for pi in PULL}
    for arms_ in itertools.product(*[segment(*r) for r in reg]):
        nv += 1; w = [(pi, arms_[0][pi[0]] * arms_[1][pi[1]] * arms_[2][pi[2]]) for pi in PULL if all(pi[t] in arms_[t] for t in range(3))]
        for c in codes:
            v = sum(z * val[c, pi] for pi, z in w) + fmin[c]
            if low is None or v < low: low = v
    tot = 1728 * (abs(T[0]) + 2 * abs(T[1]) + abs(T[2]) + 2 * abs(T[3]) + D(s['e']) * (Fr(17, 200) + Fr(73, 300))); eps = low / tot if eps is None else min(eps, low / tot)
    check(s['name'], low > 0, '%d arm vertices, smallest value %.3e' % (nv, float(low)))
check('stable when the six table entries are off by at most 10^-7 each', eps >= Fr(1, 10 ** 7), 'admissible error %.2e' % float(eps))
print('q-bar = %s = %.5f     %.0f s' % (Fr(407, 10000) - DELTA, float(Fr(407, 10000) - DELTA), time.time() - t0))
print('RESULT: ' + ('as stated' if ok_all else 'FAILED')); sys.exit(0 if ok_all else 1)
