#!/usr/bin/env python3
"""Second reader, part 4: the finite part of Theorem 3 (class G, q < 0.04065), recomputed from the text of the note (3.2 - 3.5).

Different reduction to finitely many cases than the note's list of 701 laws.  For any multiset of chains the normalised law of the near terminals is
        F^f * g_ab * g_ac * g_bc,      g_p = (1,u,u) or (1,u,0)    on (same ray, other coset, same coset other ray),
F = (1; 5/8; 1/2,1/2; 3/8,3/8) on the classes.  Every inequality is affine in each u separately, so an interval of u is decided by its end points; and it is
c0 + c1 (5/8)^f + c2 (1/2)^f + c3 (3/8)^f as a function of f, so f <= 60 and an explicit tail bound decide all f.
States: star flags, link flags, min(n,2), min(f,3), and for each pair the number q of factors Q=(1,2/3,2/3) and k of factors K=(1,1/2,0), cut off:
        no K:  u=1, 2/3, [0,4/9] for q=0,1,>=2      k=1: u=1/2, 1/3, [0,2/9]      k=2: u=1/4, 1/6, [0,1/9]      k>=3: [0,1/8]      I present: u=0.
(A first version with the single class [0,1/3] for all products containing K was too coarse: it allows u=1/3 where two factors K force u<=1/4, and then
rows 5-8 come out negative.  --break=coarse reproduces that; it is a control, not a statement about graphs.)
The reachable states are generated from the 20 kinds of chains until nothing new appears.  All arithmetic is exact (integers).
The numbers of the eight rows are typed in from the table of the note, not taken from the program of the note.
Controls that must fail: --break=coarse, --break=x (0.1053 replaced by 0.09 in the last row), --break=l (0.315 -> 0.36), --break=row1 (sign of one table multiplier)
Last line: RESULT: as stated / RESULT: FAILED
"""
import itertools, sys, time
from fractions import Fraction as Fr
from math import lcm
import numpy as np
BREAK = next((a.split('=', 1)[1] for a in sys.argv[1:] if a.startswith('--break=')), None)
OK = True; T0 = time.time()
def check(name, cond, info=''):
    global OK; OK = OK and bool(cond); print(('[ok]   ' if cond else '[FAIL] ') + name + ('   ' + info if info else ''), flush=True)

coset = np.arange(12) // 4
REL = np.where(np.eye(12, dtype=int) == 1, 0, np.where(coset[:, None] != coset[None, :], 1, 2))
# ------------------------------------------------------------------ classes of triples of rays (r_a = 0)
CLS = {}
for s in range(12):
    for t in range(12): CLS.setdefault((int(REL[0, s]), int(REL[0, t]), int(REL[s, t])), []).append((s, t))
NAMES = sorted(CLS); NC = len(NAMES); REP = [CLS[c][0] for c in NAMES]; CNT = [12 * len(CLS[c]) for c in NAMES]
check('12 classes, 1728 triples', NC == 12 and sum(CNT) == 1728)
# ------------------------------------------------------------------ normalised kernels of the 20 kinds from sums over the centre
arm = {0: (1, 1, 1), 1: (2, 1, 0), 2: (1, 0, 0)}
def kern(v):
    w = [sum(arm[v[0]][REL[0, x]] * arm[v[1]][REL[s, x]] * arm[v[2]][REL[t, x]] for x in range(12)) for s, t in REP]
    e = w[NAMES.index((0, 0, 0))]; return [Fr(int(a), int(e)) for a in w]
KINDS = [v for v in itertools.product(range(3), repeat=3) if sum(a > 0 for a in v) >= 2]
PAIRS = [(0, 1), (0, 2), (1, 2)]
FF = kern((1, 1, 1))
def content(v):
    """number of F, and for each pair the numbers of (Q, K, I) factors, read off the table in 3.3"""
    T = [t for t in range(3) if v[t]]; tight = [t for t in T if v[t] == 2]; f = 0; c = {p: [0, 0, 0] for p in PAIRS}; e = lambda a, b: (min(a, b), max(a, b))
    if len(T) == 2: c[e(*T)][len(tight)] += 1
    elif not tight: f = 1
    elif len(tight) == 1:
        for u in T:
            if u != tight[0]: c[e(u, tight[0])][1] += 1
    elif len(tight) == 2: c[e(*tight)][2] += 1; u = next(u for u in T if v[u] == 1); c[e(u, tight[0])][1] += 1
    else: c[(0, 1)][2] += 1; c[(0, 2)][2] += 1
    return f, c
Q3, K3, I3 = (Fr(1), Fr(2, 3), Fr(2, 3)), (Fr(1), Fr(1, 2), Fr(0)), (Fr(1), Fr(0), Fr(0))
good = True
for v in KINDS:
    f, c = content(v); w = [FF[i] ** f for i in range(NC)]
    for k, p in enumerate(PAIRS):
        for n, g in zip(c[p], (Q3, K3, I3)):
            for _ in range(n): w = [x * g[NAMES[i][k]] for i, x in enumerate(w)]
    good &= w == kern(v)
check('table of 3.3: the 20 normalised kernels', len(KINDS) == 20 and good)
check('values of F/16', [str(x) for x in FF] == ['1', '5/8', '1/2', '5/8', '3/8', '3/8', '1/2', '3/8', '1/2', '5/8', '3/8', '1/2'] or sorted(set(FF)) == [Fr(3, 8), Fr(1, 2), Fr(5, 8), Fr(1)], str(dict(zip(NAMES, map(str, FF)))))
# ------------------------------------------------------------------ reachable states
def mulp(s, q, k, i):
    if s == 'I' or i: return 'I'
    k2 = min(3, s[0] + k); return (k2, 0 if k2 == 3 else min(2, s[1] + q))
def flag(v):
    full = min(v) > 0; star = tuple(int(full and v[t] == 2) for t in range(3)); T = [t for t in range(3) if v[t]]
    link = tuple(int(len(T) == 2 and tuple(T) == p and sorted((v[T[0]], v[T[1]])) == [1, 2]) for p in PAIRS); return star, link, int(2 in v)
INFO = [(content(v), flag(v)) for v in KINDS]
start = ((0, 0, 0), (0, 0, 0), 0, 0, ((0, 0), (0, 0), (0, 0))); STATES = {start}; todo = [start]
while todo:
    st = todo.pop(); star, link, n, f, g = st
    for (df, c), (s2, l2, n2) in INFO:
        new = (tuple(map(max, star, s2)), tuple(map(max, link, l2)), min(2, n + n2), min(3, f + df), tuple(mulp(g[k], *c[p]) for k, p in enumerate(PAIRS)))
        if new not in STATES: STATES.add(new); todo.append(new)
FLAGS = sorted({s[:3] for s in STATES}); print('       %d states, %d flag vectors, %.0f s' % (len(STATES), len(FLAGS), time.time() - T0))
# ------------------------------------------------------------------ functions of the leaves, pulled back through the leaf arms, all rays summed, integers
lam = {0: Fr(1), 1: Fr(0), 2: Fr(-1, 3)}; mu = {0: Fr(1), 1: Fr(-1, 2), 2: Fr(1)}
A, B, C = np.ix_(range(12), range(12), range(12)); R = [REL[A, B] + 0 * C, REL[A, C] + 0 * B, REL[B, C] + 0 * A]
def tensor(vals, r): return sum(np.where(r == k, 1, 0) * x for k, x in vals.items())
DEN = 180000
LAMT = [tensor({k: int(DEN * (x - Fr(1, 25))) for k, x in lam.items()}, r) for r in R]; MUT = [tensor({k: int(DEN * (x - Fr(1, 100))) for k, x in mu.items()}, r) for r in R]
E = np.zeros((12, 12, 12), dtype=np.int64)
for r1, r2, r3 in itertools.product(range(3), repeat=3):
    val = Fr(1, 24) - Fr(1, 20000) - Fr(17, 200) * (lam[r1] + lam[r2] + lam[r3]) / 3 + Fr(73, 300) * (mu[r1] + mu[r2] + mu[r3]) / 3 - int(r1 == r2 == r3 == 2)
    x = val * DEN; assert x.denominator == 1; E += np.where((R[0] == r1) & (R[1] == r2) & (R[2] == r3), int(x), 0)
FUN = [E] + LAMT + MUT                                                              # e, L_ab, L_ac, L_bc, M_ab, M_ac, M_bc   (times 180000)
ARM = {'I': 60 * np.eye(12, dtype=np.int64), 'J': 5 * np.ones((12, 12), dtype=np.int64), 'K': 6 * np.array([[(2, 1, 0)[REL[a, b]] for b in range(12)] for a in range(12)], dtype=np.int64)}
assert all((m.sum(1) == 60).all() for m in ARM.values())
PULL = {}
for pi in itertools.product('IJK', repeat=3):
    out = []
    for f in FUN:
        x = np.einsum('ax,xyz->ayz', ARM[pi[0]], f); x = np.einsum('by,ayz->abz', ARM[pi[1]], x); x = np.einsum('cz,abz->abc', ARM[pi[2]], x)
        out.append([int(x[0, s, t]) for s, t in REP])
        assert all(int(x[a, b, c]) == out[-1][NAMES.index((int(REL[a, b]), int(REL[a, c]), int(REL[b, c])))] for a, b, c in ((3, 7, 2), (5, 5, 1), (11, 4, 4), (8, 9, 10)))
    PULL[pi] = out
SCALE = DEN * 60 ** 3
# ------------------------------------------------------------------ the eight rows, typed from the table
S = Fr
def arms(lo, hi):
    out = []
    for e in {S(lo), S(hi)}: out += [{'I': S(1)}] if e == 0 else [{'I': 1 - e, 'J': e}, {'I': 1 - e, 'K': e}]
    return out
small = ('0', '0.06')
ROWS = [  # region a, b, c ; coefficient of <e> ; T[beta,beta';gamma,gamma'] ; constant ; event ; (coefficients of h_ab, h_ac=h_bc ; l) ; (coefficients of j_a=j_b, j_c ; x)
    dict(reg=[('0', '1'), ('0', '1'), ('0.95', '1')], e='1', T='0.040702 -0.033509 -0.051813 0.06538'),
    dict(reg=[('0', '0.95'), ('0', '0.95'), ('0.8', '0.95')], e='1', T='-0.041023 0.017221 -0.013683 0.017355'),
    dict(reg=[('0', '0.8'), ('0', '0.8'), ('0.06', '0.8')], e='1', T='0.056938 -0.027654 0.038861 -0.025921'),
    dict(reg=[small] * 3, e='0.288775', T='0.004005 0.004005 -0.007078 -0.007078', const='0.49', ev='-L'),
    dict(reg=[small] * 3, e='0.262353', T='0.004627 -0.003599 -0.004252 0.004198', const='-0.083', ev='+A', h=('0', '0.980392', '0.49')),
    dict(reg=[small] * 3, e='0.625654', T='0.00233 0.00233 -0.004305 -0.004305', const='0.315', ev='-L', h=('1.147189', '1.147189', '0.49'), j=('0.111522', '0.111522', '0.083')),
    dict(reg=[small] * 3, e='0.151681', T='0.004738 -0.003846 -0.00301 0.003978', const='-0.1053', ev='+A', h=('0', '0.733832', '0.315'), j=('0.032224', '1.055', '0.083')),
    dict(reg=[small] * 3, e='1', T='-0.000558 -0.000558 0.000559 0.000559', h=('0.622466', '0.622466', '0.315'), j=('0.637099', '0.637099', '0.1053'))]
NOTE = [Fr(25, 10 ** 4), Fr(50, 10 ** 4), Fr(25, 10 ** 3), Fr(14, 10 ** 4), Fr(34, 10 ** 5), Fr(87, 10 ** 5), Fr(23, 10 ** 5), Fr(19, 10 ** 5)]
if BREAK == 'x': ROWS[7]['j'] = ('0.637099', '0.637099', '0.09')
if BREAK == 'l': ROWS[7]['h'] = ('0.622466', '0.622466', '0.36')
if BREAK == 'row1': ROWS[0]['T'] = '0.040702 0.033509 -0.051813 0.06538'
def flagpart(row, fl):
    star, link, n = fl; v = S(row.get('const', '0'))
    if row.get('ev') == '-L': v -= int(n >= 1)
    if row.get('ev') == '+A': v += star[2]
    if 'h' in row:
        l = S(row['h'][2])
        for k in range(3):
            if link[k]: v += S(row['h'][0 if k == 0 else 1]) * ((1 - l) if n >= 2 else (-l))              # link implies n >= 1
    if 'j' in row:
        x = S(row['j'][2])
        for t in range(3):
            others = max(star[s] for s in range(3) if s != t)
            if others: v -= S(row['j'][1 if t == 2 else 0]) * (star[t] - x)
    return v

# ------------------------------------------------------------------ the list of 3.3 rebuilt from the text: 701 functions, 2931 states, 14020 products
ID3 = {'1': (Fr(1),) * 3, 'Q': (Fr(1), Fr(2, 3), Fr(2, 3)), 'Q2': (Fr(1), Fr(4, 9), Fr(4, 9)), 'K': (Fr(1), Fr(1, 2), Fr(0)), 'K2': (Fr(1), Fr(1, 4), Fr(0)), 'I': (Fr(1), Fr(0), Fr(0))}
two = lambda a, b, c, d: ((Fr(a), b), (Fr(c), d))
PT = {('Q', 'Q'): ((Fr(1), 'Q2'),), ('Q', 'Q2'): two('2/3', 'Q2', '1/3', 'I'), ('Q2', 'Q2'): two('4/9', 'Q2', '5/9', 'I'), ('Q', 'K'): two('2/3', 'K', '1/3', 'I'), ('Q2', 'K'): two('4/9', 'K', '5/9', 'I'), ('K', 'K'): ((Fr(1), 'K2'),),
      ('Q', 'K2'): two('2/3', 'K2', '1/3', 'I'), ('Q2', 'K2'): two('4/9', 'K2', '5/9', 'I'), ('K', 'K2'): two('1/2', 'K2', '1/2', 'I'), ('K2', 'K2'): two('1/4', 'K2', '3/4', 'I')}
def pmul(a, b):
    if a == '1' or b == '1': return ((Fr(1), b if a == '1' else a),)
    if 'I' in (a, b): return ((Fr(1), 'I'),)
    return PT.get((a, b)) or PT[b, a]
allsame = [n == (0, 0, 0) for n in NAMES]; coset3 = [1 not in n for n in NAMES]; Dcl = [sorted(n) == [0, 1, 1] for n in NAMES]
FPART = {'1': [Fr(1)] * NC, 'F': list(FF), 'F2': [x * x for x in FF], 'R': [Fr(1, 20) * c + Fr(5, 32) * d + Fr(19, 20) * v for c, d, v in zip(coset3, Dcl, allsame)], 'N': [Fr(5, 128) * d + v for d, v in zip(Dcl, allsame)], 'V': [Fr(v) for v in allsame]}
FT = {'1': ((Fr(1), 'F'),), 'F': ((Fr(1), 'F2'),), 'F2': two('3/8', 'F2', '5/8', 'R'), 'R': two('1/2', 'R', '1/2', 'N'), 'N': two('5/8', 'N', '3/8', 'V')}
def norm_fn(fp, t):
    """a function (part of F, three pair types) in the reduced form: list of (coefficient, function)"""
    if fp == 'V' or t.count('I') >= 2: return [(Fr(1), 'V')]
    if 'I' not in t: return [(Fr(1), (fp, t))]
    p = t.index('I'); a, b = [t[k] for k in range(3) if k != p]; return [(c, 'V' if g == 'I' else (fp, 'I%d' % p, g)) for c, g in pmul(a, b)]
def vec(fn):
    if fn == 'V': return FPART['V']
    if fn[1] in ('I0', 'I1', 'I2'):
        p = int(fn[1][1]); o = next(k for k in range(3) if k != p); return [FPART[fn[0]][i] * (NAMES[i][p] == 0) * ID3[fn[2]][NAMES[i][o]] for i in range(NC)]
    out = list(FPART[fn[0]])
    for k in range(3): out = [x * ID3[fn[1][k]][NAMES[i][k]] for i, x in enumerate(out)]
    return out
def times(fn, v):
    if fn == 'V': return {'V': Fr(1)}
    f, c = content(v); parts = [(Fr(1), fn[0])]
    if f: parts = list(FT[fn[0]])
    if fn[1] in ('I0', 'I1', 'I2'): p = int(fn[1][1]); t = tuple('I' if k == p else fn[2] if k == min(set(range(3)) - {p}) else '1' for k in range(3))
    else: t = fn[1]
    lst = [(Fr(1), t)]
    for k, pr in enumerate(PAIRS):
        for n, g in zip(c[pr], 'QKI'):
            for _ in range(n): lst = [(x * y, u[:k] + (h,) + u[k + 1:]) for x, u in lst for y, h in pmul(u[k], g)]
    out = {}
    for x, fp in parts:
        for y, u in lst:
            for z, g in norm_fn(fp, u): out[g] = out.get(g, 0) + x * y * z
    return out
def note_list():
    kv = {v: kern(v) for v in KINDS}; fl = {v: flag(v) for v in KINDS}
    one = ('1', ('1', '1', '1')); st0 = ((0, 0, 0), (0, 0, 0), 0, one); seen = {st0}; todo = [st0]; fns = {one}; memo = {}; conv = exact = True; nprod = 0
    while todo:
        star, link, n, fn = todo.pop()
        for v in KINDS:
            if (fn, v) not in memo:
                memo[fn, v] = m = times(fn, v); nprod += 1; w = [a * b for a, b in zip(vec(fn), kv[v])]
                conv &= sum(m.values()) == 1 and min(m.values()) > 0; exact &= all(sum(c * vec(g)[i] for g, c in m.items()) == w[i] for i in range(NC)); fns |= set(m)
            s2, l2, n2 = fl[v]
            for g in memo[fn, v]:
                new = (tuple(map(max, star, s2)), tuple(map(max, link, l2)), min(2, n + n2), g)
                if new not in seen: seen.add(new); todo.append(new)
    check('list of 3.3 rebuilt from its identities: every product is a convex combination of listed functions, exactly', conv and exact, '%d functions, %d states, %d products' % (len(fns), len(seen), nprod))
    check('the counts are those of the note', (len(fns), len(seen), nprod) == (701, 2931, 14020))
    return sorted(fns, key=str), seen

def weights(row):
    """for every arm vertex of the row the coefficients of the 12 classes (integers), and the common denominator"""
    T = [S(x) for x in row['T'].split()]; co = [S(row['e']), T[0], T[1], T[1], T[2], T[3], T[3]]
    D = lcm(*[c.denominator for c in co]); ci = [int(c * D) for c in co]
    base = {pi: [sum(a * PULL[pi][k][i] for k, a in enumerate(ci)) * CNT[i] for i in range(NC)] for pi in PULL}   # times D*SCALE
    DA = 100 ** 3; VERT = []
    for av in itertools.product(*[arms(*r) for r in row['reg']]):
        w = [0] * NC
        for pi in itertools.product(*[list(a) for a in av]):
            z = av[0][pi[0]] * av[1][pi[1]] * av[2][pi[2]] * DA; assert z.denominator == 1
            for i in range(NC): w[i] += int(z) * base[pi][i]
        VERT.append(w)
    return VERT, D * SCALE * DA

def main():
    global OK
    fns, seen = note_list(); print('       %.0f s' % (time.time() - T0), flush=True)
    dv = lcm(*[x.denominator for g in fns for x in vec(g)]); FM = np.array([[int(x * dv) for x in vec(g)] for g in fns], dtype=object); at = {g: i for i, g in enumerate(fns)}
    UV = {(0, 0): (72,), (0, 1): (48,), (0, 2): (32, 0), (1, 0): (36,), (1, 1): (24,), (1, 2): (16, 0), (2, 0): (18,), (2, 1): (12,), (2, 2): (8, 0), (3, 0): (9, 0), 'I': (0,)}      # end points of u, times 72
    if BREAK == 'coarse': UV.update({k: (24, 0) for k in ((1, 1), (1, 2), (2, 0), (2, 1), (2, 2), (3, 0))})
    GV = sorted({(72, u, u if key != 'I' and key[0] == 0 else 0) for key, v in UV.items() for u in v}); GI = {g: i for i, g in enumerate(GV)}
    ends = lambda key: [GI[(72, u, u if key != 'I' and key[0] == 0 else 0)] for u in UV[key]]
    SHAPES = sorted({s[3:] for s in STATES}, key=str); G3 = list(itertools.product(range(len(GV)), repeat=3))
    GM = np.array([[GV[a][NAMES[i][0]] * GV[b][NAMES[i][1]] * GV[c][NAMES[i][2]] for i in range(NC)] for a, b, c in G3], dtype=object)        # times 72^3
    G_AT = {g: n for n, g in enumerate(G3)}
    FV = sorted(set(FF)); FMAX = 48; low = []
    for no, row in enumerate(ROWS, 1):
        VERT, den = weights(row); W = np.array(VERT, dtype=object); UNIT = den * 72 ** 3                                     # values are integers divided by UNIT (and by 8^f)
        PART = [GM[:, [i for i in range(NC) if FF[i] == x]].dot(W[:, [i for i in range(NC) if FF[i] == x]].T) for x in FV]                    # one matrix (triples of pair values) x (arm vertices) per value of F
        LEV = []
        for f in range(FMAX + 1): LEV.append((sum(P * int(8 * x) ** f for x, P in zip(FV, PART))).min(axis=1))                                 # times 8^f
        one = PART[FV.index(Fr(1))]; rest = sum(abs(P) for x, P in zip(FV, PART) if x != 1)
        TAIL = (one * 8 ** FMAX - rest * 5 ** FMAX).min(axis=1)                                                # lower bound for every f >= FMAX, times 8^FMAX
        M = [[Fr(int(LEV[f][n]), UNIT * 8 ** f) for f in range(3)] + [min(min(Fr(int(LEV[f][n]), UNIT * 8 ** f) for f in range(3, FMAX + 1)), Fr(int(TAIL[n]), UNIT * 8 ** FMAX))] for n in range(len(G3))]
        IMIN = {sh: min(M[G_AT[t]][sh[0]] for t in itertools.product(*[ends(p) for p in sh[1]])) for sh in SHAPES}
        val, arg = min(((flagpart(row, s_[:3]) + IMIN[s_[3:]], s_) for s_ in STATES), key=lambda x: x[0]); low.append(val)
        check('row %d positive at all %d states and %d arm vertices' % (no, len(STATES), len(VERT)), val > 0, 'smallest %.4e, at least the value %.1e of the table: %s ; at star=%s link=%s n=%d f=%d pairs(k,q)=%s   %.0f s' % (float(val), float(NOTE[no - 1]), val >= NOTE[no - 1], arg[0], arg[1], arg[2], arg[3], arg[4], time.time() - T0))
        ln = FM.dot(W.T).min(axis=1); v2 = min(flagpart(row, (a, b, c)) + Fr(int(ln[at[g]]), den * dv) for a, b, c, g in seen)
        check('       the same row on the %d states of the note: smallest value %.4e' % (len(seen), float(v2)), v2 >= val > 0 or BREAK)
    # the averages of the proof: signs of the multipliers
    check('signs: coefficients of h are >= 0, of j (after the minus sign) >= 0, of <e> > 0', all(S(r['e']) > 0 and all(S(x) >= 0 for x in r.get('h', ('0',) * 3) + r.get('j', ('0',) * 3)) for r in ROWS))
    check('ranges of 1-i_c: [0.95,1], [0.8,0.95], [0.06,0.8] cover [0.06,1], the other two arms run up to the maximum', [r['reg'][2] for r in ROWS[:3]] == [('0.95', '1'), ('0.8', '0.95'), ('0.06', '0.8')] and all(r['reg'][0] == ('0', r['reg'][2][1]) == r['reg'][1] for r in ROWS[:3]))
    check('thresholds are used after they are proved: 0.49 by row 4 then rows 5,6 ; 0.083 by row 5 then 6,7 ; 0.315 by row 6 then 7,8 ; 0.1053 by row 7 then 8',
          ROWS[3]['const'] == '0.49' == ROWS[4]['h'][2] == ROWS[5]['h'][2] and ROWS[4]['const'] == '-0.083' and ROWS[5]['j'][2] == '0.083' == ROWS[6]['j'][2] and ROWS[5]['const'] == '0.315' == ROWS[6]['h'][2] == ROWS[7]['h'][2] and ROWS[6]['const'] == '-0.1053' and ROWS[7]['j'][2] == '0.1053')
    eps = min(l / (1728 * (abs(S(r['T'].split()[0])) + 2 * abs(S(r['T'].split()[1])) + abs(S(r['T'].split()[2])) + 2 * abs(S(r['T'].split()[3])) + S(r['e']) * (Fr(17, 200) + Fr(73, 300)))) for l, r in zip(low, ROWS))
    check('tables off by at most 10^-7: admissible error %.3e' % float(eps), eps >= Fr(1, 10 ** 7))
    print('       %.0f s' % (time.time() - T0)); print('RESULT: ' + ('as stated' if OK else 'FAILED')); sys.exit(0 if OK else 1)

if __name__ == '__main__': main()
