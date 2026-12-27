"""The thirteen certificates of cert5.txt, multiplied out with my own rows (rows190.py) and my own reading of the file.
Second route: every identity is evaluated in plain Python integers modulo the prime 2^61 - 1 at random points."""
import random, os
from rows190 import *
R = Report(); HERE = os.path.dirname(os.path.abspath(__file__)); a, b, c, d = G; N = NN
Pi = (a**2 - b**2)*(a**2 - c**2)*(b**2 - d**2)*(c**2 - d**2); Th = (b**2 - c**2)*(a**2 - d**2); Phi = a*b - a*c + b*d + c*d
RP, RM = rows_plus(), rows_minus()
# ---- the four maps as signed permutations: value at w(g) of coordinate i is sg[i] * g[ix[i]]
MAP = {'s': lambda g: (g[0], g[2], g[1], -g[3]), 't': lambda g: (g[0], -g[1], -g[2], g[3]), 'r': lambda g: mul(g, I), 'k': lambda g: mul(g, K)}
def signed(w):
    im = [[int(x) for x in MAP[w](tuple(int(i == j) for j in range(4)))] for i in range(4)]        # image of basis vector i
    ix, sg = [0]*4, [0]*4
    for i in range(4):
        for j in range(4):
            if im[i][j]: ix[j] = i; sg[j] = im[i][j]
    return ix, sg
SP = {w: signed(w) for w in 'strk'}
R('rho(g) = g i = (-b,a,d,-c), kappa(g) = g k = (-d,c,-b,a), tau(g) = k g kbar = (a,-b,-c,d)', all(lift(x) == lift(y) for x, y in zip(mul(G, I), (-b, a, d, -c))) and all(lift(x) == lift(y) for x, y in zip(mul(G, K), (-d, c, -b, a))) and all(lift(x) == lift(y) for x, y in zip(mul(mul(K, G), conj(K)), MAP['t'](G))))
def pullmono(w, m):
    ix, sg = SP[w]; out = [0]*4; s = 1
    for j in range(4):
        out[ix[j]] += m[j]
        if sg[j] < 0 and m[j] % 2: s = -s
    return tuple(out), s
def pull(w, e):
    dd = {}
    for m, v in pdict(e).items(): m2, s = pullmono(w, m); dd[m2] = dd.get(m2, 0) + s*v
    return CTX.from_dict({m: v for m, v in dd.items() if v})
# ---- action on Z derived from  L_(sigma g)(PZP) = A L_g(Z),  L_(k g kbar)(KZK) = K-signs,  L_(g v)(R_v Z) = L_g(Z)
D_ = {'t': [-1, -1, 1], 'r': [1, -1, -1], 'k': [-1, -1, 1]}
def ZQ(w):
    """image of unit column (p,l): (column, sign)"""
    out = {}
    for p, l in OFF:
        if w == 's': pi, sg = (1, 0, 2), (1, 1, -1); out[(p, l)] = ((pi[p], pi[l]), sg[p]*sg[l])
        elif w == 't': out[(p, l)] = ((p, l), D_['t'][p]*D_['t'][l])
        else: out[(p, l)] = ((p, l), D_[w][p])
    return out
def eps(row, w, lam):
    q = ZQ(w); e0 = None
    for cidx, (p, l) in enumerate(OFF):
        (p2, l2), sg = q[(p, l)]; im = pull(w, row[OFF.index((p2, l2))])*sg; e = row[cidx]
        if im == 0 and e == 0: continue
        e1 = 1 if im == e else (-1 if im == -e else None)
        if e1 is None or e0 not in (None, e1): return None
        e0 = e1
    if lam:
        im = pull(w, row[6]); e = row[6]
        if not (im == 0 and e == 0):
            e1 = 1 if im == e else (-1 if im == -e else None)
            if e1 is None or e0 not in (None, e1): return None
            e0 = e1
    return e0
EP = {k: {**{w: eps(v, w, True) for w in 'stk'}, 'r': eps(v, 'r', False)} for k, v in RP.items()}; EM = {k: {w: eps(v, w, False) for w in 'strk'} for k, v in RM.items()}
Rk = ('R1', 'R2', 'R3', 'R4', 'R5'); mk = ('r2', 'r3', 'r4', 'rm1', 'rm2')
R('row characters are what the theory gives: sigma +1 on N_p, -1 on N_m; tau -1 exactly on the rows with one index 2; rho, kappa +1', all(EP[k] == {'s': 1, 't': -1 if k in Rk else 1, 'k': 1, 'r': 1} for k in EP) and all(EM[k] == {'s': -1, 't': -1 if k in mk else 1, 'k': 1, 'r': 1} for k in EM), )
R('rho does not preserve the lambda column of N_p (so rho is only used for the Z columns)', any(pull('r', v[6]) not in (v[6], -v[6]) for v in RP.values()))
# ---- read the file
def read(fn):
    out = {}; cur = None
    for ln in open(os.path.join(HERE, '..', fn), encoding='utf-8'):
        ln = ln.split('#')[0].strip()
        if not ln: continue
        if ln[0] == '[':
            nm = ln[1:ln.index(']')]; h = {}
            for part in ln[ln.index(']') + 1:].split(';'): w = part.split(); h[w[0]] = w[1:]
            cur = out[nm] = (h, [])
        else: w = ln.split(); cur[1].append((w[0], tuple(int(x) for x in w[1:-1]), int(w[-1])))
    return out
C = read('cert5.txt'); R('13 sections', sorted(C) == sorted(['lambda', 'p1', 'p2', 'p3', 'm1', 'm2', 'm3', 'bc_p_Z10', 'bc_p_Z20', 'bc_p_Z02', 'bc_m_Z10', 'bc_m_Z20', 'bc_m_Z02']))
GEN = {'G8': 'stk', 'H8': 'trk'}
def yk(sec):
    h, data = sec; gens = GEN[h['group'][0]]; chi = dict(zip(gens, (int(x) for x in h['chi']))); ch = EP if h['block'][0] == 'p' else EM; out = {}
    for k, m, v in data:
        dd = out.setdefault(k, {})
        for us in itertools.product((0, 1), repeat=3):
            m2, s = m, 1
            for g_, u_ in zip(gens, us):
                if u_: m2, s2 = pullmono(g_, m2); s *= s2*chi[g_]*ch[k][g_]
            dd[m2] = dd.get(m2, 0) + s*v
    return {k: CTX.from_dict({m: v for m, v in dd.items() if v}) for k, dd in out.items()}
TG = {'lambda': (2944, N**6*Pi*Phi**3), 'p1': (96, N**2*Pi*Th), 'p2': (4, N**4*Th), 'p3': (16, N**2*Th**2), 'm1': (144, N**4*Pi*Th), 'm2': (12, N**3*Pi*Th), 'm3': (16, N**3*Pi*Th)}   # typed from the table in the note
COLSET = {'lambda': COL7, 'p1': COL, 'p2': ['Z20', 'Z21'], 'p3': ['Z02', 'Z12'], 'm1': COL, 'm2': ['Z20', 'Z21'], 'm3': ['Z02', 'Z12']}; ONCOL = {'lambda': 'lam', 'p1': 'Z10', 'p2': 'Z20', 'p3': 'Z02', 'm1': 'Z10', 'm2': 'Z20', 'm3': 'Z02'}
ALLOWED = {'p2': {'i', 'ii', 'iii', 'iv', 'v', 'vi', 'vii', 'vi+viii'}, 'p3': {'A-S', 'A-4', 'A-2', 'R1', 'R2', 'R3', 'R4', 'R5'}, 'm2': {'d2', 'd3', 'd4', 'dm', 'km'}, 'm3': {'r2', 'r3', 'r4', 'm22', 'rm1', 'rm2'}}
Pm = 2**61 - 1; rnd = random.Random(77)
def evalmod(e, g):
    pw = [[1] for _ in range(4)]
    for i in range(4):
        for _ in range(40): pw[i].append(pw[i][-1]*g[i] % Pm)
    s = 0
    for m, v in pdict(e).items(): s += v*pw[0][m[0]] % Pm*pw[1][m[1]] % Pm*pw[2][m[2]] % Pm*pw[3][m[3]]
    return s % Pm
Y = {}
for nm in TG:
    y = Y[nm] = yk(C[nm]); rows = RP if C[nm][0]['block'][0] == 'p' else RM; m, F = TG[nm]
    ok = int(C[nm][0]['multiplier'][0]) == m and all(k in ALLOWED.get(nm, rows) for k in y)
    for cn in COLSET[nm]:
        s = sum((y[k]*rows[k][COL7.index(cn)] for k in y), PZ); ok = ok and s == (m*F if cn == ONCOL[nm] else PZ)
    ok2 = True
    for _ in range(3):
        g = [rnd.randrange(Pm) for _ in range(4)]; yv = {k: evalmod(e, g) for k, e in y.items()}
        for cn in COLSET[nm]: ok2 = ok2 and sum(yv[k]*evalmod(rows[k][COL7.index(cn)], g) for k in y) % Pm == (m*evalmod(F, g) % Pm if cn == ONCOL[nm] else 0)
    R('certificate %-6s : exact product, and again modulo 2^61-1 at 3 points' % nm, ok and ok2, 'deg y %s, %d rows' % (sorted({int(e.total_degree()) for e in y.values()}), len(y)))
# ---- the plane b = c: coordinates (a, b, d)
C3 = fmpz_mpoly_ctx.get(('a', 'b', 'd'), 'degrevlex'); A3, B3, D3 = C3.gens(); Z3 = C3.from_dict({}); rs = lambda e: e.compose(A3, B3, B3, D3, ctx=C3) if e != 0 else Z3
PL = (A3**2 - B3**2)*(B3**2 - D3**2); N3 = A3**2 + 2*B3**2 + D3**2; R('b = c: Pi = PL^2 and Theta = 0', rs(Pi) == PL**2 and rs(Th) == 0)
for nm in sorted(x for x in C if x.startswith('bc_')):
    h, data = C[nm]; bl = h['block'][0]; rows = RP if bl == 'p' else RM; y = {}
    for k, m, v in data: y.setdefault(k, {}); y[k][m] = y[k].get(m, 0) + v
    y = {k: C3.from_dict(v) for k, v in y.items()}; F = PL*(A3*B3*D3)**2*(N3 if bl == 'm' else 1)*(128 if bl == 'p' else 192); on = nm[-3:]
    R('certificate %s: six Z columns' % nm, all(sum((y[k]*rs(rows[k][j]) for k in y), Z3) == (F if cn == on else Z3) for j, cn in enumerate(COL)))
RM2 = rows_minus(2)
R('section 2 of the note as first written said the 11 rows are taken on 2 N^3 L_g(Z): with that reading every row, hence every right side of m1, m2, m3, bc_m, is doubled; with N^3 L_g(Z) the table is right', all(x == 2*y for k in RM for x, y in zip(RM2[k], RM[k])))
R.end()
