#!/usr/bin/env python3
"""Recheck of ../haar-six-moment-twelve-maps.md: the class-5 involution stratum h = sigma(g), g = (a,b,c,d), sigma(a,b,c,d) = (a,c,b,-d)  (and h = sigma(g) k).
Part A (rank of D(g,h)): stages rows cert n20 planes lines p4 maps modp.    Part B (is there a law?): stages lawlin lawsys lawplanes lawlines lawoff lawexist lawcensus.
Everything is recomputed from the matrices of st.Stratum(5) or from the 84 moment equations; no stored numerical state is read.
Data files: cert5.txt, cert_law.txt (integer coefficients of the certificates; each one is multiplied out and compared here).
modp and lawcensus are consistency tests, not part of the proofs.  note: the formulas printed in the note, typed again.  controls: wrong variants that must be rejected.
usage: python3 recheck.py [stage ...]      (default: all stages)
last line:  RESULT: as stated   or   RESULT: FAILED   (exit code 0 / 1)"""
import sys, os, time, itertools, math, random
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, 'lib144'))
sys.dont_write_bytecode = True
import xcore as X, st, nice, nice2, minus
from nice2 import RED, ORDER, SRC, FUN, ROW as FROW, comb, proportional, check_functionals
from flint import fmpq_mat, fmpq, fmpz_mat, fmpz_mpoly_ctx, fmpz_poly, fmpq_poly
from fractions import Fraction
CTX = st.CTX; ga, gb, gc, gd = CTX.gens(); ZERO = CTX.from_dict({}); ONE = CTX.from_dict({(0, 0, 0, 0): 1}); COLS = ['Z01', 'Z02', 'Z10', 'Z12', 'Z20', 'Z21', 'psi']
N = ga**2 + gb**2 + gc**2 + gd**2
PI = (ga**2 - gb**2)*(ga**2 - gc**2)*(gb**2 - gd**2)*(gc**2 - gd**2); TH = (gb**2 - gc**2)*(ga**2 - gd**2); PHI = ga*gb - ga*gc + gb*gd + gc*gd
FAILS = []; COUNT = [0]; T0 = time.time()
def check(name, ok, info=''):
    COUNT[0] += 1
    if not ok: FAILS.append(name)
    print('%s  %s%s   [%.1fs]' % ('PASS' if ok else 'FAIL', name, ('   ' + str(info)) if info != '' else '', time.time() - T0)); sys.stdout.flush()
    return ok
def D_(e): return {tuple(int(x) for x in m): int(v) for m, v in e.to_dict().items()} if e != 0 else {}
def at(e, g): return int(e(*g)) if e != 0 else 0
# ---------------------------------------------------------------- group maps g -> gamma g, as (index, sign) lists: (gamma g)_i = sign_i g_(index_i)
GM = {'s': ((0, 2, 1, 3), (1, 1, 1, -1)), 't': ((0, 1, 2, 3), (1, -1, -1, 1)), 'r': ((1, 0, 3, 2), (-1, 1, 1, -1)), 'k': ((3, 2, 1, 0), (-1, 1, -1, 1))}
def mapg(w, g):
    """apply the word (left to right as pull-back: monomial(w g))"""
    idx, sg = GM[w]; return tuple(sg[i]*g[idx[i]] for i in range(4))
def pullm(w, m):
    """monomial m evaluated at w g: (monomial, sign)"""
    idx, sg = GM[w]; out = [0]*4; s = 1
    for i in range(4):
        out[idx[i]] += m[i]
        if sg[i] < 0 and m[i] % 2: s = -s
    return tuple(out), s
def pull(w, e):
    out = {}
    for m, v in D_(e).items(): m2, s = pullm(w, m); out[m2] = out.get(m2, 0) + s*v
    return CTX.from_dict({m: v for m, v in out.items() if v})
# action on Z-columns: row(gamma g)[col'] * sign = eps * row(g)[col];  gamma: Z -> Q Z
CS = {'t': {'Z01': ('Z01', 1), 'Z02': ('Z02', -1), 'Z10': ('Z10', 1), 'Z12': ('Z12', -1), 'Z20': ('Z20', -1), 'Z21': ('Z21', -1), 'psi': ('psi', 1)},
      'r': {'Z01': ('Z01', 1), 'Z02': ('Z02', 1), 'Z10': ('Z10', -1), 'Z12': ('Z12', -1), 'Z20': ('Z20', -1), 'Z21': ('Z21', -1)},
      'k': {'Z01': ('Z01', -1), 'Z02': ('Z02', -1), 'Z10': ('Z10', -1), 'Z12': ('Z12', -1), 'Z20': ('Z20', 1), 'Z21': ('Z21', 1), 'psi': ('psi', 1)},
      's': {'Z01': ('Z10', 1), 'Z10': ('Z01', 1), 'Z02': ('Z12', -1), 'Z12': ('Z02', -1), 'Z20': ('Z21', -1), 'Z21': ('Z20', -1), 'psi': ('psi', 1)}}
def eps_of(row, w, cols):
    """sign eps with row(w g)[c'] * sign = eps row(g)[c] for all c in cols; None if there is no such sign."""
    e0 = None
    for cn in cols:
        tgt, sg = CS[w][cn]; im = pull(w, row[COLS.index(tgt)])*sg; e = row[COLS.index(cn)]
        if im == 0 and e == 0: continue
        e1 = 1 if im == e else (-1 if im == -e else None)
        if e1 is None or (e0 is not None and e0 != e1): return None
        e0 = e1
    return e0
ROWP = {k: RED[k][0] for k in ORDER}                                 # 16 rows, 7 columns
ROWM = {}
for _k in minus.FM:
    _r, _j = minus.redN(minus.RM[_k]); _g = minus.content(_r); ROWM[_k] = [e if e == 0 else divmod(e, _g)[0] for e in _r]      # 11 rows, 6 columns
BLOCK = {'p': ROWP, 'm': ROWM}
# ---------------------------------------------------------------- certificates
def read_certs(fn=os.path.join(HERE, 'cert5.txt')):
    out = {}; cur = None
    for ln in open(fn):
        ln = ln.strip()
        if not ln or ln.startswith('#'): continue
        if ln.startswith('['):
            nm, rest = ln[1:].split(']', 1); f = {x.split()[0]: x.split()[1:] for x in [y.strip() for y in rest.split(';')]}; cur = out[nm] = dict(f=f, data=[])
        else: p = ln.split(); cur['data'].append((p[0], tuple(int(x) for x in p[1:-1]), int(p[-1])))
    return out
WORDS = lambda gens: [tuple(g for g, u in zip(gens, us) if u) for us in itertools.product((0, 1), repeat=3)]
def expand(cert, rowsign):
    """polynomials y_k (group sums of the listed representatives)."""
    grp = cert['f']['group'][0]; out = {}
    gens = {'G8': 'stk', 'H8': 'trk'}[grp]; chi = dict(zip(gens, [int(x) for x in cert['f']['chi']]))
    for k, m, v in cert['data']:
        dd = out.setdefault(k, {})
        for w in WORDS(gens):
            m2, s = m, 1
            for g in w: m2, s2 = pullm(g, m2); s *= s2*chi[g]*rowsign[k][g]
            dd[m2] = dd.get(m2, 0) + s*v
    return {k: CTX.from_dict({m: v for m, v in dd.items() if v}) for k, dd in out.items()}
TARGET = {'lambda': N**6*PI*PHI**3, 'p1': N**2*PI*TH, 'p2': N**4*TH, 'p3': N**2*TH**2, 'm1': N**4*PI*TH, 'm2': N**3*PI*TH, 'm3': N**3*PI*TH}
def verify(cert, target, rows, rowsign):
    """sum_k y_k ROW_k = multiplier * target * e_column on the listed columns; returns (ok, y)."""
    cols = cert['f']['columns'][0].split(','); c0 = cert['f']['column'][0]; mult = int(cert['f']['multiplier'][0]); y = expand(cert, rowsign)
    s = {c: sum((y[k]*rows[k][COLS.index(c)] for k in y), ZERO) for c in cols}
    return mult != 0 and all(s[c] == 0 for c in cols if c != c0) and s[c0] == mult*target, y
_rs = {}
def rowsigns(b):
    if b not in _rs:
        cols = COLS if b == 'p' else COLS[:6]; R = BLOCK[b]
        _rs[b] = {k: {**{w: eps_of(R[k], w, cols) for w in 'stk'}, 'r': eps_of(R[k], 'r', COLS[:6])} for k in R}
    return _rs[b]
_S = []
def S5():
    if not _S: _S.append(st.Stratum(5))
    return _S[0]
# ================================================================ stage rows
def stage_rows():
    S = S5(); A = S.A
    # the splitting of D(g, sigma g)
    U = [[(u if not isinstance(u, int) else ZERO) for u in r] for r in X.Ucols(st.Y)]; h = st.sigma(5, st.Y); Uh = [[(u if not isinstance(u, int) else ZERO) for u in r] for r in X.Ucols(h)]
    pk = [(u if not isinstance(u, int) else ZERO) for u in X.psi(X.qmul(st.Y, X.cj(h)))]
    ok = h == (2*ga, 2*gc, 2*gb, -2*gd) or tuple(h) == (2*ga, 2*gc, 2*gb, -2*gd)
    check('sigma: e g ebar = 2 (a, c, b, -d) for e = i + j', ok)
    Ai = [[int(A[r, c]) if A[r, c].q == 1 else None for c in range(27)] for r in range(27)]; ok = all(x is not None for r in Ai for x in r)
    for ci, cn in enumerate(COLS[:6]):
        tgt, sg = CS['s'][cn]; cj = COLS.index(tgt)
        for r in range(27): ok = ok and Uh[r][cj] == 64*sg*sum((U[s][ci]*Ai[r][s] for s in range(27) if Ai[r][s]), ZERO)
    check('U_h = 64 A U_g Q (Q signed permutation of the 6 columns), A integer, A^2 = 1', ok and A*A == st.I27)
    check('A psi(g hbar) = psi(g hbar)', all(sum((pk[s]*Ai[r][s] for s in range(27) if Ai[r][s]), ZERO) == pk[r] for r in range(27)))
    check('16 functionals: A-invariant, independent;  11 functionals: A-anti-invariant, independent', check_functionals(A) and minus.check_minus(A) and S.dp == 16 and S.dm == 11)
    # relation of the matrices N_p, N_m of st.Stratum(5) with the functional rows
    for nm, FN, Nx, P, W in (('N_p', FUN, S.Np, S.Pp, 7), ('N_m', minus.FM, S.Nm, S.Pm, 6)):
        keys = list(FN); F = fmpq_mat([[fmpq(x) for x in FN[k]] for k in keys]); G = (F*F.transpose()).inv(); T = P*F.transpose()*G; n = len(keys)
        ok = T*F == P and T.rank() == n; den = 1
        for i in range(n):
            for j in range(n): den = den*int(T[i, j].q)//math.gcd(den, int(T[i, j].q))
        Fr = (FROW if nm == 'N_p' else minus.RM); scal = []
        for c in range(W):
            col = [sum((Fr[keys[j]][c]*int(T[i, j]*den) for j in range(n) if T[i, j] != 0), ZERO) for i in range(n)]; r = None
            for i in range(n):
                a_, b_ = col[i], Nx[i][c]
                if a_ == 0 and b_ == 0: continue
                if a_ == 0 or b_ == 0: ok = False; continue
                m = next(iter(b_.to_dict())); q = fmpq(int(a_.to_dict().get(m, 0)), int(b_.to_dict()[m])); r = q if r is None else r
                ok = ok and q == r and q > 0 and a_*int(q.q) == b_*int(q.p)
            scal.append(r)
        check('%s = (constant invertible) x (functional rows) x (positive column scaling)' % nm, ok and None not in scal)
    keys = list(FUN); C = [[0]*16 for _ in ORDER]
    for i, k in enumerate(ORDER):
        for w_, f_ in SRC[k]: C[i][keys.index(f_)] += w_
    res = {k: proportional(comb(*SRC[k]), nice2.NICE[k]) for k in ORDER}
    ok = fmpq_mat([[fmpq(x) for x in rw] for rw in C]).rank() == 16 and all(v is not None and v[0] is not None and v[0] != 0 and (v[1] is None or v[1]/v[0] == 64) for v in res.values())
    check('the 16 rows of section 2 are a constant invertible combination of the functional rows; psi-column ratio 64 in every row', ok)
    ok = all([e*N**RED[k][1] for e in RED[k][0]] == nice2.NICE[k] for k in ORDER)
    for k in ROWM: r_, j_ = minus.redN(minus.RM[k]); g_ = minus.content(r_); ok = ok and [e*N**j_*g_ for e in ROWM[k]] == minus.RM[k]
    check('removing powers of N and positive contents is exact (both blocks)', ok)
    # symmetries
    rp, rm = rowsigns('p'), rowsigns('m')
    check('equivariance of all rows: plus block under sigma, tau1, kappa (7 columns) and rho (Z columns); minus block under all four', all(v[w] is not None for v in list(rp.values()) + list(rm.values()) for w in 'strk'))
    ok = True
    for w in 'strk':
        ok = ok and pull(w, N) == N and pull(w, PI) in (PI, -PI) and pull(w, TH) in (TH, -TH)
        if w != 'r': ok = ok and pull(w, PHI) in (PHI, -PHI)
    check('N, Pi, Th are invariant up to sign under the four maps; Phi under sigma, tau1, kappa', ok)
    # polynomial meaning
    M = X.Mof(st.Y); s = [[M[i][j]**2 for j in range(3)] for i in range(3)]; p, q = s[0][0] - s[2][2], s[1][1] - s[2][2]
    check('N^2 p = 4(a^2-c^2)(b^2-d^2), N^2 q = 4(a^2-b^2)(c^2-d^2), N^2 (p-q) = 4 Th; R20 + R21 = 2 Phi/N', p == 4*(ga**2 - gc**2)*(gb**2 - gd**2) and q == 4*(ga**2 - gb**2)*(gc**2 - gd**2) and p - q == 4*TH and p*q == 16*PI and M[2][0] + M[2][1] == 2*PHI)
    # zero pattern used with the certificates
    K = ['i', 'ii', 'iii', 'iv', 'v', 'vi', 'vii', 'vi+viii']; Aa = ['A-S', 'A-4', 'A-2']
    ok = all(ROWP[k][1] == 0 and ROWP[k][3] == 0 for k in K) and all(ROWP[k][c] == 0 for k in Aa for c in (0, 2, 4, 5)) and all(ROWM[k][1] == 0 and ROWM[k][3] == 0 for k in ('d2', 'd3', 'd4', 'dm', 'km'))
    check('zero pattern: K rows and d2,d3,d4,dm,km do not involve Z02,Z12; A rows involve only Z02,Z12,psi', ok)
# ================================================================ stage cert
def stage_cert():
    C = read_certs()
    for nm in ('lambda', 'p1', 'p2', 'p3', 'm1', 'm2', 'm3'):
        b = C[nm]['f']['block'][0]; ok, y = verify(C[nm], TARGET[nm], BLOCK[b], rowsigns(b)); info = '%d representatives, max |coefficient| %d, deg y_k %s' % (len(C[nm]['data']), max(abs(v) for _, _, v in C[nm]['data']), sorted({int(p.total_degree()) for p in y.values()}))
        if nm in ('p2', 'm2'): ok = ok and all(BLOCK[b][k][1] == 0 and BLOCK[b][k][3] == 0 for k in y)
        check('certificate %s: sum y_k ROW_k = %s * %s * e_%s on %s' % (nm, C[nm]['f']['multiplier'][0], ' '.join(C[nm]['f']['target']), C[nm]['f']['column'][0], C[nm]['f']['columns'][0]), ok, info)
    # second route: integers only, rows taken from the columns L_g(1_pl) and psi(g hbar) of D(g,h) through the constant functionals, at random points with 9-digit coordinates
    res = {k: proportional(comb(*SRC[k]), nice2.NICE[k]) for k in ORDER}; jm = {k: minus.redN(minus.RM[k]) for k in ROWM}; jm = {k: (v[1], minus.content(v[0])) for k, v in jm.items()}; rnd = random.Random(2024); ok = True
    def rows_at(g, b):
        W = X.Ucols(g); pk = X.psi(X.qmul(g, X.cj(st.sigma(5, g)))); n = X.nrm(g); out = {}
        if b == 'p':
            for k in ORDER:
                v = [sum(w*FUN[f][r] for w, f in SRC[k]) for r in range(27)]; cz, cl = res[k]; dn = n**RED[k][1]
                out[k] = [Fraction(sum(v[r]*W[r][c] for r in range(27)), dn)/Fraction(int(cz.p), int(cz.q)) for c in range(6)] + [Fraction(sum(v[r]*pk[r] for r in range(27)), dn)/Fraction(int(cz.p)*64, int(cz.q))]
        else:
            for k in ROWM: out[k] = [Fraction(sum(minus.FM[k][r]*W[r][c] for r in range(27)), n**jm[k][0]*jm[k][1]) for c in range(6)]
        return out
    val = lambda e, g: sum(v*g[0]**m[0]*g[1]**m[1]*g[2]**m[2]*g[3]**m[3] for m, v in D_(e).items())
    for nm in C:
        b = C[nm]['f']['block'][0]; plane = nm.startswith('bc'); cols = C[nm]['f']['columns'][0].split(','); c0 = C[nm]['f']['column'][0]
        y = expand(C[nm], rowsigns(b)) if not plane else None
        for _ in range(2):
            g = tuple(rnd.randint(-10**9, 10**9) for _ in range(4))
            if plane:
                g = (g[0], g[1], g[1], g[3]); yv = {}
                for k, m, v in C[nm]['data']: yv[k] = yv.get(k, 0) + v*g[0]**m[0]*g[1]**m[1]*g[3]**m[2]
                tg = (g[0]**2 - g[1]**2)*(g[1]**2 - g[3]**2)*(g[0]*g[1]*g[3])**2*(X.nrm(g) if b == 'm' else 1)
            else: yv = {k: val(e, g) for k, e in y.items()}; tg = val(TARGET[nm], g)
            R_ = rows_at(g, b); ok = ok and all(sum(yv[k]*R_[k][COLS.index(c)] for k in yv) == (int(C[nm]['f']['multiplier'][0])*tg if c == c0 else 0) for c in cols)
    check('all 13 certificates again at 2 random integer points each (9-digit coordinates), rows computed directly from D(g,h) with integers', ok)
# ================================================================ stage n20
def stage_n20():
    M = X.Mof(st.Y); dv = lambda e: divmod(e, PHI)[1] == 0
    r = [M[i][0] + M[i][1] for i in range(3)]; Mt = [x*x for x in r]; w2 = Mt[0] - Mt[1]         # r_i = sqrt2 N n_i, Mt_i = 2 N^2 M_i, w2 = 2 N^2 w, w = n0^2 - n1^2
    D = [M[i][i]**2 for i in range(3)]; N2 = N*N
    check('on Phi = 0:  R21 = -R20,  2 R20^2 + R22^2 = 1 (so R20^2 <= 1/2 at real points)', dv(M[2][0] + M[2][1]) and dv(2*M[2][0]**2 + M[2][2]**2 - N2) and sum((x*x for x in M[2]), ZERO) == N2)
    check('on Phi = 0:  R02 R11 + R00 R12 = R20 w', dv(2*N*(M[0][2]*M[1][1] + M[0][0]*M[1][2]) - M[2][0]*w2))
    check('on Phi = 0:  p - q = R20^2 w', dv(2*N2*(D[0] - D[1]) - M[2][0]**2*w2))
    e2 = Mt[0]*Mt[1] + Mt[1]*Mt[2] + Mt[2]*Mt[0]
    check('on Phi = 0:  M2 = 0, Om = -w^2, (2M0-1)(2M1-1) = -w^2;  M0 + M1 + M2 = 1', dv(Mt[2]) and dv(4*(e2 - N2*N2) + w2*w2) and dv(4*(Mt[0] - N2)*(Mt[1] - N2) + w2*w2) and Mt[0] + Mt[1] + Mt[2] == 2*N2)
    # the three A rows on Phi = 0, in the unreduced normalisation NICE
    p, q = D[0] - D[2], D[1] - D[2]; A4, AS, A2 = nice2.NICE['A-4'], nice2.NICE['A-S'], nice2.NICE['A-2']
    ok = dv(A4[1] - (N2 - M[2][0]**2)*M[2][0]) and dv(A4[3] + (N2 - M[2][0]**2)*M[2][0]) and dv(A4[6])
    check('row A-4 on Phi = 0:  (1 - R20^2) R20 (Z02 - Z12) = 0', ok)
    ok = AS[1] == (2*q - p)*M[2][0] and AS[3] == (2*p - q)*M[2][1] and dv(4*AS[6] - 2*N2*w2*w2) and dv(AS[1] + AS[3] - 3*(q - p)*M[2][0])
    check('row A-S on Phi = 0:  R20[(2q-p) Z02 - (2p-q) Z12] = 2 lambda w^2;  Z02 = Z12 = z gives -3 R20^3 w z = 2 lambda w^2', ok)
    ok = A2[1] == N*M[0][2]*M[1][1] and A2[3] == N*M[0][0]*M[1][2] and dv(4*A2[6] + N2*w2*w2)
    check('row A-2 on Phi = 0:  R02 R11 Z02 + R00 R12 Z12 = -lambda w^2;  Z02 = Z12 = z gives R20 w z = -lambda w^2', ok)
    # combined identity: (1-x) AS + 3x(1-x) A2 - [(2q-p) + 3 R20 R02 R11] A4 = (0,0 | lambda w^2 (2-3x)(1-x)),  x = R20^2   (times N^.. ), modulo Phi
    x_, k1 = M[2][0]**2, M[0][2]*M[1][1]; c1, c2, c3 = N2*(N2 - x_)*N, 3*x_*(N2 - x_)*N2*N, 0
    # work with rows scaled to weight zero: NICE A-S, A-4 carry N^3 on Z and N^6 on psi; A-2 carries N * N^2 on Z and N^6 on psi
    L = [(N2 - x_)*N**2*AS[c] + 3*x_*(N2 - x_)*A2[c] - ((2*q - p)*N + 3*M[2][0]*k1)*N*A4[c] for c in (1, 3, 6)]
    ok = dv(L[0]) and dv(L[1]) and dv(4*L[2] - w2*w2*(2*N2 - 3*x_)*(N2 - x_)*N2)
    check('combined identity modulo Phi:  (0, 0 | lambda w^2 (2 - 3 R20^2)(1 - R20^2))', ok)
    # solution of Phi = 0 = w: parametrise the quadric
    K4 = fmpz_mpoly_ctx.get(('u1', 'u2', 'v1', 'v2'), 'degrevlex'); u1, u2, v1, v2 = K4.gens()
    par = (2*u1*v1, u2*(v2 - v1), -u2*(v1 + v2), 2*u1*v2); sub = lambda e: e.compose(*par, ctx=K4) if e != 0 else K4.from_dict({})
    lin = lambda a, b, c, d: (a, d, b - c, b + c)                       # (a,d) = 2 u1 (v1,v2), (b-c, b+c) = 2 u2 (v2,-v1): Phi = <(a,d),(b-c,b+c)>
    ok = sub(PHI) == 0 and lin(*par) == (2*u1*v1, 2*u1*v2, 2*u2*v2, -2*u2*v1) and ga*(gb - gc) + gd*(gb + gc) == PHI
    rest = sub(w2); q8 = v1*v2*(v1 - v2)*(v1 + v2); qq, rr = divmod(rest, q8); cc, ff = qq.factor()
    pos = {str(2*u1**2 + u2**2), str(v1**2 + v2**2)}
    check('Phi = 0 is parametrised by a=2u1v1, d=2u1v2, b=u2(v2-v1), c=-u2(v1+v2)', ok)
    check('w on Phi = 0 vanishes only for v1 v2 (v1^2 - v2^2) = 0 (the other factors are sums of squares, positive at g != 0)', rr == 0 and all(str(f) in pos for f, m in ff), 'w ~ v1 v2 (v1^2-v2^2) * %s * %s' % (cc, ' * '.join('(%s)^%d' % (f, m) for f, m in ff)))
    L4 = {'v1 = 0': (0, 'a', 'b+c'), 'v2 = 0': (0, 'd', 'b-c'), 'v1 = v2': (0, 'b', 'a-d'), 'v1 = -v2': (0, 'c', 'a+d')}
    z = K4.from_dict({}); s4 = {'v1 = 0': (u1, u2, z, v2), 'v2 = 0': (u1, u2, v1, z), 'v1 = v2': (u1, u2, v1, v1), 'v1 = -v2': (u1, u2, v1, -v1)}; ok = True
    for nm, sb in s4.items():
        pt = [e.compose(*sb, ctx=K4) for e in par]; a, b, c, d = pt; val = {'a': a, 'b': b, 'c': c, 'd': d, 'b+c': b + c, 'b-c': b - c, 'a-d': a - d, 'a+d': a + d}
        ok = ok and all(val[k] == 0 for k in L4[nm][1:])
    check('these are the four lines {a=0,b=-c}, {d=0,b=c}, {b=0,d=a}, {c=0,d=-a}', ok)
# ================================================================ stage planes
def eval_line(row, pt):
    """row entries along a line: pt = 4 univariate integer polynomials."""
    out = []
    for e in row:
        s = fmpz_poly([0])
        for m, v in D_(e).items():
            t = fmpz_poly([v])
            for i in range(4):
                if m[i]: t = t*pt[i]**m[i]
            s = s + t
        out.append(s)
    return out
def det_poly(M):
    """determinant of a square matrix over Z[x] (fraction-free elimination)."""
    M = [list(r) for r in M]; n = len(M); sg = 1; prev = fmpz_poly([1])
    for k in range(n - 1):
        pr = next((i for i in range(k, n) if M[i][k] != 0), None)
        if pr is None: return fmpz_poly([0])
        if pr != k: M[k], M[pr] = M[pr], M[k]; sg = -sg
        for i in range(k + 1, n):
            for j in range(k + 1, n): M[i][j] = (M[i][j]*M[k][k] - M[i][k]*M[k][j])//prev
        prev = M[k][k]
    return M[-1][-1]*sg
def stage_planes():
    C = read_certs(); K3 = fmpz_mpoly_ctx.get(('a', 'b', 'd'), 'degrevlex'); a, b, d = K3.gens(); Z3 = K3.from_dict({})
    N3 = a*a + 2*b*b + d*d; PL = (a**2 - b**2)*(b**2 - d**2)
    rs = lambda e: e.compose(a, b, b, d, ctx=K3) if e != 0 else Z3
    check('on b = c:  Pi = PL^2, Th = 0', rs(PI) == PL**2 and rs(TH) == 0)
    for blk in 'pm':
        R3 = {k: [rs(e) for e in BLOCK[blk][k][:6]] for k in BLOCK[blk]}; ok = True; n = 0
        for col in ('Z10', 'Z20', 'Z02'):
            ce = C['bc_%s_%s' % (blk, col)]; mult = int(ce['f']['multiplier'][0]); y = {}
            for k, m, v in ce['data']: y.setdefault(k, {})[m] = v; n += 1
            y = {k: K3.from_dict(v) for k, v in y.items()}; tg = PL*(a*b*d)**2*(N3 if blk == 'm' else 1)
            s = [sum((y[k]*R3[k][c] for k in y), Z3) for c in range(6)]; j = COLS.index(col)
            ok = ok and mult != 0 and all(s[c] == 0 for c in range(6) if c != j) and s[j] == mult*tg
        check('plane b = c, block %s: Z10, Z20, Z02 vanish unless a b d PL = 0 (3 certificates, %d coefficients)' % (blk, n), ok)
    # the three lines a = 0, b = 0, d = 0 of the plane b = c
    x = fmpz_poly([0, 1]); one = fmpz_poly([1]); zero = fmpz_poly([0]); pt = (zero, one, one, x); rnd = random.Random(4)
    for blk in 'pm':
        rows = [eval_line(BLOCK[blk][k][:6], pt) for k in BLOCK[blk]]; g = zero; tried = 0
        while tried < 400:
            sub = rnd.sample(range(len(rows)), 6); dt = det_poly([rows[i] for i in sub]); tried += 1
            if dt != 0: g = g.gcd(dt)
        c_, fac = g.factor(); fs = {str(f): int(m) for f, m in fac}
        allowed = {'x', 'x + 1', 'x + (-1)', 'x - 1', 'x + (-2)', 'x - 2', 'x + 2', 'x^2 + 2'}
        roots = sorted(-int(f[0]) for f, m in fac if f.degree() == 1 and f[1] == 1)
        ok = all((f.degree() == 1 and f[1] == 1) or f == fmpz_poly([2, 0, 1]) for f, m in fac) and set(roots) == {-2, -1, 0, 1, 2}
        r2 = [fmpz_mat([[at(e, (0, 1, 1, t)) for e in BLOCK[blk][k][:6]] for k in BLOCK[blk]]).rank() for t in (2, -2)]
        check('line (0,1,1,x), block %s: rank 6 except at x = 0, +-1, +-2 (gcd of 6x6 minors); rank 5 at x = +-2' % blk, ok and r2 == [5, 5], 'gcd = %s' % ' * '.join('(%s)^%d' % (f, m) for f, m in fac))
    # orbits under H8 (and sigma): the planes b = +-c, a = +-d are one orbit; the exceptional lines and points
    pl = {'b=c': lambda g: g[1] == g[2], 'b=-c': lambda g: g[1] == -g[2], 'a=d': lambda g: g[0] == g[3], 'a=-d': lambda g: g[0] == -g[3]}
    got = set(); rnd = random.Random(7)
    for w in itertools.chain([()], [(x_,) for x_ in 'trk'], itertools.product('trk', repeat=2)):
        for nm, f in pl.items():
            ok_ = True
            for _ in range(6):
                u, v, t = (rnd.randint(2, 10**6) for _ in range(3)); g = {'b=c': (u, v, v, t), 'b=-c': (u, v, -v, t), 'a=d': (u, v, t, u), 'a=-d': (u, v, t, -u)}[nm]
                for m_ in w: g = mapg(m_, g)
                ok_ = ok_ and g[1] == g[2]
            if ok_: got.add(nm)
    check('each of the planes b = +-c, a = +-d is carried to b = c by a word in tau1, rho, kappa', got == set(pl))
    ray = lambda g: min(tuple(g), tuple(-x_ for x_ in g))
    orb = {ray((0, 1, 1, 2))}
    while True:
        new = {ray(mapg(w, g)) for w in 'strk' for g in orb} | orb
        if new == orb: break
        orb = new
    P8 = {ray(g) for g in ((0, 1, 1, 2), (0, 1, 1, -2), (2, 1, -1, 0), (2, -1, 1, 0), (1, 2, 0, -1), (1, -2, 0, -1), (1, 0, 2, 1), (1, 0, -2, 1))}
    check('orbit of (0,1,1,2) under sigma, tau1, rho, kappa = the 8 points', orb == P8, len(orb))
    lines = {'b=c=0': ((1, 0, 0, 0), (0, 0, 0, 1)), 'b=c,d=0': ((1, 0, 0, 0), (0, 1, 1, 0))}; L6 = [((1, 0, 0, 0), (0, 0, 0, 1)), ((0, 1, 0, 0), (0, 0, 1, 0)), ((1, 0, 0, 0), (0, 1, 1, 0)), ((0, 0, 0, 1), (0, 1, -1, 0)), ((0, 1, 0, 0), (1, 0, 0, 1)), ((0, 0, 1, 0), (1, 0, 0, -1))]
    span = lambda l: tuple(int(x_) for x_ in fmpz_mat([list(v) for v in l]).rref()[0].entries()) + (int(fmpz_mat([list(v) for v in l]).rref()[1]),)
    norm = lambda l: tuple(fmpq(x_, span(l)[-1]) for x_ in span(l)[:-1])
    orbL = {norm(l): l for l in lines.values()}
    while True:
        new = dict(orbL)
        for l in list(orbL.values()):
            for w in 'strk': l2 = tuple(mapg(w, v) for v in l); new[norm(l2)] = l2
        if len(new) == len(orbL): break
        orbL = new
    check('orbits of {b=c=0} and {b=c,d=0} = the 6 lines', {str(k) for k in orbL} == {str(norm(l)) for l in L6}, len(orbL))
# ================================================================ stage lines
LINES = {'b=c=0': lambda s, t: (s, 0, 0, t), 'a=d=0': lambda s, t: (0, s, t, 0), 'b=c,d=0': lambda s, t: (s, t, t, 0), 'a=0,b=-c': lambda s, t: (0, s, -s, t), 'c=0,d=a': lambda s, t: (s, t, 0, s), 'b=0,d=-a': lambda s, t: (s, 0, t, -s)}
LINES2 = {'c=0,d=-a': lambda s, t: (s, t, 0, -s), 'b=0,d=a': lambda s, t: (s, 0, t, s)}
KP = {'b=c=0': (0, 0, 0, 0, 1, 1), 'a=d=0': (0, 0, 0, 0, 1, 1), 'b=c,d=0': (0, 0, 0, 0, 1, 1), 'a=0,b=-c': (0, 0, 0, 0, 1, 1), 'c=0,d=a': (0, 0, 0, 0, 1, 1), 'b=0,d=-a': (0, 0, 0, 0, 1, 1)}
KM = {k: (0, 0, 0, 0, 1, -1) for k in KP}
KPL = {'a=b': (1, 0, 0, 1, 1, 0), 'a=-b': (-1, 0, 0, 1, 1, 0), 'a=c': (0, 1, -1, 0, 0, 1), 'a=-c': (0, 1, 1, 0, 0, 1), 'b=d': (0, -1, 1, 0, 0, 1), 'b=-d': (0, -1, -1, 0, 0, 1), 'c=d': (1, 0, 0, -1, 1, 0), 'c=-d': (-1, 0, 0, -1, 1, 0)}
FPL = {'a=b': lambda s, t, r: (s, s, t, r), 'a=-b': lambda s, t, r: (s, -s, t, r), 'a=c': lambda s, t, r: (s, t, s, r), 'a=-c': lambda s, t, r: (s, t, -s, r), 'b=d': lambda s, t, r: (t, s, r, s), 'b=-d': lambda s, t, r: (t, s, r, -s), 'c=d': lambda s, t, r: (t, r, s, s), 'c=-d': lambda s, t, r: (t, r, s, -s)}
P4PTS = [(0, 1, 1, 2), (0, 1, 1, -2), (2, 1, -1, 0), (2, -1, 1, 0)]; P4PTS2 = [(1, 2, 0, -1), (1, -2, 0, -1), (1, 0, 2, 1), (1, 0, -2, 1)]
def stage_lines():
    S = S5(); K3 = fmpz_mpoly_ctx.get(('s', 't', 'r'), 'degrevlex'); s, t, r = K3.gens(); Z3 = K3.from_dict({}); o = lambda f: tuple(x if not isinstance(x, int) else Z3 + x for x in f)
    sub = lambda e, pt: e.compose(*pt, ctx=K3) if e != 0 else Z3
    def kills(rows, v, pt): return all(sum((sub(rw[c], pt)*v[c] for c in range(6) if v[c]), Z3) == 0 for rw in rows)
    ok = all(kills(ROWM.values(), KPL[k], o(FPL[k](s, t, r))) for k in FPL)
    check('8 planes: a constant kernel vector of N_m on each plane, so rank N_m <= 5 there', ok)
    ok = all(kills(ROWP.values(), KP[k], o(LINES[k](s, t))) and kills(ROWM.values(), KM[k], o(LINES[k](s, t))) for k in LINES)
    check('6 lines: Z20 = Z21 (plus) and Z20 = -Z21 (minus) are kernel vectors with lambda = 0', ok)
    F4 = {'b=c,d=0': LINES['b=c,d=0'], 'a=0,b=-c': LINES['a=0,b=-c'], **LINES2}
    ok = all(all(sub(e, o(f(s, t))) == 0 for e in X.psi(X.qmul(st.Y, X.cj(st.sigma(5, st.Y)))) if not isinstance(e, int)) for f in F4.values())
    check('4 lines {b=c,d=0}, {a=0,b=-c}, {c=0,d=-a}, {b=0,d=a}: psi = 0 identically, so rank N_p <= 6', ok)
    gen = {}; ok = True
    for nm, f in {**LINES, **LINES2}.items():
        rk = S.ranks_at(f(7, 19)); gen[nm] = rk; ok = ok and rk[0] + rk[1] == rk[2] and rk[0] <= 6
    check('ranks (N_p, N_m, D) at one general point of each of the 8 lines', ok, gen)
    # a minor of D along a line has degree <= 12*6 + 12 = 84 in the parameter: the largest rank over 85 parameter values is the rank over Q(x)
    ok = all(tuple(max(r[i] for r in L) for i in range(3)) == gen[nm] for nm, f in {**LINES, **LINES2}.items() for L in ([S.ranks_at(f(1, x)) for x in range(85)],))
    check('the same triples are the ranks over Q(x) on each line: maximum over 85 parameter values, more than the degree 84 of any minor', ok)
    r4 = {g: S.ranks_at(g) for g in P4PTS + P4PTS2}
    check('8 points: ranks (N_p, N_m, D)', all(r4[g] == (6, 5, 11) for g in P4PTS) and all(r4[g] == (5, 5, 10) for g in P4PTS2), r4)
    pr = {k: S.ranks_at(f(3, 8, 17)) for k, f in FPL.items()}
    check('one general point of each plane: ranks (7, 5, 12); a general ray: (7, 6, 13)', all(v == (7, 5, 12) for v in pr.values()) and S.ranks_at((3, 8, 17, 29)) == (7, 6, 13))
    # the four points lie on none of the 8 lines and none of the 8 planes
    on = lambda g: any(fmpz_mat([list(g), list(f(1, 0)), list(f(0, 1))]).rank() == 2 for f in {**LINES, **LINES2}.values())
    check('(0,1,1,+-2), (2,+-1,-+1,0) are on none of the 8 lines; (1,+-2,0,-1), (1,0,+-2,1) are on {c=0,d=-a}, {b=0,d=a}; none of the 8 is on a plane', not any(on(g) for g in P4PTS) and all(on(g) for g in P4PTS2) and all(at(PI, g) != 0 for g in P4PTS + P4PTS2))
# ================================================================ stage p4
def stage_p4():
    """The set P4 of section 8 of the note: a = t, b = 1, c = n, d = t m, T = t^2 > 0; off the planes and the 14 special lines; det N_p[E', X] != 0 (F6' F8' != 0); rank N_p < 7."""
    S = S5(); E1, Xc = (1, 5, 9, 13), (0, 2, 4, 5); K3 = fmpz_mpoly_ctx.get(('t', 'm', 'n'), 'degrevlex'); t, m, n = K3.gens(); one = K3.from_dict({(0, 0, 0): 1}); Z3 = K3.from_dict({})
    pt = (t, one, n, t*m); M = [[S.Np[i][c].compose(*pt, ctx=K3) if S.Np[i][c] != 0 else Z3 for c in Xc] for i in E1]
    dt = sum(((-1)**sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4))*M[0][p[0]]*M[1][p[1]]*M[2][p[2]]*M[3][p[3]] for p in itertools.permutations(range(4))), Z3)
    T = t*t; F6 = T*m*(m*m - 1)*(n*n + 1) - n*(n*n - 1)*(m*m + 1)
    F8 = ((n**2 - 1)*(m**2 - 1)*(3*m**4 + 2*m**2 + 3) - 16*m**3*n)*T**2 + (2*(m**2 - 1)*(n**2 - 1)*(m**2 + 1)*(n**2 + 1) + 8*m*n*(m**2 + 1)*(n**2 + 1))*T + (m**2 - 1)*(n**2 - 1)*(3*n**4 + 2*n**2 + 3) - 16*m*n**3
    rest = (T - 1)*(T - n**2)*(T*m**2 - 1)*(T*m**2 - n**2)*(T*(1 + m**2) + 1 + n**2)*F6*F8; q_, r_ = divmod(dt, rest)
    check("det N_p[{1,5,9,13}, X] = const * t^e * planes * N * F6' * F8'  in the chart (F6', F8' as in the earlier partial analysis)", r_ == 0 and dt != 0 and len(q_.to_dict()) == 1 and all(int(x) == 0 for x in list(q_.to_dict())[0][1:]), 'quotient %s' % q_)
    ok = True
    for g in ((2, 1, -1, 0), (-2, 1, -1, 0)):
        d4 = fmpz_mat([[at(S.Np[i][c], g) for c in Xc] for i in E1]).det(); mm, nn, tt = 0, -1, g[0]
        ok = ok and d4 == 0 and int(F8(tt, mm, nn))*int(F6(tt, mm, nn)) == 0
        ker, k = fmpz_mat([[at(S.Np[i][c], g) for c in range(7)] for i in range(16)]).nullspace(); ok = ok and k == 1 and int(ker[6, 0]) == 0 and all(int(ker[c, 0]) != 0 for c in range(6))
    check("the points (2,1,-1,0), (-2,1,-1,0) (= T=4, m=0, n=-1): det E'_X = 0 and the kernel of N_p has lambda = 0; so they are not in P4", ok)
    # the 14 special lines contain the 8 lines
    r = {'0': (0, 1), '1': (1, 1), '-1': (1, -1), 'oo': (1, 0)}; sp = [((1, 0, 0, 0), (0, 0, 0, 1)), ((0, 1, 0, 0), (0, 0, 1, 0))]
    for u in r.values():
        for v in r.values():
            l = ((u[0], 0, 0, u[1]), (0, v[0], v[1], 0)); g = tuple(3*x + 5*y for x, y in zip(*l))
            if at(PI, g) != 0: sp.append(l)
    same = lambda l1, l2: fmpz_mat([list(x) for x in l1 + l2]).rank() == 2
    ok = len(sp) == 14 and all(any(same(l, (f(1, 0), f(0, 1))) for l in sp) for f in {**LINES, **LINES2}.values())
    check('14 special lines (2 + 12 off the planes); the 8 lines are among them', ok, len(sp))
# ================================================================ stage maps: second type and the twelve maps
SG = lambda q: (q[0], q[2], q[1], -q[3])                              # sigma on rays (no factor 2)
LINES_T2 = {**{k: LINES[k] for k in LINES}, 'd=0,b=-c': lambda s, t: (s, t, -t, 0), 'a=0,b=c': lambda s, t: (0, s, s, t)}
def rayq(g): return min(tuple(g), tuple(-x for x in g))
def prim(v):
    g = 0
    for x in v: g = math.gcd(g, x)
    s = next(x for x in v if x); return tuple(x//g*(1 if s > 0 else -1) for x in v)
def linekey(l): a, b = l; return prim([a[i]*b[j] - a[j]*b[i] for i in range(4) for j in range(i + 1, 4)])      # Pluecker coordinates
def mat4(f): c = [f(e) for e in ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))]; return prim([c[j][i] for i in range(4) for j in range(4)])
def mul4(A, B): return prim([sum(A[4*i + k]*B[4*k + j] for k in range(4)) for i in range(4) for j in range(4)])
def tr4(A): return tuple(A[4*j + i] for i in range(4) for j in range(4))
def ap4(A, g): return tuple(sum(A[4*i + j]*g[j] for j in range(4)) for i in range(4))
AXES = [((0, 1, 1, 0), (0, 0, 0, 1)), ((0, 1, -1, 0), (0, 0, 0, 1)), ((0, 1, 0, 1), (0, 0, 1, 0)), ((0, 1, 0, -1), (0, 0, 1, 0)), ((0, 0, 1, 1), (0, 1, 0, 0)), ((0, 0, 1, -1), (0, 1, 0, 0))]
UU = [(1, x, y, z) for x in (1, -1) for y in (1, -1) for z in (1, -1)]; VV = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
RAYS8 = [(1, 1, 0, 0), (1, -1, 0, 0), (1, 0, 1, 0), (1, 0, -1, 0), (0, 1, 0, 1), (0, 1, 0, -1), (0, 0, 1, 1), (0, 0, 1, -1)]
def twelve():
    """{(e, u): (M, M^-1)}: g -> o g obar v carries h = sigma(g) to h = e g ebar u."""
    S0 = mat4(SG); want = {}
    for e, ue in AXES:
        for u in ((1, 0, 0, 0), ue): want[mat4(lambda g: X.qmul(X.qmul(X.qmul(e, g), X.cj(e)), u))] = (e, u)
    out = {}
    for o in UU + VV + [X.qmul((0, 1, 1, 0), q) for q in UU + VV]:
        for v in VV: M = mat4(lambda g: X.qmul(X.qmul(X.qmul(o, g), X.cj(o)), v)); c = mul4(mul4(M, S0), tr4(M)); out.setdefault(want.get(c), M)
    return want, out
def rkD(g, h): return X.rank(X.Dmat(tuple(g), tuple(h)))
def stage_maps():
    G = st.Y; i_, k_ = (0, 1, 0, 0), (0, 0, 0, 1); Gi = X.qmul(G, i_); h2 = X.qmul(SG(G), k_); hi = X.qmul(h2, i_)
    a_, b_ = X.Ucols(G), X.Ucols(Gi); sr = (1, -1, -1); ok = all((b_[r][c] == a_[r][c]*sr[X.OFF[c][0]]) for r in range(27) for c in range(6))
    check('L_(g i)(1_pl) = +- L_g(1_pl): the first six columns for g i and for g agree up to sign', ok)
    check('(g i)(h i)bar = g hbar, and h = sigma(g) k gives h i = +- sigma(g i):  rank D(g, sigma(g) k) = rank D(g i, sigma(g i))', all(x == y for x, y in zip(X.qmul(Gi, X.cj(hi)), X.qmul(G, X.cj(h2)))) and (all(x == y for x, y in zip(hi, SG(Gi))) or all(x == -y for x, y in zip(hi, SG(Gi)))))
    mi = lambda g: X.qmul(g, i_); L1 = {linekey((f(1, 0), f(0, 1))) for f in {**LINES, **LINES2}.values()}; L2 = {linekey((mi(f(1, 0)), mi(f(0, 1)))) for f in LINES_T2.values()}
    check('g -> g i carries the 8 lines and 4 points listed for the second type to those of the first type; it permutes the 8 planes', L1 == L2 and len(L1) == 8 and {rayq(mi(g)) for g in P4PTS2} == {rayq(g) for g in P4PTS} and pull('r', PI) in (PI, -PI))
    r2 = lambda g: rkD(g, X.qmul(SG(g), k_)); R_ = {k: r2(f(7, 19)) for k, f in LINES_T2.items()}
    check('second type, exact ranks of D: general ray 13, planes 12, lines, points', r2((3, 8, 17, 29)) == 13 and all(r2(f(3, 8, 17)) == 12 for f in FPL.values()) and all(v < 13 for v in R_.values()) and [r2(g) for g in P4PTS2] == [11]*4, R_)
    want, T12 = twelve(); check('the 12 maps h = e g ebar u (e = i+-j, i+-k, j+-k;  u = 1 or the unit orthogonal to e) are exactly the conjugates of sigma under g -> o g obar v (o octahedral, v = 1,i,j,k)', len(want) == 12 and None not in T12 and set(T12) == set(want.values()) and len(T12) == 12)
    Id = mat4(lambda g: g); A96 = {mat4(lambda g: X.qmul(X.qmul(X.qmul(o, g), X.cj(o)), v)) for o in UU + VV + [X.qmul((0, 1, 1, 0), q) for q in UU + VV] for v in VV}
    inv = {A for A in A96 if A != Id and mul4(A, A) == Id}; V15 = {mat4(lambda g: X.qmul(X.qmul(v, g), w)) for v in VV for w in VV} - {Id}
    check('the maps g -> o g obar v are 96; exactly 27 of them are involutions on rays: the 15 maps v1 g v2 and the 12 maps above', len(A96) == 96 and len(inv) == 27 and len(V15) == 15 and inv == V15 | set(want) and not V15 & set(want))
    # conjugation by an octahedral ray o: R_o e_j = s_j e_pi(j);  L_(o g obar)(R_o Z R_o^T) = S_o L_g(Z) with a signed permutation S_o of the 27 rows that does not depend on g; psi goes with the same S_o
    lift = lambda v: [x if not isinstance(x, int) else ZERO + x for x in v]; ID = [('S%d' % al, i, j) for al in (2, 3, 4) for i in range(3) for j in range(i, 3)] + [('M', i, j) for i in range(3) for j in range(3)]; ok = True
    U0 = [lift(r) for r in X.Ucols(G)]; p0 = lift(X.psi(G))
    for o in ((1, 1, 0, 0), (1, 1, 1, 1)):
        Ro = Rint(o); pi = [next(i for i in range(3) if Ro[i][j]) for j in range(3)]; sj = [Ro[pi[j]][j] for j in range(3)]; ep = 1 if (pi[0] - pi[1]) % 3 == 2 and (pi[1] - pi[2]) % 3 == 2 else -1; f = X.nrm(o)**6
        row = {}
        for r, (nm, i, j) in enumerate(ID): x, y = pi[i], pi[j]; row[r] = (ID.index((nm, x, y) if nm == 'M' or x <= y else (nm, y, x)), sj[i]*sj[j]*(ep if nm == 'M' else 1))
        Go = X.qmul(X.qmul(o, G), X.cj(o)); U1 = [lift(r) for r in X.Ucols(Go)]; p1 = lift(X.psi(Go))
        ok = ok and all(p1[row[r][0]] == p0[r]*(f*row[r][1]) for r in range(27)) and all(U1[row[r][0]][X.OFF.index((pi[p], pi[l]))]*(sj[p]*sj[l]) == U0[r][c]*(f*row[r][1]) for r in range(27) for c, (p, l) in enumerate(X.OFF))
    gr = {canon((1, 0, 0, 0))}
    while True:
        new = gr | {canon(X.qmul(o, q)) for o in ((1, 1, 0, 0), (1, 1, 1, 1)) for q in gr}
        if new == gr: break
        gr = new
    ok2 = gr == {canon(q) for q in UU + VV} | {canon(X.qmul((0, 1, 1, 0), q)) for q in UU + VV}
    check('g, h -> o g obar, o h obar changes D only by signed permutations of rows and columns (polynomial identities for o = 1+i, 1+i+j+k, which generate the 24 octahedral rays): rank D is invariant', ok and ok2)
    rnd = random.Random(5); S0 = mat4(SG); ok = True; tests = [f(3, 5) for f in {**LINES, **LINES2}.values()] + P4PTS + P4PTS2 + [f(2, 3, 7) for f in FPL.values()] + [tuple(rnd.randint(-9, 9) for _ in range(4)) for _ in range(12)]
    for (e, u), M in T12.items():
        for g in tests:
            if any(g): g1, h1 = ap4(M, g), ap4(M, SG(g)); h0 = X.qmul(X.qmul(X.qmul(e, g1), X.cj(e)), u); ok = ok and prim(h0) == prim(h1) and rkD(g1, h1) == rkD(g, SG(g))
    check('for each of the 12 maps the rank of D agrees with the transported representative at %d integer rays (lines, points, planes, random)' % len(tests), ok)
    ok = all({prim(ap4(M, g)) for g in RAYS8} == {prim(X.qmul(e, c)) for c in UU} for (e, u), M in T12.items()) and all({prim(X.qmul(X.qmul(o, c), X.cj(o))) for c in UU} == {prim(c) for c in UU} for o in RAYS8)
    check('the 8 rays of the representative go to the 8 rays e U of each map; octahedral conjugation permutes the eight labels', ok)
# ================================================================ stage modp (consistency only)
def stage_modp(primes=(11, 13, 17, 19, 23, 29)):
    import numpy as np
    def pts(p):
        r = np.arange(p); L = [np.array([[0, 0, 0, 1]]), np.stack([0*r, 0*r, 0*r + 1, r], 1)]; x, y = np.meshgrid(r, r, indexing='ij'); L.append(np.stack([0*x, 0*x + 1, x, y], -1).reshape(-1, 4))
        x, y, z = np.meshgrid(r, r, r, indexing='ij'); L.append(np.stack([0*x + 1, x, y, z], -1).reshape(-1, 4)); return np.concatenate(L).astype(np.int64)
    def brank(A, p):
        A = A % p; n, r, c = A.shape; rk = np.zeros(n, dtype=np.int64); inv = np.array([pow(x, -1, p) if x else 0 for x in range(p)]); idx = np.arange(n)
        for j in range(c):
            mask = (np.arange(r)[None, :] >= rk[:, None]) & (A[:, :, j] != 0); has = mask.any(1); h = idx[has]
            if not len(h): continue
            pv = mask.argmax(1)[has]; k = rk[has]; tmp = A[h, pv].copy(); A[h, pv] = A[h, k]; tmp = tmp*inv[tmp[:, j]][:, None] % p; A[h, k] = tmp
            f = A[h][:, :, j].copy(); f[np.arange(len(h)), k] = 0; A[h] = (A[h] - f[:, :, None]*tmp[:, None, :]) % p; rk[has] += 1
        return rk
    for p in primes:
        G = pts(p); G = G[(G*G).sum(1) % p != 0]; a, b, c, d = G.T; post = lambda v: v % p; z = lambda v: v % p == 0
        g = (a, b, c, d); h = (a, c, b, (-d) % p); gh = tuple(v % p for v in X.qmul(g, X.cj(h)))
        def U(q): Lm = X.Lmap_s(q, post); return [[np.broadcast_to(np.asarray(rw[k]) % p, a.shape) for k in X.OFFIDX] for rw in Lm]
        Lk = X.Lmap_s(gh, post); ps = [np.broadcast_to((np.asarray(rw[0]) + rw[4] + rw[8]) % p, a.shape) for rw in Lk]; Ug, Uh = U(g), U(h)
        D = np.stack([np.stack(Ug[r] + Uh[r] + [ps[r]], -1) for r in range(27)], 1); rk = np.concatenate([brank(D[i:i + 40000], p) for i in range(0, len(D), 40000)])
        plane = z(a - b) | z(a + b) | z(a - c) | z(a + c) | z(b - d) | z(b + d) | z(c - d) | z(c + d)
        line = (z(b) & z(c)) | (z(a) & z(d)) | (z(b - c) & z(d)) | (z(a) & z(b + c)) | (z(c) & (z(d - a) | z(d + a))) | (z(b) & (z(d - a) | z(d + a)))
        point = (z(a) & z(b - c) & (z(d - 2*b) | z(d + 2*b))) | (z(d) & z(b + c) & (z(a - 2*b) | z(a + 2*b)))
        pred = plane | line | point
        check('F_%d: rank D(g, sigma g) < 13 exactly on planes, lines, points (all %d rays with N != 0; D built directly, not from the rows above)' % (p, len(G)), bool(((rk < 13) == pred).all()), '%d rays, %d off the planes' % (pred.sum(), (pred & ~plane).sum()))
# ================================================================ PART B: is there a law at all?   labels: 8 rays U = (1,+-1,+-1,+-1), g and h = sigma(g) (or sigma(g) k)
PM = ((0, 1, 0), (1, 0, 0), (0, 0, -1))                              # rotation by 180 degrees about e = i + j:  R_(sigma q) = P R_q P
def mm(A, B): return [[sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
def tr_(A): return [[A[j][i] for j in range(3)] for i in range(3)]
def Rint(c): M = X.Mof(c); n = X.nrm(c); return [[M[i][j]//n for j in range(3)] for i in range(3)]
def cls(c): return 'al' if Rint(c)[1][0] else 'be'                    # al: entries at (1,0),(2,1),(0,2);  be: at (0,1),(1,2),(2,0)
def gam(M): T_ = tr_(M); return [M, T_, mm(mm(PM, M), PM), mm(mm(PM, T_), PM)]
N1, N2_ = (1, 2, 0), (2, 0, 1)
def Pi_(M, i, p): return M[N1[i]][N2_[p]]*M[N2_[i]][N1[p]]
F12 = {'a1': (1, lambda M, n: M[0][0] + M[1][1]), 'a4': (1, lambda M, n: M[0][2] + M[2][0] - M[1][2] - M[2][1]),
       'c1': (2, lambda M, n: Pi_(M, 0, 0) + Pi_(M, 1, 1)), 'c2': (2, lambda M, n: Pi_(M, 2, 2)), 'c3': (2, lambda M, n: Pi_(M, 0, 1) + Pi_(M, 1, 0)),
       'c4': (2, lambda M, n: Pi_(M, 0, 2) + Pi_(M, 2, 0) - Pi_(M, 1, 2) - Pi_(M, 2, 1)),
       'f1': (2, lambda M, n: M[2][2]*M[2][2] + n*M[2][2]), 'f2': (2, lambda M, n: M[0][0]*M[0][0] + M[1][1]*M[1][1] - 2*M[2][2]*M[2][2]),
       'f3': (2, lambda M, n: n*(M[0][1] + M[1][0]) - n*n + M[2][2]*M[2][2]),
       'e1': (2, lambda M, n: M[2][0]*M[2][1]), 'e2': (2, lambda M, n: M[0][1]*M[0][2] - M[1][2]*M[1][0]), 'e3': (2, lambda M, n: M[1][1]*M[1][2] - M[0][2]*M[0][0])}
CL = ['Z01', 'Z02', 'Z10', 'Z12', 'Z20', 'Z21', 'al', 'be']; RHSL = {k: 0 for k in F12}; RHSL['c2'] = 1; RHSL['c3'] = -2
def lawrows(M, n):
    """the reduced system: row . (Z01, Z02, Z10, Z12, Z20, Z21, al, be) = RHSL * n^2  (rows a1, a4: = 0), M = n R_g."""
    s = [[M[i][j]*M[i][j] for j in range(3)] for i in range(3)]; Pi = [[Pi_(M, i, p) for p in range(3)] for i in range(3)]; n2 = n*n; E = {}
    E['a1'] = dict(Z10=M[0][1], Z20=M[0][2], Z01=M[1][0], Z21=M[1][2])
    E['a4'] = dict(Z02=M[0][0] - M[1][0], Z12=M[0][1] - M[1][1], Z10=M[2][1], Z20=M[2][2], Z01=-M[2][0], Z21=-M[2][2])
    E['c1'] = dict(Z10=Pi[0][1], Z20=Pi[0][2], Z01=Pi[1][0], Z21=Pi[1][2]); E['c2'] = dict(Z02=Pi[2][0], Z12=Pi[2][1])
    E['c3'] = dict(Z01=Pi[0][0], Z21=Pi[0][2], Z10=Pi[1][1], Z20=Pi[1][2])
    E['c4'] = dict(Z02=Pi[0][0] - Pi[1][0], Z12=Pi[0][1] - Pi[1][1], Z10=Pi[2][1], Z20=Pi[2][2], Z01=-Pi[2][0], Z21=-Pi[2][2])
    E['f1'] = dict(Z02=n*M[2][0], Z12=n*M[2][1], al=s[2][0], be=s[2][1])
    E['f2'] = dict(al=s[0][1] + s[1][2] - 2*s[2][0], be=s[0][2] + s[1][0] - 2*s[2][1])
    E['f3'] = dict(Z01=n*M[0][0], Z21=n*M[0][2], Z10=n*M[1][1], Z20=n*M[1][2], al=s[2][0] - n2, be=s[2][1] - n2)
    E['e1'] = dict(Z02=M[2][2]*M[2][1], Z12=M[2][2]*M[2][0], al=M[0][0]*M[1][0], be=M[0][1]*M[1][1])
    E['e2'] = dict(Z10=M[0][2]*M[0][0], Z20=M[0][0]*M[0][1], Z01=-M[1][1]*M[1][2], Z21=-M[1][0]*M[1][1], al=M[1][1]*M[2][1] - M[2][2]*M[0][2], be=M[1][2]*M[2][2] - M[2][0]*M[0][0])
    E['e3'] = dict(Z10=M[1][2]*M[1][0], Z20=M[1][0]*M[1][1], Z01=-M[0][1]*M[0][2], Z21=-M[0][0]*M[0][1], al=M[1][2]*M[2][2] - M[2][1]*M[0][1], be=M[1][0]*M[2][0] - M[2][2]*M[0][2])
    return E
def match_row(f, row):
    """constant t with  sum of f over the Gamma-orbit of g c = t * row . (coefficients of c)  for all c in U, provided f has zero sum on the old rays; else None."""
    Mg, Ng = X.Mof(st.Y), X.nrm(st.Y); kap = None
    if any(f(Rint(c), 1) for c in ((0, 1, 0, 0), (0, 0, 1, 0))) or sum(f(m, 1) for m in gam(Rint((1, 1, 1, 1)))): return None
    for c in UU:
        Rc = Rint(c); S = sum((f(m, Ng) for m in gam(mm(Mg, Rc))), ZERO); co = dict(Z01=Rc[0][1], Z02=Rc[0][2], Z10=Rc[1][0], Z12=Rc[1][2], Z20=Rc[2][0], Z21=Rc[2][1], al=int(cls(c) == 'al'), be=int(cls(c) == 'be'))
        want = sum((row.get(x, 0)*co[x] for x in co if co[x]), ZERO); qs = [t for t in (1, 2, 4) if S == t*want]
        if want == 0 and S == 0: continue
        if not qs or (kap is not None and kap != qs[0]): return None
        kap = qs[0]
    return kap
_LR = []
def LR():
    if not _LR: E = lawrows(X.Mof(st.Y), X.nrm(st.Y)); _LR.append({k: [E[k].get(c, ZERO) if not isinstance(E[k].get(c, ZERO), int) else ZERO for c in CL] for k in E})
    return _LR[0]
def haar(e):
    """exact mean over the unit sphere S^3 of a homogeneous polynomial of even degree (sum of monomial moments prod (m_i-1)!! / (4*6*...))."""
    tot = Fraction(0)
    for m, v in D_(e).items():
        if any(x % 2 for x in m): continue
        num = 1
        for x in m:
            for t in range(x - 1, 0, -2): num *= t
        den = 1
        for t in range(sum(m)//2): den *= 4 + 2*t
        tot += Fraction(v*num, den)
    return tot
def poly_ones(M): return [[(x if not isinstance(x, int) else ZERO + x) for x in r] for r in M]
def reduced_consistent(g):
    E = lawrows(X.Mof(g), X.nrm(g)); n2 = X.nrm(g)**2; A = [[E[k].get(c, 0) for c in CL] for k in E]; b = [RHSL[k]*n2 for k in E]; r0 = fmpz_mat(A).rank(); return fmpz_mat([a + [x] for a, x in zip(A, b)]).rank() == r0
_H6 = []
def H6int():
    """the 84 Haar moments of degree 6 times their common denominator."""
    if not _H6:
        h = [haar(CTX.from_dict({m: 1})) for m in M6]; den = 1
        for x in h: den = den*x.denominator//math.gcd(den, x.denominator)
        _H6.extend(int(x*den) for x in h)
    return _H6
PSIRAYS = [(1, 1, 1, 2), (1, 2, -2, 2), (2, 2, 2, 1), (3, 3, 3, -2), (1, -1, -1, 2), (2, 1, -1, 1)]
def lin_functionals(g, kpsi=1):
    """for h = sigma(g) and weights w(x,y) = p(x,y)/|x ybar|^6 on the 100 addresses: the 27 numbers  const * [(1 + A) L_g(Zbar) + pbar(g,h) psi],  Zbar, pbar the averages over transposition and sigma.  Rows of length 101, last entry 0."""
    S = S5(); Ai = [[int(S.A[r, c]) for c in range(27)] for r in range(27)]; h = SG(g); lab = UU + [g, h]; key = [prim(c) for c in UU]; su = [key.index(prim(SG(c))) for c in UU]
    U = X.Ucols(g); PU = [[U[r][k] + sum(Ai[r][q]*U[q][k] for q in range(27) if Ai[r][q]) for k in range(6)] for r in range(27)]; pk = X.psi(X.qmul(g, X.cj(h))); out = []
    for r in range(27):
        v = [0]*101
        for ci, c in enumerate(UU):
            Rc = Rint(c); co = 32*sum(PU[r][k]*Rc[j][i] for k, (i, j) in enumerate(X.OFF))
            for x, y in ((8, ci), (ci, 8), (9, su[ci]), (su[ci], 9)): v[10*x + y] += co
        for x, y in ((8, 9), (9, 8)): v[10*x + y] += kpsi*pk[r]
        out.append(v)
    return out, lab
def lin_in_span(g, kpsi=1):
    F_, lab = lin_functionals(g, kpsi); q = [X.qmul(x, X.cj(y)) for x in lab for y in lab]; A = [[z[0]**m[0]*z[1]**m[1]*z[2]**m[2]*z[3]**m[3] for z in q] + [t] for m, t in zip(M6, H6int())]
    r0 = fmpz_mat(A).rank(); return fmpz_mat(A + F_).rank() == r0
def stage_lawlin():
    """from the 84 sextic equations with 100 free weights (signed, not symmetric) to  (1 + A) L_g(Zbar) + pbar(g,h) psi = 0,  that is N_p (Zbar, pbar(g,h)) = 0 up to positive column scalings.
    The first two checks prove it: sum p(x,y) psi(x ybar) = 0 and the terms are L_g(Z_g), L_h(Z_h), p(g,h) psi(g hbar); L_h = A L_g after averaging is in stage rows.  The third check repeats it from the raw equations."""
    G = st.Y; lift = lambda v: [x if not isinstance(x, int) else ZERO + x for x in v]; ps = lift(X.psi(G)); U = [lift(r) for r in X.Ucols(G)]
    check('27 sextic forms psi_r(q): zero at the 12 Hurwitz rays, mean zero on the sphere', all(x == 0 for t in UU + VV for x in X.psi(t)) and all(haar(p) == 0 for p in ps) and any(p != 0 for p in ps))
    check('psi(qbar) = psi(q);  psi(g cbar) = 64 L_g(R_c^T) for the eight labels c (polynomial identities in g)', lift(X.psi(X.cj(G))) == ps and all(lift(X.psi(X.qmul(G, X.cj(c)))) == [sum((U[r][k]*(64*Rint(c)[j][i]) for k, (i, j) in enumerate(X.OFF) if Rint(c)[j][i]), ZERO) for r in range(27)] for c in UU))
    rnd = random.Random(12); T = [tuple(rnd.randint(-7, 7) for _ in range(4)) for _ in range(8)] + [(1, 2, 0, -1), (0, 1, 1, 2), (1, 1, 2, 5), (1, 1, 0, 0), (1, 1, 1, 1)] + PSIRAYS
    check('the 27 relations lie in the span of the 84 moment equations (right side included) at %d integer rays' % len(T), all(lin_in_span(g) for g in T), 'the last %d have kernel vectors of N_p with psi-part, so sign and size of the psi term matter there' % len(PSIRAYS))
def stage_lawsys():
    """the quartic moment equations of <q,e>^2 mu, averaged over Gamma = {q, qbar, sigma q, sigma qbar}, give the 12 x 8 system lawrows."""
    G = st.Y; Mg = X.Mof(G); Ng = X.nrm(G); e = (0, 1, 1, 0); dot = lambda p, q: sum(x*y for x, y in zip(p, q))
    check('<g hbar, e> = 0 for h = sigma(g) and for h = sigma(g) k', all(dot(X.qmul(G, X.cj(h)), e) == 0 for h in ((ga, gc, gb, -gd), X.qmul((ga, gc, gb, -gd), (0, 0, 0, 1)))))
    sg = lambda q: (q[0], q[2], q[1], -q[3])
    ok = X.Mof(sg(G)) == mm(mm(PM, Mg), PM) or all(X.Mof(sg(G))[i][j] == mm(mm(PM, Mg), PM)[i][j] for i in range(3) for j in range(3))
    check('R_(sigma q) = P R_q P;  <q,e>^2 is invariant under q -> qbar and sigma', ok and dot(sg(G), e)**2 == dot(G, e)**2 == dot(X.cj(G), e)**2)
    Ue = [c for c in UU if dot(c, e)]; ray = lambda g: min(tuple(g), tuple(-x for x in g)); orb = {ray(x) for c in Ue[:1] for x in (c, X.cj(c), sg(c), sg(X.cj(c)))}
    check('Hurwitz rays with <c,e> != 0: i, j and the four rays (1,s,s,r), one orbit of Gamma (it contains (1,1,1,1))', (1, 1, 1, 1) in Ue and [c for c in VV if dot(c, e)] == [(0, 1, 0, 0), (0, 0, 1, 0)] and orb == {ray(c) for c in Ue} and len(Ue) == 4)
    rows = lawrows(Mg, Ng); bad = []; ratio = {}
    for k, (dg, f) in F12.items():
        kap = match_row(f, rows[k])
        if kap is None: bad.append(k); continue
        F_ = f(Mg, Ng)*(Ng if dg == 1 else 1); ratio[k] = haar((gb + gc)**2*F_)/2/kap
    check('12 invariant quartic functions: zero on i, j, orbit sum zero on the four rays, value on the orbit of g c = const * row (8 choices of c, polynomial identities)', not bad, bad)
    t = ratio['c2']; check('their integrals against <q,e>^2/|e|^2 are  t * (0,..,1 [c2], -2 [c3], ..,0),  t != 0', t != 0 and all(ratio[k] == t*RHSL[k] for k in ratio), 't = %s' % t)
    # compare with the full 35 quartic equations, no averaging
    M4 = [(a, b, c, 4 - a - b - c) for a in range(5) for b in range(5 - a) for c in range(5 - a - b)]; H4 = [haar((gb + gc)**2*CTX.from_dict({m: 1}))/2 for m in M4]; den = 1
    for x in H4: den = den*x.denominator//math.gcd(den, x.denominator)
    def full(g):
        pts = [(0, 1, 0, 0), (0, 0, 1, 0)] + UU
        for x in (g, sg(g)):
            for c in UU: q = X.qmul(x, c); pts += [q, X.cj(q)]
        pts = [q for q in pts if q[1] + q[2]]; A = [[q[0]**m[0]*q[1]**m[1]*q[2]**m[2]*q[3]**m[3] for q in pts] for m in M4]; r0 = fmpz_mat(A).rank(); return fmpz_mat([r + [int(h*den)] for r, h in zip(A, H4)]).rank() == r0
    rnd = random.Random(9); tests = RAYS8 + UU + VV + P4PTS + P4PTS2 + [tuple(rnd.randint(-5, 5) for _ in range(4)) for _ in range(250)]; tests = [g for g in tests if any(g)]; bad = [g for g in tests if full(g) != reduced_consistent(g)]
    check('reduced system and the full 35-equation quartic system agree at %d integer rays; solvable at the 8 rays' % len(tests), not bad and all(reduced_consistent(g) for g in RAYS8), bad)
    # equivariance
    CSL = {w: dict(CS[w], al=('be' if w == 's' else 'al', 1), be=('al' if w == 's' else 'be', 1)) for w in 'strk'}; L = LR(); ep = {}
    for k in L:
        for w in 'strk':
            e0 = None; ok = True
            for c in CL:
                tgt, s_ = CSL[w][c]; im = pull(w, L[k][CL.index(tgt)])*s_; el = L[k][CL.index(c)]
                if im == 0 and el == 0: continue
                e1 = 1 if im == el else (-1 if im == -el else None); ok = ok and e1 is not None and e0 in (None, e1); e0 = e1
            ep[(k, w)] = e0 if ok else None
    check('the reduced system is equivariant under sigma, tau1, rho, kappa; the right side is invariant', all(v is not None for v in ep.values()) and all(ep[(k, w)] == 1 for k in ('c2', 'c3') for w in 'strk'))
# ---------------------------------------------------------------- planes
def read_law(fn=os.path.join(HERE, 'cert_law.txt')):
    out = {}; cur = None
    for ln in open(fn):
        ln = ln.strip()
        if not ln or ln.startswith('#'): continue
        if ln.startswith('['): nm, rest = ln[1:].split(']'); cur = out[nm] = dict(mult=int(rest.split(';')[0].split()[1]), y={})
        else: p = ln.split(); cur['y'].setdefault(p[0], {})[tuple(int(x) for x in p[1:4])] = int(p[4])
    return out
def verify_law(ce, target, K3, L3, rhs=RHSL):
    y = {k: K3.from_dict(v) for k, v in ce['y'].items()}; Z3 = K3.from_dict({}); s = [sum((y[k]*L3[k][j] for k in y), Z3) for j in range(8)]
    return ce['mult'] != 0 and all(x == 0 for x in s) and sum((y[k]*rhs[k] for k in y if rhs[k]), Z3) == ce['mult']*target
def lawplane_data():
    K3 = fmpz_mpoly_ctx.get(('a', 'c', 'd'), 'degrevlex'); a, c, d = K3.gens(); Z3 = K3.from_dict({}); rs = lambda e: e.compose(a, a, c, d, ctx=K3) if e != 0 else Z3
    n = 2*a*a + c*c + d*d; return K3, {k: [rs(e) for e in r] for k, r in LR().items()}, {'P1': n**4*c*d*(c**2 - d**2), 'P2': n**3*a*c**3*(a**2 - c**2), 'P4': n**4*a**2*(c**2 - d**2)}
PLN = {'a=b': lambda u, v, t: (u, u, v, t), 'a=-b': lambda u, v, t: (u, -u, v, t), 'a=c': lambda u, v, t: (u, v, u, t), 'a=-c': lambda u, v, t: (u, v, -u, t), 'b=d': lambda u, v, t: (v, u, t, u), 'b=-d': lambda u, v, t: (v, u, t, -u), 'c=d': lambda u, v, t: (v, t, u, u), 'c=-d': lambda u, v, t: (v, t, u, -u)}
def allwords(n=3):
    for l in range(n + 1): yield from itertools.product('strk', repeat=l)
def stage_lawplanes():
    K3, L3, TG = lawplane_data(); C = read_law()
    for nm in ('P1', 'P2', 'P4'):
        ce = C[nm]; check('plane a = b, certificate %s: a solution at (a,a,c,d) forces %s = 0' % (nm, {'P1': 'c d (c^2-d^2)', 'P2': 'a c^3 (a^2-c^2)', 'P4': 'a^2 (c^2-d^2)'}[nm]), verify_law(ce, TG[nm], K3, L3), 'multiplier %d, %d coefficients, max %d' % (ce['mult'], sum(len(v) for v in ce['y'].values()), max(abs(x) for v in ce['y'].values() for x in v.values())))
    ok = True; tg = {'P1': lambda a, c, d, n: n**4*c*d*(c*c - d*d), 'P2': lambda a, c, d, n: n**3*a*c**3*(a*a - c*c), 'P4': lambda a, c, d, n: n**4*a*a*(c*c - d*d)}; dg = 0
    for nm, ce in C.items(): dg = max([dg] + [sum(m) + (2 if k in ('a1', 'a4') else 4) for k in ce['y'] for m in ce['y'][k]] + [12])
    for c in range(-8, dg - 7):
        for d in range(-8, dg - 7):
            n = 2 + c*c + d*d; E = lawrows([[2 - c*c - d*d, 2*(c - d), 2*(d + c)], [2*(c + d), c*c - d*d, 2*(c*d - 1)], [2*(d - c), 2*(c*d + 1), d*d - c*c]], n)
            for nm, ce in C.items():
                yv = {k: sum(v*c**m[1]*d**m[2] for m, v in f.items()) for k, f in ce['y'].items()}
                ok = ok and all(sum(yv[k]*E[k].get(x, 0) for k in yv) == 0 for x in CL) and sum(yv[k]*RHSL[k] for k in yv) == ce['mult']*tg[nm](1, c, d, n)
    check('the three certificates again, integers only: a = 1 and all (c,d) in a %d x %d grid, more points than the degree %d in each variable' % (dg + 1, dg + 1, dg), ok)
    # the common zeros: a = 0: (0,0,c,d) with cd(c^2-d^2)=0;  a != 0: c^2 = d^2 and (c = 0 or c^2 = a^2)
    Z = [(0, 0, 1, 0), (0, 0, 0, 1), (0, 0, 1, 1), (0, 0, 1, -1), (1, 1, 0, 0)] + [(1, 1, x, y) for x in (1, -1) for y in (1, -1)]
    f = {g: reduced_consistent(g) for g in Z}; check('of the 9 common zeros only (1,1,0,0), (0,0,1,1), (0,0,1,-1) are solvable, the other six are Hurwitz rays', {g for g in Z if f[g]} == {(1, 1, 0, 0), (0, 0, 1, 1), (0, 0, 1, -1)} and all(g in UU or g in VV for g in Z if not f[g]))
    rnd = random.Random(3); got = set()
    for w in allwords():
        for nm, pf in PLN.items():
            ok = True
            for _ in range(5):
                g = pf(*(rnd.randint(2, 10**6) for _ in range(3)))
                for x in w: g = mapg(x, g)
                ok = ok and g[0] == g[1]
            if ok: got.add(nm)
    ray = lambda g: min(tuple(g), tuple(-x for x in g)); R8 = {ray(g) for g in RAYS8}
    check('the 8 planes form one orbit under sigma, tau1, rho, kappa, and the 8 rays are permuted', got == set(PLN) and all({ray(mapg(w, g)) for g in RAYS8} == R8 for w in 'strk'))
# ---------------------------------------------------------------- lines and points
def lawline(pt):
    """Hermite form over Q[x] of [A | b] along a line of rays; returns (rank A, generator F with (0,..,0 | F) in the row module)."""
    L = LR()
    def ev(e):
        s = fmpq_poly([0])
        for m, v in D_(e).items():
            t = fmpq_poly([v])
            for i in range(4):
                if m[i]: t = t*pt[i]**m[i]
            s = s + t
        return s
    M = [[ev(e) for e in L[k]] + [fmpq_poly([RHSL[k]])] for k in L]; r = 0
    for j in range(9):
        while True:
            nz = [i for i in range(r, len(M)) if M[i][j] != 0]
            if not nz: break
            pr = min(nz, key=lambda i: M[i][j].degree()); M[r], M[pr] = M[pr], M[r]; done = True
            for i in range(r + 1, len(M)):
                if M[i][j] != 0:
                    q = divmod(M[i][j], M[r][j])[0]; M[i] = [u - q*w for u, w in zip(M[i], M[r])]; done = done and M[i][j] == 0
            if done: r += 1; break
        if j == 7: rA = r
    return rA, (M[r - 1][8] if r > rA else fmpq_poly([0]))
def stage_lawlines():
    x, o, z = fmpq_poly([0, 1]), fmpq_poly([1]), fmpq_poly([0])
    for nm, pt, end in (('b = c = 0: (1,0,0,x)', (o, z, z, x), (0, 0, 0, 1)), ('b = c, d = 0: (1,x,x,0)', (o, x, x, z), (0, 1, 1, 0)), ('c = 0, d = -a: (1,x,0,-1)', (o, x, z, -o), (0, 1, 0, 0))):
        rA, F = lawline(pt); check('line %s: a nonzero constant lies in the ideal, so no solution for any x; none at the end point %s' % (nm, end), F != 0 and F.degree() == 0 and not reduced_consistent(end), 'rank A = %d, F = %s' % (rA, F))
    # the same by hand: rows c2, f1, f2, e1 involve only Z02, Z12, al, be;  on the three lines they contain only X = Z02 - Z12 and Y = al + be
    K2 = fmpz_mpoly_ctx.get(('s', 't'), 'degrevlex'); s, t = K2.gens(); z2 = K2.from_dict({}); L = LR(); n2 = lambda p: sum((q*q for q in p), z2)
    def four(p): return {k: [e.compose(*p, ctx=K2) if e != 0 else z2 for e in L[k]] for k in ('c2', 'f1', 'f2', 'e1')}
    ok = all(all(e == 0 for i, e in enumerate(L[k]) if CL[i] in ('Z01', 'Z10', 'Z20', 'Z21')) for k in ('c2', 'f1', 'f2', 'e1')); check('rows c2, f1, f2, e1 do not involve Z01, Z10, Z20, Z21', ok)
    check('line (s,0,0,t): row c2 reads 0 = N^2', all(e == 0 for e in four((s, z2, z2, t))['c2']))
    for nm, p, c2x, f2y, e1x, e1y, w2_ in (('(s,t,t,0)', (s, t, t, z2), 2*s**3*t, 4*t*t*(t*t - s*s), 2*s*t*(s*s - 2*t*t), 2*s*s*t*t, 3*s*s - 2*t*t), ('(s,t,0,-s)', (s, t, z2, -s), 2*s*t**3, 4*s*s*(s*s - t*t), 2*s*t*(2*s*s - t*t), -2*s*s*t*t, 2*s*s - 3*t*t)):
        F_ = four(p); nn = n2(p); ix = [CL.index(c) for c in ('Z02', 'Z12', 'al', 'be')]; V = {k: [F_[k][i] for i in ix] for k in F_}
        ok = V == {'c2': [c2x, -c2x, z2, z2], 'f1': [-2*s*t*nn, 2*s*t*nn, 4*s*s*t*t, 4*s*s*t*t], 'f2': [z2, z2, f2y, f2y], 'e1': [e1x, -e1x, e1y, e1y]}
        D1 = V['e1'][2]*V['f1'][0] - V['f1'][2]*V['e1'][0]; ok = ok and D1 in (4*s**3*t**3*w2_, -4*s**3*t**3*w2_)
        check('line %s, X = Z02 - Z12, Y = al + be:  c2: %s X = N^2;  f1: N X = 2 s t Y;  f2: (s^2 - t^2) Y = 0;  f1, e1: (%s) Y = 0:  contradiction' % (nm, c2x, w2_), ok)
    E_ = lawrows(X.Mof((0, 1, 1, 2)), 6); four_ = {k: {c: v for c, v in E_[k].items() if v} for k in ('c2', 'f1', 'f2')}
    check('point (0,1,1,2): c2: -16 (Z02 + Z12) = 36;  f1: 24 (Z02 + Z12) + 16 (al + be) = 0;  f2: -12 (al + be) = 0:  contradiction', four_ == {'c2': dict(Z02=-16, Z12=-16), 'f1': dict(Z02=24, Z12=24, al=16, be=16), 'f2': dict(al=-12, be=-12)} and not reduced_consistent((0, 1, 1, 2)))
    rA, F = lawline((o, x, z, z)); check('positive control: on (1,x,0,0) the generator is const * (x^2 - 1), the two solvable rays', F.degree() == 2 and F(1) == 0 and F(-1) == 0, 'F = %s' % F)
    check('no solution at the 12 Hurwitz rays', not any(reduced_consistent(g) for g in UU + VV))
    norm = linekey
    reps = [((1, 0, 0, 0), (0, 0, 0, 1)), ((1, 0, 0, 0), (0, 1, 1, 0)), ((0, 1, 0, 0), (1, 0, 0, -1))]; orb = {norm(l): l for l in reps}
    while True:
        new = dict(orb)
        for l in list(orb.values()):
            for w in 'strk': l2 = tuple(mapg(w, v) for v in l); new[norm(l2)] = l2
        if len(new) == len(orb): break
        orb = new
    check('the 8 lines of part A lie in the orbits of these three lines', all(norm((f(1, 0), f(0, 1))) in orb for f in {**LINES, **LINES2}.values()), '%d lines in the orbits' % len(orb))
    orb = {canon((0, 1, 1, 2))}
    while True:
        new = {canon(mapg(w, g)) for w in 'strk' for g in orb} | orb
        if new == orb: break
        orb = new
    check('the 4 points (0,1,1,+-2), (2,+-1,-+1,0) of part A lie in the orbit of (0,1,1,2)', {canon(g) for g in P4PTS} <= orb, len(orb))
# ---------------------------------------------------------------- the generic case
def permM(M): return sum((M[0][p[0]]*M[1][p[1]]*M[2][p[2]] for p in itertools.permutations(range(3))), ZERO*0 if not isinstance(M[0][0], int) else 0)
def stage_lawoff():
    """Z_g = 0 and p(g,h) = 0: the four families of equations used in the hand argument."""
    G = st.Y; Mg = poly_ones(X.Mof(G)); n = X.nrm(G); Mh = mm(mm(PM, Mg), PM); T12 = UU + VV
    Ai = lambda M, i: M[i][0]*M[i][1]*M[i][2]; Bij = lambda M, i, j: sum((M[i][k]*M[j][N1[k]]*M[j][N2_[k]] for k in range(3)), ZERO*0 if not isinstance(M[0][0], int) else 0)
    clA = [c for c in UU if cls(c) == 'be']; clB = [c for c in UU if cls(c) == 'al']                  # right factor c^-1: column p of R_g R_c^T is +- column p+1 (class A), p-1 (class B)
    ok = all(all(abs(tr_(Rint(c))[(p + 1) % 3][p]) == 1 for p in range(3)) for c in clA) and all(all(abs(tr_(Rint(c))[(p + 2) % 3][p]) == 1 for p in range(3)) for c in clB) and len(clA) == len(clB) == 4
    check('two classes of four labels; within a class sum of y_c R_c^T = 0 only for equal y_c', ok and all(fmpz_mat([[v for r in Rint(c) for v in r] for c in C]).rank() == 3 and all(sum(Rint(c)[i][j] for c in C) == 0 for i in range(3) for j in range(3)) for C in (clA, clB)))
    cl = lambda f, C: sum((f(m) for c in C for m in gam(mm(Mg, tr_(Rint(c))))), ZERO)
    sgn = {'1 - perm': lambda M: (n if not isinstance(M[0][0], int) else 1)**3 - permM(M)}
    ok = all(permM(Rint(c)) == 1 for c in T12) and haar(permM(Mg)) == 0 and haar(n**3) == 1 and all(cl(sgn['1 - perm'], C) == 16*(n**3 - permM(Mg)) for C in (clA, clB))
    check('1 - perm R: zero on the 12 Hurwitz rays, mean 1, class sums 16 (1 - perm R_g):  16 (x + y)(1 - perm R_g) = 1', ok)
    ok = True
    for name, f in [('A%d' % i, (lambda i: lambda M: Ai(M, i))(i)) for i in range(3)] + [('B%d%d' % (i, j), (lambda i, j: lambda M: Bij(M, i, j))(i, j)) for i in range(3) for j in range(3) if i != j]:
        ok = ok and all(f(Rint(c)) == 0 for c in T12) and haar(f(Mg)) == 0 and all(cl(f, C) == 4*(f(Mg) + f(Mh)) for C in (clA, clB))
    check('coefficients of y_i^3 and y_i y_j^2 in F_q(y) = prod_k (R_q^T y)_k: zero on Hurwitz rays, mean 0, class sums 4 (f(g) + f(h)):  F_g + F_h in R y0 y1 y2 when x + y != 0', ok)
    # F_h(y) = - F_g(P y), and the restriction to y = (s,-s,t)
    K5 = fmpz_mpoly_ctx.get(('a', 'b', 'c', 'd', 's', 't'), 'degrevlex'); q5 = K5.gens(); s, t = q5[4], q5[5]; M5 = X.Mof(q5[:4]); H5 = mm(mm(PM, M5), PM); y0 = K5.from_dict({})
    Fq = lambda M, y: (M[0][0]*y[0] + M[1][0]*y[1] + M[2][0]*y[2])*(M[0][1]*y[0] + M[1][1]*y[1] + M[2][1]*y[2])*(M[0][2]*y[0] + M[1][2]*y[1] + M[2][2]*y[2]); ys = (s, -s, t); per = sum((M5[0][p[0]]*M5[1][p[1]]*M5[2][p[2]] for p in itertools.permutations(range(3))), y0)
    lhs = sum((( Ai(M5, i) + Ai(H5, i))*ys[i]**3 for i in range(3)), y0) + sum(((sum((M5[i][k]*M5[j][N1[k]]*M5[j][N2_[k]] + H5[i][k]*H5[j][N1[k]]*H5[j][N2_[k]] for k in range(3)), y0))*ys[i]*ys[j]**2 for i in range(3) for j in range(3) if i != j), y0)
    check('F_g(s,-s,t) = prod_k ((R_0k - R_1k) s + R_2k t) = - perm(R_g) s^2 t  modulo the previous equations', 2*Fq(M5, ys) == lhs - 2*per*s*s*t and Fq(H5, ys) == Fq(M5, ys))
    f1 = lambda M: M[0][2]*M[1][2]; f2 = lambda M: M[2][2]*(M[1][2] - M[0][2]); Q = Mg
    ok = all(f(Rint(c)) == 0 for c in T12 for f in (f1, f2)) and haar(f1(Mg)*n) == 0 and haar(f2(Mg)*n) == 0
    ok = ok and cl(f1, clA) == 8*Q[0][0]*Q[1][0] and cl(f1, clB) == 8*Q[0][1]*Q[1][1] and cl(f2, clA) == 8*Q[2][0]*(Q[1][0] - Q[0][0]) and cl(f2, clB) == 8*Q[2][1]*(Q[1][1] - Q[0][1])
    check('(E1) x R00 R10 + y R01 R11 = 0   (E2) x R20 (R10 - R00) + y R21 (R11 - R01) = 0', ok)
    ok = n - Mg[2][0] == (ga + gc)**2 + (gb - gd)**2 and n + Mg[2][0] == (ga - gc)**2 + (gb + gd)**2 and n - Mg[2][1] == (ga - gb)**2 + (gc - gd)**2 and n + Mg[2][1] == (ga + gb)**2 + (gc + gd)**2 and n - Mg[2][2] == 2*(gb**2 + gc**2) and n + Mg[2][2] == 2*(ga**2 + gd**2)
    check('R_2c = +-1 puts a real g on one of the 8 planes (c = 0, 1) or on b = c = 0, a = d = 0 (c = 2)', ok)
    # the hand argument, tested as a statement over finite fields
    for p in (7, 11, 13, 17):
        bad = 0; tot = 0; hit = 0
        for g in [(1, y, z, w) for y in range(p) for z in range(p) for w in range(p)] + [(0, 1, z, w) for z in range(p) for w in range(p)] + [(0, 0, 1, w) for w in range(p)] + [(0, 0, 0, 1)]:
            nn = X.nrm(g) % p
            if nn == 0: continue
            iv = pow(nn, -1, p); R = [[v*iv % p for v in r] for r in X.Mof(g)]; H = [[v % p for v in r] for r in mm(mm(PM, R), PM)]; kap = permM(R) % p; tot += 1
            if (1 - kap) % p == 0 or any((Ai(R, i) + Ai(H, i)) % p for i in range(3)) or any((Bij(R, i, j) + Bij(H, i, j)) % p for i in range(3) for j in range(3) if i != j): continue
            m = pow(16*(1 - kap) % p, -1, p); sol = any((x*R[0][0]*R[1][0] + (m - x)*R[0][1]*R[1][1]) % p == 0 and (x*R[2][0]*(R[1][0] - R[0][0]) + (m - x)*R[2][1]*(R[1][1] - R[0][1])) % p == 0 for x in range(p))
            if sol: hit += 1; bad += sorted(v*v % p for v in R[2]) != [0, 0, 1]
        check('F_%d: every ray where these equations are solvable has R_2 = (0,0,+-1) up to order' % p, bad == 0 and hit > 0, '%d rays, %d solvable' % (tot, hit))
# ---------------------------------------------------------------- existence and the second type
M6 = [(a, b, c, 6 - a - b - c) for a in range(7) for b in range(7 - a) for c in range(7 - a - b)]
def canon(q):
    g = 0
    for x in q: g = math.gcd(g, x)
    s = next(x for x in q if x); return tuple(x//g*(1 if s > 0 else -1) for x in q)
def stage_lawexist():
    H6 = [haar(CTX.from_dict({m: 1})) for m in M6]; O24 = {canon(q) for q in UU + VV} | {canon(X.qmul((0, 1, 1, 0), q)) for q in UU + VV}
    mean = [sum((Fraction(q[0]**m[0]*q[1]**m[1]*q[2]**m[2]*q[3]**m[3], X.nrm(q)**3) for q in O24), Fraction(0))/24 for m in M6]
    check('the 24 octahedral rays with equal weights satisfy all 84 sextic equations', len(O24) == 24 and mean == H6 and len(M6) == 84)
    ok = True
    for g in RAYS8:
        for h in ((g[0], g[2], g[1], -g[3]), X.qmul((g[0], g[2], g[1], -g[3]), (0, 0, 0, 1))): lab = UU + [g, h]; ok = ok and {canon(X.qmul(x, X.cj(y))) for x in lab for y in lab} == O24
    check('for the 8 rays g and h = sigma(g) or sigma(g) k the 100 addresses hit exactly these 24 rays: a positive symmetric law exists', ok)
    G = st.Y; i_, k_ = (0, 1, 0, 0), (0, 0, 0, 1); sg = lambda q: (q[0], q[2], q[1], -q[3]); l, r = X.qmul(X.qmul(sg(G), k_), i_), sg(X.qmul(G, i_))
    ok = all(x == y for x, y in zip(l, r)) or all(x == -y for x, y in zip(l, r)); ray = lambda S: {canon(q) for q in S}
    check('second type: (g, sigma(g) k) i = (g i, sigma(g i)) as rays, U i = U, and g -> g i permutes the 8 rays', ok and ray(X.qmul(c, i_) for c in UU) == ray(UU) and ray(X.qmul(g, i_) for g in RAYS8) == ray(RAYS8))
    check('the 8 rays are e U, e = i + j, and none has a rational unit representative (norm 2)', ray(X.qmul((0, 1, 1, 0), c) for c in UU) == ray(RAYS8) and all(X.nrm(g) == 2 for g in RAYS8))
def sextic_consistent(g, h, H6i):
    lab = UU + [g, h]; pts = sorted({canon(X.qmul(x, X.cj(y))) for x in lab for y in lab}); A = [[q[0]**m[0]*q[1]**m[1]*q[2]**m[2]*q[3]**m[3] for q in pts] for m in M6]; r0 = fmpz_mat(A).rank(); return fmpz_mat([r + [x] for r, x in zip(A, H6i)]).rank() == r0
def stage_lawcensus(bound=3, primes=(7, 11, 13)):
    """consistency only: the complete sextic system (84 equations, all addresses, no reduction)."""
    H6i = H6int(); R8 = {canon(g) for g in RAYS8}; sg = SG; S = []; n = 0
    for g in itertools.product(range(-bound, bound + 1), repeat=4):
        if any(g) and canon(g) == g: n += 1; S += [(g, 1)]*sextic_consistent(g, sg(g), H6i) + [(g, 2)]*sextic_consistent(g, X.qmul(sg(g), (0, 0, 0, 1)), H6i)
    check('integer rays with coordinates up to %d, both types: the 84 equations are solvable exactly at the 8 rays' % bound, {g for g, t in S if t == 1} == R8 == {g for g, t in S if t == 2}, '%d rays' % n)
    from flint import nmod_mat
    for p in primes:
        hp = [x % p for x in H6i]; sol = set(); tot = 0
        for g in [(1, y, z, w) for y in range(p) for z in range(p) for w in range(p)] + [(0, 1, z, w) for z in range(p) for w in range(p)] + [(0, 0, 1, w) for w in range(p)] + [(0, 0, 0, 1)]:
            if X.nrm(g) % p == 0: continue
            tot += 1; h = sg(g); q = [(0, 0, 0, 1), (0, 0, 1, 0), (0, 1, 0, 0), (1, 0, 0, 0)] + UU + [X.qmul(x, c) for x in (g, h) for c in UU]; q += [X.cj(x) for x in q[12:]] + [X.qmul(g, X.cj(h)), X.qmul(h, X.cj(g))]
            pw = [[[pow(int(v), e, p) for e in range(7)] for v in x] for x in q]; A = [[x[0][m[0]]*x[1][m[1]]*x[2][m[2]]*x[3][m[3]] % p for x in pw] for m in M6]
            r0 = nmod_mat(84, len(q), [v for r in A for v in r], p).rank()
            if nmod_mat(84, len(q) + 1, [v for r, x in zip(A, hp) for v in r + [x]], p).rank() == r0: sol.add(g)
        def npr(g): s_ = next(x for x in (v % p for v in g) if x); i_ = pow(s_, -1, p); return tuple(v*i_ % p for v in g)
        check('F_%d: the complete sextic system is solvable exactly at the 8 rays (all %d rays with N != 0)' % (p, tot), sol == {npr(g) for g in RAYS8}, len(sol))
# ================================================================ stage note: the formulas as printed in the note, typed again with exact fractions
def stage_note():
    """compares sections 1, 2, 9.3 of the note (and the five matrices of the earlier note, section 1) with the matrices used above, at random integer rays."""
    rnd = random.Random(77); F = Fraction; u1 = lambda i: (i + 1) % 3; u2 = lambda i: (i + 2) % 3; ok5 = okp = okm = okl = okn = okA = True; A_ = S5().A; PP = [[0, 1, 0], [1, 0, 0], [0, 0, -1]]
    def five(R):
        s = [[x*x for x in r] for r in R]; L2 = [[4*R[u1(i)][u2(p)]*R[u2(i)][u1(p)] for p in range(3)] for i in range(3)]; L4 = [[5*(R[i][p]**3 - R[i][p]) for p in range(3)] for i in range(3)]
        L3 = [[R[i][p]*(s[u1(i)][u1(p)] - s[u2(i)][u1(p)] - s[u1(i)][u2(p)] + s[u2(i)][u2(p)]) + 2*R[i][u1(p)]*(R[u1(i)][p]*R[u1(i)][u1(p)] - R[u2(i)][p]*R[u2(i)][u1(p)]) - 2*R[i][u2(p)]*(R[u1(i)][p]*R[u1(i)][u2(p)] - R[u2(i)][p]*R[u2(i)][u2(p)]) - 2*R[i][p] for p in range(3)] for i in range(3)]
        B = [[2*R[i][p]*(s[u1(i)][p] - s[u2(i)][p]) for p in range(3)] for i in range(3)]; C = [[2*R[i][p]*(s[i][u1(p)] - s[i][u2(p)]) for p in range(3)] for i in range(3)]; return L2, L3, L4, B, C
    def LZ(R, Z):
        L2, L3, L4, B, C = five(R); out = []; mp = lambda A: [[sum(A[i][k]*Z[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
        S = {}
        for al, L in ((2, L2), (3, L3), (4, L4)): W = mp(L); S[al] = [[W[i][j] + W[j][i] for j in range(3)] for i in range(3)]; out += [S[al][i][j] for i in range(3) for j in range(i, 3)]
        W, V = mp(B), mp(C); Mc = [[W[i][j] + V[j][i] for j in range(3)] for i in range(3)]; return out + [Mc[i][j] for i in range(3) for j in range(3)], S, Mc
    unit = lambda p, l: [[F(int((i, j) == (p, l))) for j in range(3)] for i in range(3)]
    for _ in range(6):
        g = tuple(rnd.randint(-30, 30) for _ in range(4)); n = X.nrm(g); R = [[F(v, n) for v in r] for r in X.Mof(g)]; h = SG(g); q_ = X.qmul(g, X.cj(h)); Rq = [[F(v, X.nrm(q_)) for v in r] for r in X.Mof(q_)]
        cols = [LZ(R, unit(p, l)) for p, l in X.OFF]; U = X.Ucols(g); ok5 = ok5 and all(cols[c][0][r]*n**3 == U[r][c] for r in range(27) for c in range(6)); one = [[F(int(i == j)) for j in range(3)] for i in range(3)]
        ok5 = ok5 and [x*X.nrm(q_)**3 for x in LZ(Rq, one)[0]] == [F(x) for x in X.psi(q_)]
        Rh = mm(mm(PP, R), PP); okA = okA and Rh == [[F(v, n) for v in r] for r in X.Mof(h)]
        for c, (p, l) in enumerate(X.OFF): Lh = LZ(Rh, mm(mm(PP, unit(p, l)), PP))[0]; okA = okA and all(Lh[r] == sum(int(A_[r, k])*cols[c][0][k] for k in range(27) if A_[r, k] != 0) for r in range(27))
        # the 11 functionals of N_m
        dv = {'d2': 16*n, 'r2': 8*n, 'd3': 4, 'r3': 2, 'd4': 20, 'r4': 10, 'dm': 32, 'm22': 32, 'km': 16, 'rm1': 4, 'rm2': 4}
        for c in range(6):
            _, S, Mc = cols[c]; v = {**{'d%d' % al: S[al][0][0] - S[al][1][1] for al in (2, 3, 4)}, **{'r%d' % al: S[al][0][2] + S[al][1][2] for al in (2, 3, 4)}, 'dm': Mc[0][0] + Mc[1][1], 'm22': Mc[2][2], 'km': Mc[0][1] + Mc[1][0], 'rm1': Mc[0][2] - Mc[1][2], 'rm2': Mc[2][0] - Mc[2][1]}
            okm = okm and all(v[k]*n**3/dv[k] == at(ROWM[k][c], g) for k in ROWM)
        # section 1 and 2;  n_i n_j = e_ij, M_i = n_i^2 are rational although n_i is not
        s = [[x*x for x in r] for r in R]; t = [R[i][0] + R[i][1] for i in range(3)]; nn = [[t[i]*t[j]/2 for j in range(3)] for i in range(3)]; M_ = [nn[i][i] for i in range(3)]; p, q = s[0][0] - s[2][2], s[1][1] - s[2][2]; Om = 4*(M_[0]*M_[1] + M_[1]*M_[2] + M_[2]*M_[0]) - 1
        okn = okn and Rq == [[sum((2*nn[i][k] - int(i == k))*PP[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
        okn = okn and n**4*p*q == 16*at(PI, g) and n**2*(p - q) == 4*at(TH, g) and R[2][0] + R[2][1] == F(2*at(PHI, g), n)
        c = lambda i, j: (1 - s[i][j])*R[i][j]; Pi = lambda A, i, j: A[u1(i)][u2(j)]*A[u2(i)][u1(j)]
        be = lambda A, i, j: A[i][j]*(A[u1(i)][j]**2 - A[u2(i)][j]**2 - A[i][u1(j)]**2 + A[i][u2(j)]**2)
        rows = {'i': dict(Z10=p*R[0][1], Z21=-p*R[1][2], Z20=-q*R[0][2], Z01=q*R[1][0]),
                'ii': dict(Z10=-q*R[0][1], Z20=(q - p)*R[0][2], Z21=(p - q)*R[1][2], Z01=-p*R[1][0], psi=4*nn[0][1]*Om),
                'iii': dict(Z10=c(0, 1), Z20=c(0, 2), Z21=c(1, 2), Z01=c(1, 0), psi=4*nn[0][1]*(1 - 4*M_[0]*M_[1])),
                'iv': dict(Z10=R[1][0]*R[2][2], Z20=R[1][1]*R[2][0], Z21=R[2][1]*R[0][0], Z01=R[2][2]*R[0][1], psi=-8*nn[0][1]*M_[2]),
                'v': dict(Z01=(2*p - q)*R[0][0], Z20=(2*p - q)*R[1][2], Z21=(2*q - p)*R[0][2], Z10=(2*q - p)*R[1][1], psi=4*M_[2]*Om),
                'vi': dict(Z01=c(0, 0), Z21=c(0, 2), Z10=c(1, 1), Z20=c(1, 2), psi=4*sum((2*M_[i] - 1)*M_[i]*(1 - M_[i]) for i in (0, 1))),
                'vii': dict(Z01=R[1][2]*R[2][1], Z21=R[1][1]*R[2][0], Z10=R[2][0]*R[0][2], Z20=R[2][1]*R[0][0], psi=-2*M_[2]*(1 - 2*M_[2])),
                'vi+viii': dict(Z01=(s[0][2] + s[1][0])*R[0][0], Z20=(s[0][2] + s[1][0])*R[1][2], Z21=(s[0][1] + s[1][2])*R[0][2], Z10=(s[0][1] + s[1][2])*R[1][1], psi=-16*M_[0]*M_[1]*M_[2]),
                'A-S': dict(Z02=(2*q - p)*R[2][0], Z12=(2*p - q)*R[2][1], psi=-2*(1 - 2*M_[2])*Om),
                'A-4': dict(Z02=c(2, 0), Z12=c(2, 1), psi=4*(1 - 2*M_[2])*M_[2]*(1 - M_[2])),
                'A-2': dict(Z02=R[0][2]*R[1][1], Z12=R[0][0]*R[1][2], psi=(2*M_[0] - 1)*(2*M_[1] - 1)),
                'R1': dict(Z02=(p - q)*R[0][0] + q*R[1][0], Z12=(p - q)*R[1][1] - p*R[0][1], Z10=(p - q)*R[2][1], Z01=(p - q)*R[2][0], Z20=-p*R[2][2], Z21=q*R[2][2], psi=4*Om*(nn[1][2] - nn[0][2])),
                'R2': dict(Z02=p*(R[0][0] + R[1][0]), Z10=p*R[2][1], Z21=p*R[2][2], Z12=-q*(R[0][1] + R[1][1]), Z20=-q*R[2][2], Z01=-q*R[2][0]),
                'R3': dict(Z02=c(0, 0) - c(1, 0), Z12=c(0, 1) - c(1, 1), Z10=c(2, 1), Z20=c(2, 2), Z01=-c(2, 0), Z21=-c(2, 2), psi=4*(nn[1][2]*(1 - 4*M_[1]*M_[2]) - nn[0][2]*(1 - 4*M_[0]*M_[2]))),
                'R4': dict(Z02=Pi(R, 0, 0) - Pi(R, 1, 0), Z12=Pi(R, 0, 1) - Pi(R, 1, 1), Z10=Pi(R, 2, 1), Z20=Pi(R, 2, 2), Z01=-Pi(R, 2, 0), Z21=-Pi(R, 2, 2), psi=Pi(Rq, 0, 2) + Pi(Rq, 2, 0) - Pi(Rq, 1, 2) - Pi(Rq, 2, 1)),
                'R5': dict(Z02=be(R, 0, 0) + be(R, 1, 0), Z12=be(R, 0, 1) + be(R, 1, 1), Z10=-be(R, 2, 1), Z20=-be(R, 2, 2), Z01=-be(R, 2, 0), Z21=-be(R, 2, 2), psi=be(Rq, 0, 2) - be(Rq, 2, 0) + be(Rq, 1, 2) - be(Rq, 2, 1))}
        okp = okp and set(rows) == set(ORDER) and all(rows[k].get(cn, F(0))*n**(6 if cn == 'psi' else 3) == at(ROWP[k][j], g)*(n if k in ('iv', 'vii', 'A-2', 'R4') else 1) for k in ORDER for j, cn in enumerate(COLS))
        # section 9.3: the twelve quartic equations
        T = {'a1': dict(Z10=R[0][1], Z20=R[0][2], Z01=R[1][0], Z21=R[1][2]), 'a4': dict(Z02=R[0][0] - R[1][0], Z12=R[0][1] - R[1][1], Z10=R[2][1], Z20=R[2][2], Z01=-R[2][0], Z21=-R[2][2]),
             'c1': dict(Z10=Pi(R, 0, 1), Z20=Pi(R, 0, 2), Z01=Pi(R, 1, 0), Z21=Pi(R, 1, 2)), 'c2': dict(Z02=Pi(R, 2, 0), Z12=Pi(R, 2, 1)), 'c3': dict(Z01=Pi(R, 0, 0), Z21=Pi(R, 0, 2), Z10=Pi(R, 1, 1), Z20=Pi(R, 1, 2)),
             'c4': dict(Z02=Pi(R, 0, 0) - Pi(R, 1, 0), Z12=Pi(R, 0, 1) - Pi(R, 1, 1), Z10=Pi(R, 2, 1), Z20=Pi(R, 2, 2), Z01=-Pi(R, 2, 0), Z21=-Pi(R, 2, 2)), 'f1': dict(Z02=R[2][0], Z12=R[2][1], al=s[2][0], be=s[2][1]),
             'f2': dict(al=s[0][1] + s[1][2] - 2*s[2][0], be=s[0][2] + s[1][0] - 2*s[2][1]), 'f3': dict(Z01=R[0][0], Z21=R[0][2], Z10=R[1][1], Z20=R[1][2], al=s[2][0] - 1, be=s[2][1] - 1),
             'e1': dict(Z02=R[2][2]*R[2][1], Z12=R[2][2]*R[2][0], al=R[0][0]*R[1][0], be=R[0][1]*R[1][1]),
             'e2': dict(Z10=R[0][2]*R[0][0], Z20=R[0][0]*R[0][1], Z01=-R[1][1]*R[1][2], Z21=-R[1][0]*R[1][1], al=R[1][1]*R[2][1] - R[2][2]*R[0][2], be=R[1][2]*R[2][2] - R[2][0]*R[0][0]),
             'e3': dict(Z10=R[1][2]*R[1][0], Z20=R[1][0]*R[1][1], Z01=-R[0][1]*R[0][2], Z21=-R[0][0]*R[0][1], al=R[1][2]*R[2][2] - R[2][1]*R[0][1], be=R[1][0]*R[2][0] - R[2][2]*R[0][2])}
        E = lawrows(X.Mof(g), n); okl = okl and set(T) == set(E) and all(T[k].get(cn, F(0))*n**(1 if k in ('a1', 'a4') else 2) == E[k].get(cn, 0) for k in T for cn in CL)
    check('L_q(Z), psi from the five matrices of the archived note, section 1:  X.Ucols = N^3 L_g, X.psi = |q|^6 psi  (6 random rays)', ok5)
    check('note (1.1): R_(sigma g) = P R_g P and L_(sigma g)(P Z P) = A L_g(Z) for the six unit matrices Z', okA)
    check('note section 1: R_(g hbar) = (2 n n^T - 1) P,  N^4 pq = 16 Pi,  N^2 (p-q) = 4 Th,  R20 + R21 = 2 Phi/N', okn)
    check('note section 2: the 16 printed rows of N_p equal ROW_k with the stated powers of N;  the 11 functionals of N_m with the stated divisors', okp and okm)
    check('note section 9.3: the 12 printed equations equal the rows used in stages lawsys, lawplanes, lawlines', okl)
    # the factor 96, read off from the explicit positive law at the 8 rays: p(x,y) = (1/24)/(number of addresses on the ray of x ybar), nu_c = 96 p(g, cbar) <g c, e>^2/(2 |g c|^2)
    ok = True
    for g in RAYS8:
        lab = UU + [g, SG(g)]; cnt = {}
        for x in lab:
            for y in lab: r_ = canon(X.qmul(x, X.cj(y))); cnt[r_] = cnt.get(r_, 0) + 1
        nu = {c: F(96*(q[1] + q[2])**2, 24*cnt[canon(q)]*2*X.nrm(q)) for c in UU for q in (X.qmul(g, c),)}; v = {'Z%d%d' % (i, j): sum(nu[c]*Rint(c)[i][j] for c in UU) for i in range(3) for j in range(3) if i != j}
        v['al'] = sum(nu[c] for c in UU if Rint(c)[1][0]); v['be'] = sum(nu[c] for c in UU if Rint(c)[0][1]); E = lawrows(X.Mof(g), X.nrm(g)); n = X.nrm(g)
        ok = ok and all(all(Rint(c)[i][j] for i, j in ((1, 0), (2, 1), (0, 2))) for c in UU if Rint(c)[1][0]) and all(all(Rint(c)[i][j] for i, j in ((0, 1), (1, 2), (2, 0))) for c in UU if Rint(c)[0][1])
        ok = ok and all(sum(F(w, n**(1 if k in ('a1', 'a4') else 2))*v[cn] for cn, w in E[k].items()) == {'c2': 1, 'c3': -2}.get(k, 0) for k in E)
    check('note section 9.3: the explicit positive law at each of the 8 rays satisfies the 12 equations with right side 1 [c2], -2 [c3], 0 after multiplying nu by 96', ok)
    x_ = lambda f: all(prim(X.qmul((0, 0, 0, 1), f(5, 7))) == prim(SG(f(5, 7))) for _ in (0,)); y_ = lambda f: prim(f(5, 7)) == prim(SG(f(5, 7)))
    check('note section 3: h is the ray g on {b=c,d=0}, {a=0,b=-c} and the ray k g on {c=0,d=-a}, {b=0,d=a}', y_(LINES['b=c,d=0']) and y_(LINES['a=0,b=-c']) and all(x_(f) for f in LINES2.values()))
# ================================================================ stage controls: each wrong variant must be rejected
def stage_controls():
    C = read_certs(); bad = []
    for nm in ('lambda', 'p1', 'm3'):
        b = C[nm]['f']['block'][0]; c2 = dict(f=C[nm]['f'], data=list(C[nm]['data'])); k, m, v = c2['data'][len(c2['data'])//2]; c2['data'][len(c2['data'])//2] = (k, m, v + 1); bad.append(verify(c2, TARGET[nm], BLOCK[b], rowsigns(b))[0])
    check('one changed coefficient in lambda, p1 or m3 is rejected', not any(bad))
    check('the wrong target N^7 Pi Phi^2 for the lambda certificate is rejected', not verify(C['lambda'], N**7*PI*PHI**2, ROWP, rowsigns('p'))[0])
    R2 = {k: list(v) for k, v in ROWP.items()}; R2['v'][6] = -R2['v'][6]
    check('a sign error in the psi entry of row (v) is rejected', not verify(C['lambda'], TARGET['lambda'], R2, rowsigns('p'))[0])
    S = S5(); check('neighbouring rays (0,1,1,3), (3,1,-1,0), (1,2,3,7) are not exceptional: rank D = 13', [S.ranks_at(g)[2] for g in ((0, 1, 1, 3), (3, 1, -1, 0), (1, 2, 3, 7))] == [13, 13, 13])
    K3, L3, TG = lawplane_data(); CL_ = read_law(); bad = []
    for nm in CL_:
        y = {k: dict(v) for k, v in CL_[nm]['y'].items()}; k = sorted(y)[1]; m = sorted(y[k])[len(y[k])//2]; y[k][m] += 1; bad.append(verify_law(dict(mult=CL_[nm]['mult'], y=y), TG[nm], K3, L3))
    check('one changed coefficient in the plane certificates P1, P2, P4 is rejected', not any(bad))
    check('the right side (1, -1) instead of (1, -2) for (c2, c3) is rejected by all three plane certificates', not any(verify_law(CL_[nm], TG[nm], K3, L3, rhs={**RHSL, 'c3': -1}) for nm in CL_))
    rows = lawrows(X.Mof(st.Y), X.nrm(st.Y))
    check('a wrong test function (s00 + s11 - s22 for f2) and a wrong row (al, be exchanged in e1) are rejected', match_row(lambda M, n: M[0][0]*M[0][0] + M[1][1]*M[1][1] - M[2][2]*M[2][2], rows['f2']) is None and match_row(F12['e1'][1], {**rows['e1'], 'al': rows['e1']['be'], 'be': rows['e1']['al']}) is None)
    check('(1 + A) L_g(Z) + p psi = 0 with the wrong sign, or twice the psi term, is not implied by the moment equations at the rays where it matters', not any(lin_in_span(g, t) for g in PSIRAYS for t in (-1, 2)))
STAGES = dict(rows=stage_rows, cert=stage_cert, n20=stage_n20, planes=stage_planes, lines=stage_lines, p4=stage_p4, maps=stage_maps, modp=stage_modp,
              lawlin=stage_lawlin, lawsys=stage_lawsys, lawplanes=stage_lawplanes, lawlines=stage_lawlines, lawoff=stage_lawoff, lawexist=stage_lawexist, lawcensus=stage_lawcensus, note=stage_note, controls=stage_controls)
if __name__ == '__main__':
    names = sys.argv[1:] or list(STAGES)
    for nm in names:
        print('== stage', nm)
        try: STAGES[nm]()
        except Exception as e:
            import traceback; traceback.print_exc(); check('stage %s ended with an exception: %r' % (nm, e), False)
    print('%d checks, %d failed, %.0f s' % (COUNT[0], len(FAILS), time.time() - T0))
    for f in FAILS: print('  FAILED:', f)
    print('RESULT: as stated' if not FAILS else 'RESULT: FAILED'); sys.exit(0 if not FAILS else 1)
