#!/usr/bin/env python3
"""Certificate for the note "radial cone graphs with fixed endpoint tables: a phase switch and the
mixture value 41/1000" (radial-cone-switch-family.md).

Dependencies: Python 3 standard library; Part C additionally needs mpmath (interval arithmetic with
outward rounding).  Single thread, deterministic.  Every check prints one line [ok] or [FAIL]; the
last line is "RESULT: as stated" (exit 0) or "RESULT: FAILED" (exit 1).
Option --break=table|lemma|member perturbs one input; each must end with RESULT: FAILED.

Parts
 A  closed forms: arm, star+uniform value, the limit value q_inf(c)
 B  four exact members of the switch family (exact tables, q enclosures in Q(sqrt(r)))
 C  Lemma B: maximizers of the Curie-Weiss-Potts function at beta_c (interval arithmetic)
 D  the mixture (12/25)U + (7/16)S + (33/400)T: exact tables and q = 41/1000
 E  conjectured inequality C1 (D >= 0): reduction identity, tightness, exact evaluations on graphs
 F  C1 is not implied by the two-terminal and label-uniformity inequalities (exact pseudo-law)
"""
import sys, itertools, random
from fractions import Fraction as Fr
from math import comb, isqrt

BREAK = None
for a in sys.argv[1:]:
    if a.startswith('--break='): BREAK = a.split('=', 1)[1]
FAILS = []
def check(name, cond):
    print('[ok]  ' if cond else '[FAIL]', name)
    if not cond: FAILS.append(name)

TARGET_S0 = Fr(23, 201) if BREAK == 'table' else Fr(23, 200)     # pair same-ray probability
TARGET_S2 = Fr(9, 40)                                             # pair same-coset-other-ray probability

# ------------------------------------------------------------------ model
RAYS = [(c, l) for c in range(3) for l in range(4)]
def rel(r, s):
    if r == s: return 0
    return 1 if r[0] != s[0] else 2
KEYS = sorted({(rel(a, b), rel(a, c), rel(b, c)) for a in RAYS for b in RAYS for c in RAYS})
SIZE = {k: 0 for k in KEYS}
for a in RAYS:
    for b in RAYS:
        for c in RAYS: SIZE[(rel(a, b), rel(a, c), rel(b, c))] += 1

def law_enum(nv, edges):
    """exact class masses of a finite graph by enumeration; vertices 0,1,2 terminals; edges (u,v,(x,y,z))"""
    mass = {k: Fr(0) for k in KEYS}; Z = Fr(0)
    for cfg in itertools.product(range(12), repeat=nv):
        w = Fr(1)
        for (u, v, xyz) in edges:
            w *= xyz[rel(RAYS[cfg[u]], RAYS[cfg[v]])]
            if w == 0: break
        if w == 0: continue
        a, b, c = RAYS[cfg[0]], RAYS[cfg[1]], RAYS[cfg[2]]
        mass[(rel(a, b), rel(a, c), rel(b, c))] += w; Z += w
    return {k: v / Z for k, v in mass.items()}

def functionals(mass):
    out = {}
    for i, nm in enumerate(['AB', 'AC', 'BC']):
        s0 = sum(v for k, v in mass.items() if k[i] == 0); s2 = sum(v for k, v in mass.items() if k[i] == 2)
        out['s0_' + nm] = s0; out['s2_' + nm] = s2
        L = s0 - s2 / 3; out['L_' + nm] = L; out['M_' + nm] = (4 * s2 - 1 + 3 * L) / 2
    out['Lbar'] = sum(out['L_' + p] for p in ['AB', 'AC', 'BC']) / 3
    out['Mbar'] = sum(out['M_' + p] for p in ['AB', 'AC', 'BC']) / 3
    out['q'] = mass[(2, 2, 2)]
    return out

def D_of(f):
    return Fr(1, 24) - Fr(3, 40) * f['Lbar'] + Fr(7, 30) * f['Mbar'] - f['q']

def tables_exact(f):
    return all(f['s0_' + p] == TARGET_S0 and f['s2_' + p] == TARGET_S2 for p in ['AB', 'AC', 'BC'])

# ------------------------------------------------------------------ Part A
print('Part A: closed forms')
def star_q(X, Y, Z):        # arm normalized: X + 8Y + 3Z = 1
    return 18 * X * Z ** 2 + 6 * Z ** 3 + 48 * Y ** 3
ok = True
for s in [Fr(0), Fr(1, 3), Fr(1), Fr(5, 4), Fr(7, 3)]:
    X = (1 + Fr(8, 5) * s) / 12; Y = (1 + s / 10) / 12; Z = (1 - Fr(4, 5) * s) / 12
    ok &= (X + 8 * Y + 3 * Z == 1) and (X - Z == s / 5) and (X + 3 * Z - 4 * Y == -s / 10)
    ok &= 1728 * star_q(X, Y, Z) == 72 - Fr(108, 5) * s ** 2 + Fr(1926, 125) * s ** 3
    if s > 0:
        th = 1 / s ** 2
        ok &= (1728 * (th * star_q(X, Y, Z) + (1 - th) * Fr(1, 24)) == Fr(252, 5) + Fr(1926, 125) * s)
check('arm (lambda, mu) = (s/5, -s/10): 1728 q_star = 72 - (108/5)s^2 + (1926/125)s^3 and star+uniform 1728 q = 252/5 + (1926/125) s, theta = s^-2', ok)
X, Y, Z = Fr(1, 4), Fr(3, 32), Fr(0)
check('s = 5/4 (theta = 16/25): arm (1/4, 3/32, 0) ~ (8/3, 1, 0), q = 129/3200',
      Fr(16, 25) * star_q(X, Y, Z) + Fr(9, 25) / 24 == Fr(129, 3200))
check('q_inf(nu) = (2520 + 963 nu)/86400 equals the s = 5 nu/4 value and gives 129/3200 at nu = 1',
      all((Fr(252, 5) + Fr(1926, 125) * Fr(5, 4) * nu) / 1728 == (2520 + 963 * nu) / Fr(86400) for nu in [Fr(1, 2), Fr(4, 5), Fr(1)])
      and (2520 + 963) / Fr(86400) == Fr(129, 3200))
# pinning eigenvalue: nu_c = (E-1)/(E+11), E = exp(10c/11); nu > 4/5 iff E > 49
check('nu = (E-1)/(E+11) > 4/5 iff E > 49 (checked at E = 49 +- 1/1000)',
      (Fr(49) - 1) / (Fr(49) + 11) == Fr(4, 5) and (Fr(49001, 1000) - 1) / (Fr(49001, 1000) + 11) > Fr(4, 5)
      and (Fr(48999, 1000) - 1) / (Fr(48999, 1000) + 11) < Fr(4, 5))

# ------------------------------------------------------------------ Part B: switch members
print('Part B: exact members of the switch family')
def block_single(n, pb, qb, ph, qh, m):
    return [pb ** comb(N, 2) * ph ** (m * N) * qh ** ((3 - m) * N) for N in range(n + 1)]
def combine(a, b, n, qb):
    c = [0] * (n + 1)
    for M in range(n + 1):
        s = 0
        for j in range(M + 1):
            if a[j] and b[M - j]: s += a[j] * b[M - j] * comb(M, j) * qb ** (j * (M - j))
        c[M] = s
    return c
def block_power(a, k, n, qb):
    res = None; base = a
    while k:
        if k & 1: res = base if res is None else combine(res, base, n, qb)
        k >>= 1
        if k: base = combine(base, base, n, qb)
    return res
def hidden_exact(n, Xb, Xh):
    pb, qb, ph, qh = Xb.numerator, Xb.denominator, Xh.numerator, Xh.denominator
    B = {m: block_single(n, pb, qb, ph, qh, m) for m in range(4)}
    P9 = block_power(B[0], 9, n, qb); P10 = combine(P9, B[0], n, qb); P11 = combine(P10, B[0], n, qb)
    Ze = combine(B[3], P11, n, qb)[n]
    Zp = combine(combine(B[2], B[1], n, qb), P10, n, qb)[n]
    Zd = combine(combine(combine(B[1], B[1], n, qb), B[1], n, qb), P9, n, qb)[n]
    tot = 12 * Ze + 3 * 132 * Zp + 1320 * Zd
    return Fr(12 * Ze, tot), Fr(132 * Zp, tot), Fr(1320 * Zd, tot)

def hidden_brute(n, Xb, Xh):
    tot = {'e': Fr(0), 'p': Fr(0), 'd': Fr(0)}; Z = Fr(0)
    for cfg in itertools.product(range(12), repeat=n + 3):
        b = cfg[:n]; h = cfg[n:]; w = Fr(1)
        for i in range(n):
            for j in range(i + 1, n):
                if b[i] == b[j]: w *= Xb
        for t in h:
            for i in range(n):
                if b[i] == t: w *= Xh
        Z += w
        if h[0] == h[1] == h[2]: tot['e'] += w
        elif h[0] == h[1]: tot['p'] += w
        elif len(set(h)) == 3: tot['d'] += w
    return tot['e'] / Z, tot['p'] / Z, tot['d'] / Z

check('hidden pattern law: integer DP equals brute force (n = 2, Xb = 3/2, Xh = 5/3)',
      hidden_exact(2, Fr(3, 2), Fr(5, 3)) == hidden_brute(2, Fr(3, 2), Fr(5, 3)))

class QU:
    """a + b*u with u^2 = r (r rational > 0, u > 0)"""
    __slots__ = ('a', 'b', 'r')
    def __init__(s, a, b, r): s.a = Fr(a); s.b = Fr(b); s.r = r
    def _c(s, o): return o if isinstance(o, QU) else QU(o, 0, s.r)
    def __add__(s, o): o = s._c(o); return QU(s.a + o.a, s.b + o.b, s.r)
    __radd__ = __add__
    def __sub__(s, o): o = s._c(o); return QU(s.a - o.a, s.b - o.b, s.r)
    def __rsub__(s, o): return QU(o - s.a, -s.b, s.r)
    def __mul__(s, o):
        o = s._c(o); return QU(s.a * o.a + s.b * o.b * s.r, s.a * o.b + s.b * o.a, s.r)
    __rmul__ = __mul__
    def __truediv__(s, k): return QU(s.a / k, s.b / k, s.r)
    def is_rational(s, v): return s.b == 0 and s.a == v
def sign_qu(x):
    a, b, r = x.a, x.b, x.r
    if b == 0: return (a > 0) - (a < 0)
    if a == 0 or (a > 0) == (b > 0): return 1 if (a > 0 or (a == 0 and b > 0)) else -1
    d = a * a - b * b * r
    if d == 0: return 0
    return (1 if a > 0 else -1) if d > 0 else (1 if b > 0 else -1)
def sqrt_bounds(r, digits=40):
    S = 10 ** digits; t = isqrt(r.numerator * S * S // r.denominator)
    lo, hi = Fr(t, S), Fr(t + 2, S); assert lo * lo <= r <= hi * hi; return lo, hi

def kernel(X, Y, Z):
    return lambda r, s: X if r == s else (Y if r[0] != s[0] else Z)
def pattern_q(X, Y, Z):
    def q_given(hs):
        tot = 0
        for cos in range(3):
            for labs in itertools.permutations(range(4), 3):
                p = 1
                for (hc, hl), l in zip(hs, labs): p = p * (Y if hc != cos else (X if hl == l else Z))
                tot = tot + p
        return tot
    qe = q_given([(0, 0), (0, 0), (0, 0)])
    qp = (q_given([(0, 0), (0, 0), (0, 1)]) * 3 + q_given([(0, 0), (0, 0), (1, 0)]) * 8) / 11
    qd = (q_given([(0, 0), (0, 1), (0, 2)]) * 72 + q_given([(0, 0), (0, 1), (1, 0)]) * 864 + q_given([(0, 0), (1, 0), (2, 0)]) * 384) / 1320
    return qe, qp, qd

# independent check of the pattern formula: full sum over hidden triples and terminal triples
pe_, pp_, pd_ = hidden_exact(3, Fr(7, 5), Fr(8, 5))
Xr, Yr, Zr = Fr(1, 4), Fr(3, 32), Fr(0)
K = kernel(Xr, Yr, Zr)
def rho(h):
    if h[0] == h[1] == h[2]: return pe_ / 12
    if h[0] == h[1] or h[0] == h[2] or h[1] == h[2]: return pp_ / 132
    return pd_ / 1320
Otrip = [(a, b, c) for a in RAYS for b in RAYS for c in RAYS if rel(a, b) == 2 and rel(a, c) == 2 and rel(b, c) == 2]
qdirect = sum(rho(h) * K(h[0], t[0]) * K(h[1], t[1]) * K(h[2], t[2]) for h in itertools.product(RAYS, repeat=3) for t in Otrip)
qe, qp, qd = pattern_q(Xr, Yr, Zr)
check('pattern formula q = pe qe + 3 pp qp + pd qd equals the full sum (n = 3 hidden law, arm (8/3,1,0))',
      qdirect == pe_ * qe + 3 * pp_ * qp + pd_ * qd and len(Otrip) == 72)

MEMBERS = [(12, Fr(638351, 500000), Fr(11, 6)), (24, Fr(5880757, 5000000), Fr(7, 5)),
           (48, Fr(5491541, 5000000), Fr(6, 5)), (96, Fr(21026291, 20000000), Fr(111, 100))]
if BREAK == 'member':
    MEMBERS[0] = (12, Fr(6383, 5000), Fr(11, 6))       # Lh < 16/25: arm leaves the cone
SEVEN_POINT = Fr(388555174, 10 ** 10)
prev = Fr(0); qs = []
for (n, Xb, Xh) in MEMBERS:
    pe, pp, pd = hidden_exact(n, Xb, Xh)
    Lh = (12 * (pe + pp) - 1) / 11; r = 1 / Lh
    u = QU(0, 1, r)                                  # u = Lh^(-1/2)
    X = (1 + u * Fr(8, 5)) / 12; Y = (1 + u * Fr(1, 10)) / 12; Z = (1 - u * Fr(4, 5)) / 12
    okm = pe + 3 * pp + pd == 1 and Lh > Fr(16, 25) and Xb >= 1 and Xh >= 1
    okm &= all(sign_qu(e) >= 0 for e in [X - Y, Y - Z, Z, X + Z - 2 * Y])
    rs = X + 8 * Y + 3 * Z; okm &= rs.is_rational(1)
    Kq = kernel(X, Y, Z)
    def KK(r1, s1):
        t = QU(0, 0, r)
        for w in RAYS: t = t + Kq(r1, w) * Kq(s1, w)
        return t
    pi2 = pe + pp; c1 = pi2 / 12 - (1 - pi2) / 132; c0 = (1 - pi2) / 132
    P0 = KK(RAYS[0], RAYS[0]) * c1 + c0; P2 = KK(RAYS[0], RAYS[1]) * c1 + c0; P1 = KK(RAYS[0], RAYS[4]) * c1 + c0
    tab = (P0 * 12).is_rational(TARGET_S0) and (P2 * 36).is_rational(TARGET_S2) and (P0 * 12 + P2 * 36 + P1 * 96).is_rational(1)
    qe, qp, qd = pattern_q(X, Y, Z)
    q = qe * pe + qp * (3 * pp) + qd * pd
    lo, hi = sqrt_bounds(r)
    qlo, qhi = sorted([q.a + q.b * lo, q.a + q.b * hi])
    above = sign_qu(q - SEVEN_POINT) > 0
    check('member n=%d, Xb=%s, Xh=%s: Lh > 16/25, arm in cone, exact tables, q in [%.12f, %.12f] > 0.0388555174'
          % (n, Xb, Xh, float(qlo), float(qhi)), okm and tab and above and qlo > prev and qhi - qlo < Fr(1, 10 ** 38))
    prev = qhi; qs.append((n, qlo, qhi))
check('member values increase with n and stay below 129/3200', all(qh < Fr(129, 3200) for _, _, qh in qs)
      and all(qs[i][2] < qs[i + 1][1] for i in range(len(qs) - 1)))

# ------------------------------------------------------------------ Part C: Lemma B
print('Part C: Lemma B (interval arithmetic)')
try:
    import mpmath
    from mpmath import iv, mpf
    iv.dps = 40
    BETA = iv.mpf(11) / 5 * iv.log(iv.mpf(11))
    if BREAK == 'lemma': BETA = iv.mpf(53) / 10        # slightly above beta_c: ordered points win
    PHI_U = iv.log(iv.mpf(12)) + BETA / 24
    def h_iv(x):
        if x.a > 0: return -x * iv.log(x)
        assert x.b <= mpf(1) / mpmath.e
        top = -iv.mpf(x.b) * iv.log(iv.mpf(x.b)); return iv.mpf([0, top.b])
    def psi(k, V):
        W = (1 - k * V) / (12 - k)
        if W.a < 0: W = iv.mpf([0, W.b])
        return k * h_iv(V) + (12 - k) * h_iv(W) + BETA / 2 * (k * V * V + (12 - k) * W * W)
    def psi2(k, V):
        W = (1 - k * V) / (12 - k)
        return k * (-1 / V - iv.mpf(k) / ((12 - k) * W) + 12 * BETA / (12 - k))
    def check_k(k, r0=mpf('0.02'), r1=mpf('0.02')):
        a = (iv.mpf(1) / 12).a; b = (iv.mpf(1) / k).b
        left = min(a + r0, a + (b - a) / 2)
        okk = psi2(k, iv.mpf([a, left])).b < 0
        if k == 1:
            c = (iv.mpf(11) / 12).mid
            okk &= psi2(1, iv.mpf([c - r1, c + r1])).b < 0
            pieces = [(left, c - r1), (c + r1, b)]
        else:
            pieces = [(left, b)]
        def rec(lo, hi, d):
            if (psi(k, iv.mpf([lo, hi])) - PHI_U).b < 0: return True
            if d >= 50: return False
            m = (lo + hi) / 2; return rec(lo, m, d + 1) and rec(m, hi, d + 1)
        return okk and all(rec(lo, hi, 0) for lo, hi in pieces)
    okB = all(check_k(k) for k in range(1, 12))
    # exact identities used with the certified inequalities
    o_minus_u = Fr(-5, 6), Fr(25, 66)       # phi(o)-phi(u) = -(5/6) ln 11 + beta * 25/66 ; beta_c = (11/5) ln 11
    okE = Fr(11, 5) * o_minus_u[1] == -o_minus_u[0]
    okE &= (Fr(11, 12) - Fr(1, 132)) * Fr(11, 5) == 2      # psi_1'(11/12) = -2 ln 11 + beta (10/11) = 0
    okE &= Fr(121, 144) + Fr(11, 132 ** 2) == Fr(37, 44)
    check('Lemma B: for k = 1..11, psi_k < phi(u) on (1/12, 1/k] except v = 11/12 (k = 1); psi_k\'\' < 0 near the maxima', okB)
    check('exact identities: phi(o) = phi(u) and psi_1\'(11/12) = 0 at beta_c = (11/5) ln 11; |o|^2 = 37/44', okE)
except ImportError:
    check('Part C needs mpmath', False)

# ------------------------------------------------------------------ Part D: the 41/1000 mixture
print('Part D: mixture of three finite-graph laws')
H = (Fr(2), Fr(1), Fr(0))
U = law_enum(3, [])
S = law_enum(4, [(0, 3, H), (1, 3, H), (2, 3, H)])
T = law_enum(3, [(0, 1, H), (0, 2, H), (1, 2, H)])
fU, fS, fT = functionals(U), functionals(S), functionals(T)
check('U, S(2,1,0), T(2,1,0): (Lbar, Mbar, q) = (0,0,1/24), (1/25,1/25,6/125), (3/11,-1/11,0)',
      (fU['Lbar'], fU['Mbar'], fU['q']) == (0, 0, Fr(1, 24)) and (fS['Lbar'], fS['Mbar'], fS['q']) == (Fr(1, 25), Fr(1, 25), Fr(6, 125))
      and (fT['Lbar'], fT['Mbar'], fT['q']) == (Fr(3, 11), Fr(-1, 11), 0))
wts = (Fr(12, 25), Fr(7, 16), Fr(33, 400))
mix = {k: wts[0] * U[k] + wts[1] * S[k] + wts[2] * T[k] for k in KEYS}
fm = functionals(mix)
check('mixture (12/25)U + (7/16)S + (33/400)T: weights sum to 1, all three pair tables exact, q = 41/1000',
      sum(wts) == 1 and tables_exact(fm) and fm['q'] == Fr(41, 1000))
S83 = law_enum(4, [(0, 3, (Fr(8, 3), 1, 0)), (1, 3, (Fr(8, 3), 1, 0)), (2, 3, (Fr(8, 3), 1, 0))])
mix2 = {k: Fr(16, 25) * S83[k] + Fr(9, 25) * U[k] for k in KEYS}
f2 = functionals(mix2)
check('mixture (16/25)S(8/3,1,0) + (9/25)U: exact tables, q = 129/3200, D = 41/1000 - 129/3200 > 0',
      tables_exact(f2) and f2['q'] == Fr(129, 3200) and D_of(f2) == Fr(41, 1000) - Fr(129, 3200))

# ------------------------------------------------------------------ Part E: conjecture C1
print('Part E: conjectured inequality C1: D = 1/24 - (3/40)Lbar + (7/30)Mbar - q >= 0')
check('under the tables (Lbar = 1/25, Mbar = 1/100): D = 41/1000 - q',
      Fr(1, 24) - Fr(3, 40) * Fr(1, 25) + Fr(7, 30) * Fr(1, 100) == Fr(41, 1000))
check('C1 is tight at U, S(2,1,0), T(2,1,0)', D_of(fU) == 0 and D_of(fS) == 0 and D_of(fT) == 0)
# reduction: (x,y,z) = (x+z-2y)(1,0,0) + z(1,1,1) + (y-z)(2,1,0)
rng = random.Random(145); okR = True
for _ in range(50):
    z = Fr(rng.randint(0, 20), 7); y = z + Fr(rng.randint(0, 20), 7); x = 2 * y - z + Fr(rng.randint(0, 20), 7)
    al, be, ga = x + z - 2 * y, z, y - z
    okR &= min(al, be, ga) >= 0 and (al + be + 2 * ga, be + ga, be) == (x, y, z)
check('every cone edge is a nonnegative combination of (1,0,0), (1,1,1), (2,1,0) (50 random rational edges)', okR)
# colouring formula for (2,1,0)-multigraphs: Z = sum_c 2^{mono edges} 4^{mono components}
def find(par, v):
    while par[v] != v: par[v] = par[par[v]]; v = par[v]
    return v
def phi210(n, edges):
    """returns 120*D for a (2,1,0)-multigraph (edges (u,v,mult)), via 24a+30b-12t+2c+5g-9kappa"""
    acc = 0; Z = 0
    for col in itertools.product(range(3), repeat=n):
        par = list(range(n)); m = 0
        for (u, v, mu) in edges:
            if col[u] == col[v]:
                m += mu; a_, b_ = find(par, u), find(par, v)
                if a_ != b_: par[a_] = b_
        k = len({find(par, v) for v in range(n)}); w = 2 ** m * 4 ** k; Z += w
        ct = col[:3]; cp = [find(par, v) for v in range(3)]
        if ct[0] == ct[1] == ct[2]: acc += w * (24, 30, -12)[len(set(cp)) - 1]
        elif ct[0] != ct[1] and ct[0] != ct[2] and ct[1] != ct[2]: acc -= 9 * w
        else:
            for (x_, y_) in [(0, 1), (0, 2), (1, 2)]:
                if ct[x_] == ct[y_]: acc += w * (2 if cp[x_] == cp[y_] else 5)
    return Fr(acc, Z)
okC = True
for (n, e) in [(3, [(0, 1, 1)]), (4, [(0, 3, 1), (1, 3, 1)]), (3, [(0, 1, 1), (1, 2, 1)]), (4, [(0, 3, 1), (1, 3, 1), (2, 3, 1)]),
               (3, [(0, 1, 1), (0, 2, 1), (1, 2, 1)]), (5, [(0, 3, 1), (1, 3, 1), (2, 3, 1), (0, 4, 1), (1, 4, 1), (2, 4, 1)])]:
    E12 = [(u, v, (Fr(2 ** m), Fr(1), Fr(0))) for (u, v, m) in e]
    okC &= phi210(n, e) == 120 * D_of(functionals(law_enum(n, E12)))
check('colouring formula equals 12-ray enumeration on six small (2,1,0)-graphs', okC)
vals = []
for (n, e) in [(4, [(0, 3, 1), (1, 3, 1), (2, 3, 1), (0, 1, 1)]), (5, [(0, 3, 1), (3, 4, 1), (4, 1, 1), (4, 2, 1)]),
               (6, [(0, 3, 1), (1, 4, 1), (2, 5, 1), (3, 4, 1), (3, 5, 1), (4, 5, 1)]),
               (6, [(0, 3, 1), (1, 3, 1), (2, 3, 1), (0, 4, 1), (1, 5, 1), (4, 5, 1), (2, 4, 1)]),
               (7, [(0, 3, 1), (1, 3, 1), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 1), (6, 0, 1), (6, 1, 1)]),
               (4, [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 0, 1)])]:
    vals.append(phi210(n, e))
cnt = 0; neg = 0
rng = random.Random(1450)
for _ in range(120):
    n = rng.choice([4, 5, 6, 7]); e = []
    for u in range(n):
        for v in range(u + 1, n):
            if rng.random() < 0.5: e.append((u, v, rng.choice([1, 1, 2])))
    v_ = phi210(n, e); cnt += 1; neg += v_ < 0
check('C1 holds exactly on 6 structured and %d random (2,1,0)-multigraphs (4-7 vertices)' % cnt, all(v >= 0 for v in vals) and neg == 0)

# ------------------------------------------------------------------ Part F: not implied by known families
print('Part F: an exact pseudo-law separating C1 from the two-terminal and label-uniformity inequalities')
def key_of(kind, x=None, y=None):
    pr = {(0, 1): 0, (0, 2): 1, (1, 2): 2}
    if kind == 'E': return (0, 0, 0)
    if kind == 'O': return (2, 2, 2)
    if kind == 'K': return (1, 1, 1)
    i = pr[tuple(sorted((x, y)))]; k = [0, 0, 0]
    val = {'F': (0, 2), 'G': (0, 1), 'H': (2, 1)}[kind]
    for j in range(3): k[j] = val[0] if j == i else val[1]
    return tuple(k)
def pseudo(masses):
    w = {k: Fr(0) for k in KEYS}
    for (kind, xy), mval in masses.items():
        k = key_of(kind, *xy) if xy else key_of(kind); w[k] = Fr(mval) / SIZE[k]
    return w
PAIRS = [(0, 1), (0, 2), (1, 2)]
ms = {('E', None): Fr(1, 20), ('O', None): Fr(3, 50), ('K', None): Fr(8, 25)}
for p in PAIRS:
    ms[('F', p)] = Fr(3, 100); ms[('G', p)] = Fr(4, 25); ms[('H', p)] = Fr(0)
w = pseudo(ms)
def TT_values(w):
    out = []
    for (u, v) in PAIRS:
        t = 3 - u - v
        X1 = 4 * w[key_of('G', u, v)]; Y1 = 4 * w[key_of('K')]; Z1 = 4 * w[key_of('H', u, v)]
        X = w[key_of('E')] + 3 * w[key_of('F', u, v)] + 8 * w[key_of('G', u, v)]
        Y = w[key_of('G', u, t)] + 3 * w[key_of('H', u, t)] + w[key_of('G', v, t)] + 3 * w[key_of('H', v, t)] + 4 * w[key_of('K')]
        Z = w[key_of('F', u, t)] + w[key_of('F', v, t)] + 2 * w[key_of('O')] + 8 * w[key_of('H', u, v)]
        for (A, B, C) in [(X1, Y1, Z1), (X - X1, Y - Y1, Z - Z1)]: out += [A - B, B - C, A + C - 2 * B]
    return out
def LU_values(w):
    out = [w[key_of('F', *p)] - w[key_of('O')] for p in PAIRS] + [w[key_of('G', *p)] - w[key_of('H', *p)] for p in PAIRS]
    out.append(w[key_of('E')] - sum(w[key_of('F', *p)] for p in PAIRS) + 2 * w[key_of('O')]); return out
mass_w = {k: w[k] * SIZE[k] for k in KEYS}
fw = functionals(mass_w)
check('pseudo-law w*: total mass 1, all 18 two-terminal and 7 label-uniformity inequalities hold, D(w*) = -3/125 < 0',
      sum(mass_w.values()) == 1 and all(x >= 0 for x in TT_values(w)) and all(x >= 0 for x in LU_values(w)) and D_of(fw) == Fr(-3, 125))
# the same families on the actual laws (sanity: they are valid)
okV = True
for L_ in [U, S, T, S83]:
    wl = {k: L_[k] / SIZE[k] for k in KEYS}
    okV &= all(x >= 0 for x in TT_values(wl)) and all(x >= 0 for x in LU_values(wl))
check('the two families hold on U, S(2,1,0), T(2,1,0), S(8/3,1,0)', okV)

print('RESULT: as stated' if not FAILS else 'RESULT: FAILED')
sys.exit(0 if not FAILS else 1)
