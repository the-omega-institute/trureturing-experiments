#!/usr/bin/env python3
"""Certificate for the note "four phase switches: finite radial cone graphs with fixed endpoint tables
and readings above 129/3200" (note.md in this directory).

Dependencies: Python 3 standard library and python-flint (exact rational polynomials and ball
arithmetic, i.e. midpoint-radius arithmetic with rigorous error bounds).  Single thread, deterministic.
Every check prints one line [ok] or [FAIL]; the last line is "RESULT: as stated" (exit 0) or
"RESULT: FAILED" (exit 1).
Options
  --quick                       skip the two largest members of Part D
  --time                        also print the seconds spent on each member
  --break=table|phase|member    perturb one input; each must end with RESULT: FAILED

Parts
 A  kernels: eigenvalues multiply along a leaf arm; the cone in eigenvalue form (exact rationals)
 B  the limit law of the four switches: closed form, the solution (s*, p*), the value q*
 C  the clique factor: generating function against direct enumeration (exact), balls against exact values
 D  finite graphs: exact tables by leaf arms, enclosures of q, comparison with 129/3200
 E  one switch alone: the largest reading is exactly 129/3200
 F  every phase a star: the largest reading is exactly 407/10000 < 41/1000
"""
import sys, itertools, random, time
from fractions import Fraction as Fr
from flint import arb, arb_poly, fmpq, fmpq_poly, ctx

ctx.prec = 192
BREAK, QUICK, TIMES = None, False, False
for a in sys.argv[1:]:
    if a.startswith('--break='): BREAK = a.split('=', 1)[1]
    elif a == '--quick': QUICK = True
    elif a == '--time': TIMES = True
    else: sys.exit('unknown option ' + a)
if BREAK not in (None, 'table', 'phase', 'member'): sys.exit('unknown --break value')
FAILS = []
def check(name, cond):
    cond = bool(cond)
    print('[ok]  ' if cond else '[FAIL]', name, flush=True)
    if not cond: FAILS.append(name)

TARGET_S0 = Fr(23, 201) if BREAK == 'table' else Fr(23, 200)      # pair: same ray
TARGET_S2 = Fr(9, 40)                                              # pair: same coset, different ray
BASE = Fr(129, 3200)

def ball(x):
    """rational or string -> ball"""
    x = Fr(x)
    return arb(fmpq(x.numerator, x.denominator))
def dec(b, digits=16):
    return b.str(digits, radius=False)
def rad(b):
    return float(b.rad())

# ------------------------------------------------------------------ model
RAYS = [(c, l) for c in range(3) for l in range(4)]
def rel(r, s):
    """0 same ray, 1 different coset, 2 same coset and different ray"""
    if r == s: return 0
    return 1 if r[0] != s[0] else 2
REL = [[rel(r, s) for s in RAYS] for r in RAYS]
def key(a, b, c): return (REL[a][b], REL[a][c], REL[b][c])
SIZE, REP = {}, {}
for a, b, c in itertools.product(range(12), repeat=3):
    k = key(a, b, c); SIZE[k] = SIZE.get(k, 0) + 1; REP.setdefault(k, (a, b, c))
KEYS = sorted(SIZE)
TRIPLES = [(a, b, c, key(a, b, c)) for a, b, c in itertools.product(range(12), repeat=3)]
ORTHO = [(a, b, c) for a, b, c, k in TRIPLES if k == (2, 2, 2)]       # q = mass of this class
EDGE = (2, 1, 0)                                                      # the edges h_t - t'

def pattern(f, a, b, c):
    """f = (value if all equal, value if exactly two equal, value if pairwise distinct)"""
    if a == b == c: return f[0]
    if a == b or a == c or b == c: return f[1]
    return f[2]

def near_law(fS, fP, one):
    """Unnormalized class masses of (A',B',C') after summing the four cliques and h_A,h_B,h_C.
    The weight is F_S(h_A,h_B,h_C) * prod_t EDGE(h_t,t') F_P(t',h_s,h_u); given the h's the three
    near terminals are independent.  Symmetry of the rays: one representative per relation class of
    (h_A,h_B,h_C), weighted by the size of the class."""
    mass = {k: 0 * one for k in KEYS}
    for hk in KEYS:
        h = REP[hk]; w0 = pattern(fS, *h) * SIZE[hk]
        vec = []
        for t in range(3):
            s, u = [h[i] for i in range(3) if i != t]
            vec.append([EDGE[REL[h[t]][x]] * pattern(fP, x, s, u) for x in range(12)])
        for a, b, c, k in TRIPLES:
            if EDGE[REL[h[0]][a]] and EDGE[REL[h[1]][b]] and EDGE[REL[h[2]][c]]:
                mass[k] += w0 * vec[0][a] * vec[1][b] * vec[2][c]
    return mass

def functionals(mass):
    """(Lambda, M) of the three pairs and the reading q, from unnormalized class masses"""
    Z = sum(mass.values()); out = []
    for i in range(3):
        s0 = sum(v for k, v in mass.items() if k[i] == 0) / Z
        s2 = sum(v for k, v in mass.items() if k[i] == 2) / Z
        L = s0 - s2 / 3
        out.append((L, (4 * s2 - 1 + 3 * L) / 2))
    return out, mass[(2, 2, 2)] / Z, Z

def kernel(lam, mu):
    """normalized arm (X, Y, Z), X + 8Y + 3Z = 1, with eigenvalues lam, mu; indexed by relation"""
    return ((1 + 9 * lam + 2 * mu) / 12, (1 - mu) / 12, (1 - 3 * lam + 2 * mu) / 12)

def attach_leaves(mass, K):
    """class masses of the true terminals after each near terminal gets a leaf with arm K:
    returns the three pair tables (s0, s2) and q, by summation over the leaves"""
    Z = sum(mass.values())
    # pair tables
    two = {}
    for r in range(3):
        y = next(j for j in range(12) if REL[0][j] == r)
        two[r] = [sum(K[REL[0][a]] * K[REL[y][b]] for a in range(12) for b in range(12) if REL[a][b] == d) for d in range(3)]
    tabs = []
    for i in range(3):
        pr = [sum(v for k, v in mass.items() if k[i] == r) / Z for r in range(3)]
        tabs.append((sum(pr[r] * two[r][0] for r in range(3)), sum(pr[r] * two[r][2] for r in range(3))))
    q = 0 * K[0]
    for k in KEYS:
        a0, b0, c0 = REP[k]
        q += mass[k] / Z * sum(K[REL[a0][a]] * K[REL[b0][b]] * K[REL[c0][c]] for a, b, c in ORTHO)
    return tabs, q

# ------------------------------------------------------------------ Part A
print('Part A: kernels in eigenvalue form')
rng = random.Random(20261224)
def rf(lo, hi): return Fr(rng.randint(int(lo * 1000), int(hi * 1000)), 1000)
ok = True
for _ in range(6):
    l1, m1, l2, m2 = rf(-1, 1), rf(-1, 1), rf(-1, 1), rf(-1, 1)
    K1, K2, K3 = kernel(l1, m1), kernel(l2, m2), kernel(l1 * l2, m1 * m2)
    ok &= K1[0] + 8 * K1[1] + 3 * K1[2] == 1 and K1[0] - K1[2] == l1 and K1[0] + 3 * K1[2] - 4 * K1[1] == m1
    ok &= all(sum(K1[REL[0][j]] * K2[REL[j][b]] for j in range(12)) == K3[REL[0][b]] for b in range(12))
check('kernel(l,m) has X-Z = l, X+3Z-4Y = m, X+8Y+3Z = 1; composition multiplies the eigenvalues', ok)
ok = True
for _ in range(6):
    l, m = rf(-1, 1), rf(-1, 1); X, Y, Z = kernel(l, m)
    ok &= Y - Z == (l - m) / 4 and X + Z - 2 * Y == (l + m) / 2 and X - Y == (3 * l + m) / 4 and 12 * Z == 1 - 3 * l + 2 * m
check('Y-Z = (l-m)/4, X+Z-2Y = (l+m)/2, X-Y = (3l+m)/4, 12Z = 1-3l+2m (cone: |m| <= l and 3l <= 1+2m)', ok)
ok = (1 + 9 * Fr(1, 25) + 2 * Fr(1, 100)) / 12 == Fr(23, 200) and (1 + 2 * Fr(1, 100) - 3 * Fr(1, 25)) / 4 == Fr(9, 40)
check('Lambda = 1/25, M = 1/100 is the table 23/200, 9/40', ok)
# a rational instance of the leaf correction, summed directly
m0 = near_law((Fr(300), Fr(2), Fr(1)), (Fr(3, 2), Fr(11, 10), Fr(1)), Fr(1)); (LM, q0, Z0) = functionals(m0)
u, v = Fr(9, 10), Fr(4, 5); tabs, q1 = attach_leaves(m0, kernel(u, v))
ok = all(LM[i] == LM[0] for i in range(3)) and all(
    tabs[i][0] == (1 + 9 * u * u * LM[i][0] + 2 * v * v * LM[i][1]) / 12 and
    tabs[i][1] == (1 + 2 * v * v * LM[i][1] - 3 * u * u * LM[i][0]) / 4 for i in range(3))
check('leaf arms (u,v): Lambda -> u^2 Lambda, M -> v^2 M for all three pairs (exact instance, direct summation)', ok)

# ------------------------------------------------------------------ Part B
print('Part B: the limit law of the four switches')
def closed(s, p):
    """Z', Lambda Z', M Z', q Z' with Z' = 18000 Z"""
    c = 10 if BREAK == 'phase' else 11
    return (18000 + 125 * s + 375 * p + 75 * s * p + (15 * p ** 2 + p ** 3) * (1 + s),
            5 * s + 55 * p + c * s * p + (7 * p ** 2 + p ** 3) * (1 + s),
            5 * s - 45 * p - 9 * s * p + (3 * p ** 2 + p ** 3) * (1 + s),
            750 + 6 * s)
ok = True
for s in (0, 1):
    for p in (0, 1, 2, 3):
        m = near_law((1 + s, 1, 1), (1 + p, 1, 1), 1)
        LM, q, Z = functionals({k: Fr(x) for k, x in m.items()}); z, l, mm, qq = closed(Fr(s), Fr(p))
        ok &= Z * 18000 == z * 1728 * 1000 and all(x == (l / z, mm / z) for x in LM) and q == qq / z
check('closed form of Z, Lambda, M, q on a 2x4 grid; both sides have degree <= 1 in s and <= 3 in p, so it is an identity', ok)
P = fmpq_poly([0, 1])
def pol(*c): return fmpq_poly(list(c))
n1, d1 = pol(2250, -100), pol(0, 25, 20, 3)                  # 1+s from Lambda = 1/25
n2, d2 = pol(6125, 1300), pol(125, -325, 95, 33)             # 1+s from M = 1/100
def polyval(f, x): return sum(Fr(int(f[i].p), int(f[i].q)) * x ** i for i in range(f.degree() + 1))
ok = True
for p in (Fr(1, 7), Fr(2, 5), Fr(3, 4), Fr(5, 6), Fr(9, 8)):
    s1 = polyval(n1, p) / polyval(d1, p) - 1; z, l, mm, qq = closed(s1, p); ok &= 25 * l == z
    s2 = polyval(n2, p) / polyval(d2, p) - 1; z, l, mm, qq = closed(s2, p); ok &= 100 * mm == z
check('Lambda = 1/25 iff 1+s = (2250-100p)/(p(3p+5)(p+5)); M = 1/100 iff 1+s = (6125+1300p)/(125-325p+95p^2+33p^3)', ok)
cubic = pol(-2250, 7625, -2255, 288)
check('eliminating s: (p+5)(288p^3 - 2255p^2 + 7625p - 2250) = 0', n2 * d1 - n1 * d2 == 25 * cubic * pol(5, 1))
check('the cubic increases (discriminant of its derivative is negative), so its real root p* is unique', 4510 ** 2 - 4 * 864 * 7625 < 0)
lo, hi = Fr(0), Fr(1)
for _ in range(150):
    mid = (lo + hi) / 2
    if polyval(cubic, mid) < 0: lo = mid
    else: hi = mid
ok = polyval(cubic, lo) < 0 < polyval(cubic, hi)
ps = ball((lo + hi) / 2) + arb(0, 1) * ball(hi - lo)
ss = (2250 - 100 * ps) / (ps * (3 * ps + 5) * (ps + 5)) - 1
z, l, mm, qq = closed(ss, ps); qstar = qq / z
check(f'p* = {dec(ps)}, s* = {dec(ss)}: both tables hold (balls contain 1/25 and 1/100)',
      ok and (25 * l / z).contains(1) and (100 * mm / z).contains(1) and rad(ps) < 1e-40)
check(f'q* = {dec(qstar, 20)} > 129/3200, excess {dec(qstar - ball(BASE), 8)}', qstar > ball(BASE) + ball('16327/1000000000') and rad(qstar) < 1e-35)
# q* as an algebraic number: q = (750+6s)/Z' in Q[p]/(cubic)
S1 = n1; D = d1                                               # 1+s = S1/D
num = 744 * D + 6 * S1                                        # (750+6s) D
den = (18000 - 125) * D + 125 * S1 + 375 * P * D + 75 * P * (S1 - D) + (15 * P ** 2 + P ** 3) * S1
g, _, inv = cubic.xgcd(den % cubic)
Q = (num * inv) % cubic if g.degree() == 0 else None
val = (266119500000000 * Q ** 3 - 30120889000000 * Q ** 2 + 1135087723625 * Q - 14242857588) % cubic if Q is not None else pol(1)
check('q* is a root of 266119500000000 Q^3 - 30120889000000 Q^2 + 1135087723625 Q - 14242857588 (exact, in Q[p]/(cubic))', val == 0)
# Jacobian of (Lambda, M) in (s, p) at (s*, p*)
def dual(sv, pv, ds, dp):
    z, l, m, _ = closed(sv, pv); e = ball('1/1')
    zs = 125 + 75 * pv + 15 * pv ** 2 + pv ** 3; zp = 375 + 75 * sv + (30 * pv + 3 * pv ** 2) * (1 + sv)
    ls = 5 + 11 * pv + 7 * pv ** 2 + pv ** 3; lp = 55 + 11 * sv + (14 * pv + 3 * pv ** 2) * (1 + sv)
    ms = 5 - 9 * pv + 3 * pv ** 2 + pv ** 3; mp = -45 - 9 * sv + (6 * pv + 3 * pv ** 2) * (1 + sv)
    return ((ls * z - l * zs) / z ** 2, (lp * z - l * zp) / z ** 2, (ms * z - m * zs) / z ** 2, (mp * z - m * zp) / z ** 2)
a11, a12, a21, a22 = dual(ss, ps, 1, 1); det = a11 * a22 - a12 * a21
check(f'the map (s,p) -> (Lambda, M) is locally invertible at (s*, p*): Jacobian determinant {dec(det, 6)} < 0', det < 0)
# a rational point of the limit family with strict leaf room
s0, p0 = Fr('213.425767257'), Fr('0.325027657687')
z, l, mm, qq = closed(s0, p0); L0, M0 = l / z, mm / z
m = near_law((1 + s0, 1, 1), (1 + p0, 1, 1), Fr(1))
u = 1 / (5 * ball(L0).sqrt()); v = 1 / (10 * ball(M0).sqrt()); K = kernel(u, v)
tabs, q0 = attach_leaves({k: ball(x) for k, x in m.items()}, K)
check(f'rational point s = {s0}, p = {p0}: Lambda*25-1 = {float(25*L0-1):.3e}, M*100-1 = {float(100*M0-1):.3e}, leaf arm strictly in the cone',
      25 * L0 > 1 and 100 * M0 > 1 and u > v and v > 0 and 1 - 3 * u + 2 * v > 0)
check(f'   its reading after the leaf correction is {dec(q0, 15)} > 0.04032882', q0 > ball('0.04032882'))

# ------------------------------------------------------------------ Part C
print('Part C: the clique factor')
def clique_exact(n, Xb, Xh):
    """exact (F3, F2, F1) from the generating function, as rationals"""
    W, V = fmpq(Xb.numerator, Xb.denominator), fmpq(Xh.numerator, Xh.denominator)
    def seq(m):
        out, fac = [], fmpq(1)
        for N in range(n + 1):
            if N: fac = fac / N
            out.append(W ** (N * (N - 1) // 2) * V ** (m * N) * fac)
        return fmpq_poly(out)
    A = [seq(m) for m in range(4)]
    def cut(f): return fmpq_poly([f[i] for i in range(n + 1)])
    def power(f, k):
        r = fmpq_poly([1])
        for _ in range(k): r = cut(r * f)
        return r
    P9 = power(A[0], 9); P10 = cut(P9 * A[0]); P11 = cut(P10 * A[0])
    fac = fmpq(1)
    for N in range(2, n + 1): fac *= N
    out = [(A[3] * P11)[n] * fac, (cut(A[2] * A[1]) * P10)[n] * fac, (cut(cut(A[1] * A[1]) * A[1]) * P9)[n] * fac]
    return [Fr(int(x.p), int(x.q)) for x in out]
def clique_direct(n, Xb, Xh):
    out = []
    for tri in ((0, 0, 0), (0, 0, 1), (0, 1, 2)):
        tot = Fr(0)
        for cfg in itertools.product(range(12), repeat=n):
            w = Fr(1)
            for i in range(n):
                for j in range(i):
                    if cfg[i] == cfg[j]: w *= Xb
                w *= Xh ** sum(cfg[i] == t for t in tri)
            tot += w
        out.append(tot)
    return out
def clique_ball(n, Xb, Xh):
    """balls for F3/F1, F2/F1; the common factor n!/(n/12)^n of the three sums is dropped"""
    W, V, sc = ball(Xb), ball(Xh), arb(n) / 12
    def seq(m):
        vm = V ** m; cur, wp, out = arb(1), arb(1), [arb(1)]
        for N in range(1, n + 1):
            cur = cur * wp * vm * sc / N; out.append(cur); wp = wp * W
        return arb_poly(out)
    A = [seq(m) for m in range(4)]
    def mul(f, g):
        h = f * g; return arb_poly([h[i] for i in range(n + 1)])
    def top(f, g):
        t = arb(0)
        for i in range(n + 1): t += f[i] * g[n - i]
        return t
    P2 = mul(A[0], A[0]); P4 = mul(P2, P2); P8 = mul(P4, P4); P9 = mul(P8, A[0]); P10 = mul(P9, A[0])
    F3 = top(mul(A[3], A[0]), P10); F2 = top(mul(A[2], A[1]), P10); F1 = top(mul(mul(A[1], A[1]), A[1]), P9)
    return F3 / F1, F2 / F1
ok = all(clique_exact(n, Xb, Xh) == clique_direct(n, Xb, Xh)
         for n, Xb, Xh in [(1, Fr(3), Fr(7, 4)), (2, Fr(5, 3), Fr(11, 6)), (3, Fr(9, 4), Fr(6, 5))])
check('generating function = direct sum over the 12^n states of the clique, n = 1, 2, 3 (exact)', ok)
ok = True
for n, Xb, Xh in [(12, Fr(638351, 500000), Fr(11, 6)), (40, Fr(113, 100), Fr(5, 4))]:
    e = clique_exact(n, Xb, Xh); b = clique_ball(n, Xb, Xh)
    ok &= b[0].contains(fmpq((e[0] / e[2]).numerator, (e[0] / e[2]).denominator)) and rad(b[0] / b[0].mid()) < 1e-40
    ok &= b[1].contains(fmpq((e[1] / e[2]).numerator, (e[1] / e[2]).denominator)) and rad(b[1]) < 1e-40
check('ball evaluation contains the exact ratios F3/F1, F2/F1 at n = 12, 40, radius < 1e-40', ok)

# ------------------------------------------------------------------ Part D
print('Part D: finite graphs')
# clique edges (1+b,1,1), arms from the clique (1+g,1,1); the decimals were chosen by floating-point tuning
# so that 25 Lambda - 1 is about 1e-6 and 100 M - 1 about 1.25e-6; every statement below is checked rigorously
MEMBERS = [
    {'nS': 500, 'nP': 1500, 'bS': '0.0103981269815253', 'gS': '0.02224378', 'bP': '0.0035063432469664', 'gP': '0.00420883', 'above': False},
    {'nS': 1000, 'nP': 3000, 'bS': '0.0052309209317068', 'gS': '0.01207229', 'bP': '0.0017553125610937', 'gP': '0.00233606', 'above': False},
    {'nS': 2000, 'nP': 6000, 'bS': '0.0026249681494727', 'gS': '0.00652117', 'bP': '0.0008783524821047', 'gP': '0.00125078', 'above': True},
    {'nS': 4000, 'nP': 12000, 'bS': '0.0013154641597391', 'gS': '0.0033807', 'bP': '0.0004393725285921', 'gP': '0.00066689', 'above': True},
    {'nS': 8000, 'nP': 24000, 'bS': '0.0006584950598647', 'gS': '0.0017891', 'bP': '0.0002197409719519', 'gP': '0.00035423', 'above': True},
]
# readings to 13 decimals; checked here, and compared by the second, independent program
EXPECTED = {
    500: 0.0402952173741, 1000: 0.0403097518395, 2000: 0.0403179957265, 4000: 0.0403227068314,
    8000: 0.0403253611912,
}
rows = []
for idx, mem in enumerate(MEMBERS):
    if QUICK and mem['nS'] > 2000: continue
    nS, nP = mem['nS'], mem['nP']; t0 = time.time()
    bS, gS, bP, gP = Fr(mem['bS']), Fr(mem['gS']), Fr(mem['bP']), Fr(mem['gP'])
    if BREAK == 'member' and idx == 0: bS -= Fr(1, 10 ** 9)
    check(f'n_S = {nS}, n_P = {nP}, {nS + 3 * nP + 9} vertices: clique edges (1+b,1,1), arms (1+g,1,1) have b, g > 0', min(bS, gS, bP, gP) > 0)
    rS3, rS2 = clique_ball(nS, 1 + bS, 1 + gS); rP3, rP2 = clique_ball(nP, 1 + bP, 1 + gP)
    mass = near_law((rS3, rS2, arb(1)), (rP3, rP2, arb(1)), arb(1))
    LM, qh, Z = functionals(mass); L, M = LM[0]
    same = all(x[0].overlaps(L) and x[1].overlaps(M) for x in LM)      # equal by the symmetry of the graph
    u = 1 / (5 * L.sqrt()); v = 1 / (10 * M.sqrt())
    check(f'   25 Lambda - 1 = {dec(25 * L - 1, 6)}, 100 M - 1 = {dec(100 * M - 1, 6)}; leaf arm strictly in the cone (v < u, 3u < 1+2v)',
          same and 25 * L > 1 and 100 * M > 1 and v > 0 and v < u and 3 * u < 1 + 2 * v)
    K = kernel(u, v); tabs, q = attach_leaves(mass, K)
    err = max(rad(x) for t in tabs for x in t)
    check(f'   the three tables: balls of radius < {max(err, 1e-99):.0e} contain 23/200 and 9/40',
          all(t[0].overlaps(ball(TARGET_S0)) and t[1].overlaps(ball(TARGET_S2)) for t in tabs) and err < 1e-25)
    ex = q - ball(BASE); above = ex > 0
    check(f'   q = {dec(q, 16)} (radius {rad(q):.0e}), q - 129/3200 = {dec(ex, 6)}',
          rad(q) < 1e-25 and (above if mem['above'] else ex < 0) and abs(q - arb(EXPECTED[nS])) < arb('1e-13'))
    rows.append((nS, nP, q))
    if TIMES: print(f'      {time.time() - t0:.0f} s', flush=True)
check('q increases along the list and stays below q*', all(rows[i][2] < rows[i + 1][2] for i in range(len(rows) - 1)) and all(r[2] < qstar for r in rows))
na = sum(1 for r in rows if r[2] > ball(BASE))
check(f'members with q > 129/3200: {na}', na >= (1 if QUICK else 3))

# ------------------------------------------------------------------ Part E
print('Part E: a single switch')
def star_q(K): return 18 * K[0] * K[2] ** 2 + 6 * K[2] ** 3 + 48 * K[1] ** 3
ok = True
for l, m in [(Fr(1, 5), Fr(-1, 5)), (Fr(1, 3), Fr(1, 7)), (Fr(1, 4), Fr(-1, 8))]:
    K = kernel(l, m)
    ok &= star_q(K) == sum(K[REL[0][a]] * K[REL[0][b]] * K[REL[0][c]] for a, b, c in ORTHO)
check('star with three equal arms: q = 18XZ^2 + 6Z^3 + 48Y^3 (direct summation)', ok)
ok = True
for s in (Fr(0), Fr(1), Fr(2), Fr(3)):
    ok &= 1728 * star_q(kernel(s / 5, -s / 10)) == 72 - Fr(108, 5) * s ** 2 + Fr(1926, 125) * s ** 3
    ok &= 1728 * star_q(kernel(s / 5, s / 10)) == 72 - Fr(108, 5) * s ** 2 + Fr(666, 125) * s ** 3
check('arms (s/5, -s/10) and (s/5, s/10): the two cubics in s (four points, degree 3)', ok)
a, b = Fr(252, 5) + Fr(1926, 125) * Fr(5, 4), Fr(252, 5) + Fr(666, 125) * Fr(5, 2)
check('mixture with the uniform law, weight s^-2: 1728 q = 252/5 + (1926/125)s, s <= 5/4, or 252/5 + (666/125)s, s <= 5/2; maximum 129/3200',
      a / 1728 == BASE and b / 1728 < BASE)

# ------------------------------------------------------------------ Part F
print('Part F: mixtures of stars')
ARMS = {'merge': kernel(Fr(1), Fr(1)), 'const': kernel(Fr(0), Fr(0)), 'hard': kernel(Fr(1, 5), Fr(-1, 5))}
def star_law(a, b, c):
    """class masses of three terminals hanging on one uniform centre by the arms a, b, c"""
    m = {k: Fr(0) for k in KEYS}
    for x, y, z, k in TRIPLES: m[k] += a[REL[0][x]] * b[REL[0][y]] * c[REL[0][z]]
    return m
ok = True
for _ in range(20):
    z = Fr(rng.randint(0, 20), 7); y = z + Fr(rng.randint(0, 20), 9); x = 2 * y - z + Fr(rng.randint(0, 20), 11)
    c1, c2, c3 = x + z - 2 * y, z, y - z
    ok &= min(c1, c2, c3) >= 0 and (c1 + c2 + 2 * c3, c2 + c3, c2) == (x, y, z)
    w = [c1 * 1, c2 * 12, c3 * 10]; tot = x + 8 * y + 3 * z
    ok &= tot == sum(w) and (tot == 0 or all((x, y, z)[i] / tot == (w[0] * ARMS['merge'][i] + w[1] * ARMS['const'][i] + w[2] * ARMS['hard'][i]) / tot for i in range(3)))
check('a normalized cone arm is a convex combination of the arms (1,0,0), (1,1,1), (2,1,0)', ok)
ALPHA, BETA, GAMMA = Fr(1, 24), Fr(-17, 200), Fr(73, 300)
def slack(m):
    LM, q, Z = functionals(m)
    return ALPHA + BETA * sum(x[0] for x in LM) / 3 + GAMMA * sum(x[1] for x in LM) / 3 - q
table, laws = {}, {}
for tr in itertools.product(('merge', 'const', 'hard'), repeat=3):
    laws[tr] = star_law(*[ARMS[t] for t in tr]); table.setdefault(tuple(sorted(tr)), set()).add(slack(laws[tr]))
ok = all(len(v) == 1 for v in table.values()); val = {k: next(iter(v)) for k, v in table.items()}
zero = {('const', 'const', 'const'), ('const', 'const', 'hard'), ('const', 'const', 'merge'), ('hard', 'hard', 'hard'), ('hard', 'hard', 'merge')}
check('q <= 1/24 - (17/200) Lbar + (73/300) Mbar on all 27 extreme stars; equality only for the uniform law, the (2,1,0) star and the star centred at a terminal',
      ok and all(v >= 0 for v in val.values()) and {k for k, v in val.items() if v == 0} == zero)
check('two terminals on the centre cost 19/375, three cost 1/5', val[('hard', 'merge', 'merge')] == Fr(19, 375) and val[('merge', 'merge', 'merge')] == Fr(1, 5))
mix = {k: Fr(3, 10) * laws[('const',) * 3][k] + Fr(47, 80) * laws[('hard',) * 3][k] + Fr(3, 80) * (laws[('merge', 'hard', 'hard')][k]
       + laws[('hard', 'merge', 'hard')][k] + laws[('hard', 'hard', 'merge')][k]) for k in KEYS}
LM, q, Z = functionals(mix)
check('on the tables the right side is 407/10000; (3/10) uniform + (47/80) star + (3/80) of each star centred at a terminal attains it',
      ALPHA + BETA / 25 + GAMMA / 100 == Fr(407, 10000) == q and Z == 1 and all(x == (Fr(1, 25), Fr(1, 100)) for x in LM))
w2 = (3 * ps ** 2 * (1 + ss) / 3600) / (closed(ss, ps)[0] / 18000); w3 = (ps ** 3 * (1 + ss) / 18000) / (closed(ss, ps)[0] / 18000)
check(f'q* = 407/10000 - (19/375) w2 - (1/5) w3 with w2 = {dec(w2, 8)}, w3 = {dec(w3, 8)} (weights of the phases with two and three merged terminals)',
      (ball('407/10000') - ball('19/375') * w2 - w3 / 5 - qstar).contains(0))

if FAILS:
    print('RESULT: FAILED'); sys.exit(1)
print('RESULT: as stated')
