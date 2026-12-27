#!/usr/bin/env python3
"""Exact checks for the weight ladder of Appendix J.3.

Notation.  0 < c < 1, u = c^2.  D multiplies the off-diagonal entries of a symmetric matrix by c,
Q(M) = D(M)^2, l_k(M) = u Tr M + (1-u) M_kk = Tr(Delta_k M), p_n^(k) = l_k(Q^n(M)),
N_n = max_k (p_n^(k))^(1/2^n), G = lim N_n.

Parts
  A  two slots: every rung N_n and G are subadditive (identities, invariant, random tests)
  B  the strongest criterion rho_ii > G(R), any number of slots (operator inequality, Lipschitz bound, orbits)
  C  four slots and more: for every c the rungs n >= 4 and G fail to be subadditive;
     N_3 fails for every c < 0.7107 on four slots and for every c on five slots and more
  D  three slots: N_3 is subadditive (coefficient certificates in the data file)
  E  the worked example of the book
  F  the checks reject damaged data

Standard library only.  Data file: the .json file of the same name in the same directory.
Usage: python3 -B weight-ladder-slots-certificate.py [parts], for example "ABC"; the default is all parts.
Every check prints one line.  The last line is "all checks passed", or the failure; the exit status is then 1."""
import json, os, random, sys, time
from decimal import Decimal, getcontext
from fractions import Fraction as F
from itertools import combinations
from math import ceil, comb, isqrt, log

T0 = time.time()
COUNT = [0]


def report(name, ok, extra=''):
    print('%-4s %s%s   [%.0fs]' % ('ok' if ok else 'FAIL', name, (': ' + extra) if extra else '', time.time() - T0), flush=True)
    COUNT[0] += 1
    if not ok:
        print('check failed: ' + name)
        sys.exit(1)


# ---------------------------------------------------------------- matrices over the rationals or the integers
def mat(d, f): return [[f(i, j) for j in range(d)] for i in range(d)]
def mul(A, B):
    d = len(A); Bt = list(zip(*B))
    return [[sum(x*y for x, y in zip(A[i], Bt[j])) for j in range(d)] for i in range(d)]
def add(*Ms): return mat(len(Ms[0]), lambda i, j: sum(M[i][j] for M in Ms))
def scal(t, A): return [[t*x for x in r] for r in A]
def tr(A): return sum(A[i][i] for i in range(len(A)))
def dot(A, B): return sum(x*y for r, s in zip(A, B) for x, y in zip(r, s))
def deph(M, c): return mat(len(M), lambda i, j: M[i][j] if i == j else c*M[i][j])
def anti(A, B): return add(mul(A, B), mul(B, A))
def Q(M, c): A = deph(M, c); return mul(A, A)
def weight(k, d, u): return [1 if j == k else u for j in range(d)]
def ell(M, k, c): return c*c*tr(M) + (1 - c*c)*M[k][k]


def is_psd(M, strict=False):
    """exact test by symmetric elimination, largest diagonal entry first"""
    M = [[F(x) for x in r] for r in M]; idx = list(range(len(M)))
    while idx:
        p = max(idx, key=lambda i: M[i][i])
        if min(M[i][i] for i in idx) < 0: return False
        if M[p][p] == 0: return (not strict) and all(M[i][j] == 0 for i in idx for j in idx)
        idx.remove(p)
        for i in idx:
            for j in idx: M[i][j] -= M[i][p]*M[p][j]/M[p][p]
    return True


# integers only: for c = a/b the matrix b^(2(2^n-1)) Q^n(M) and the number b^(2*2^n) p_n = (b^2 N_n)^(2^n)
def iterate_int(M, a, b, n):
    for _ in range(n):
        A = mat(len(M), lambda i, j: (b if i == j else a)*M[i][j]); M = mul(A, A)
    return M
def rung_int(M, a, b, n, k=None):
    M = iterate_int(M, a, b, n); dg = [M[i][i] for i in range(len(M))]
    return a*a*sum(dg) + (b*b - a*a)*(max(dg) if k is None else dg[k])
def root_floor(p, n, digits):
    """floor(10^digits * p^(1/2^n)) for an integer p >= 0"""
    p *= 10**(digits*2**n)
    for _ in range(n): p = isqrt(p)
    return p
def int_sum(X, Y): return add(X, Y)
def rand_psd(rng, d, hi, rank=None):
    L = [[rng.randint(-hi, hi) for _ in range(rank or d)] for _ in range(d)]
    return mat(d, lambda i, j: sum(x*y for x, y in zip(L[i], L[j])))
def rand_c(rng, hi=20):
    b = rng.randint(2, hi); return rng.randint(1, b - 1), b


# ---------------------------------------------------------------- sparse polynomials in seven variables (packed exponents)
W, NV = 8, 7
class Poly:
    __slots__ = ('d',)
    def __init__(s, d): s.d = d
    @staticmethod
    def of(v): return v if isinstance(v, Poly) else Poly({0: v} if v else {})
    @staticmethod
    def var(i): return Poly({1 << (W*(NV - 1 - i)): 1})
    def __add__(s, o):
        o = Poly.of(o); a, b = (s.d, o.d) if len(s.d) >= len(o.d) else (o.d, s.d); r = dict(a)
        for k, v in b.items():
            t = r.get(k, 0) + v
            if t: r[k] = t
            else: del r[k]
        return Poly(r)
    __radd__ = __add__
    def __neg__(s): return Poly({k: -v for k, v in s.d.items()})
    def __sub__(s, o): return s + (-Poly.of(o))
    def __rsub__(s, o): return Poly.of(o) + (-s)
    def __mul__(s, o):
        if not isinstance(o, Poly): return Poly({k: v*o for k, v in s.d.items()} if o else {})
        a, b = (s.d, o.d) if len(s.d) <= len(o.d) else (o.d, s.d); r = {}; g = r.get; bi = list(b.items())
        for k1, v1 in a.items():
            for k2, v2 in bi:
                k = k1 + k2; r[k] = g(k, 0) + v1*v2
        return Poly({k: v for k, v in r.items() if v})
    __rmul__ = __mul__
    def __eq__(s, o): return s.d == Poly.of(o).d
    def terms(s):
        for k, v in s.d.items(): yield tuple((k >> (W*(NV - 1 - i))) & 255 for i in range(NV)), v
    def value(s, pt):
        top = [0]*NV
        for e, _ in s.terms(): top = [max(a, b) for a, b in zip(top, e)]
        pw = [[F(1)] for _ in range(NV)]
        for i in range(NV):
            for _ in range(top[i]): pw[i].append(pw[i][-1]*pt[i])
        out = F(0)
        for e, v in s.terms():
            t = F(v)
            for i in range(NV):
                if e[i]: t *= pw[i][e[i]]
            out += t
        return out
V = [Poly.var(i) for i in range(NV)]
ONE, ZERO = Poly.of(1), Poly.of(0)


# ================================================================ A: two slots
def part_A(rng):
    a, b, d, al, be, ga, c = V; u = c*c
    U = b*(al + ga) + (a + d)*be; W_ = (a - d)*be - b*(al - ga)
    a1, g1, b1 = 2*(a*al + b*be), 2*(d*ga + b*be), c*U
    dA, dG = a*d - b*b, al*ga - be*be
    ok = (a1*g1 - U*U == 4*dA*dG - W_*W_ and a1*g1 - (2 - u)*b1*b1 == 4*dA*dG + (1 - u)*(1 - u)*U*U - W_*W_
          and a1*g1 - b1*b1 == 4*dA*dG + (1 - u)*U*U - W_*W_)
    report('A1 determinant identities of one gradient step', ok, 'polynomial identities')
    a0, b0, d0 = a, b, d; t0 = a0 + d0                       # now X = B^2, A = D(X) for B = (a0, b0, d0)
    a, d, b = a0*a0 + b0*b0, d0*d0 + b0*b0, c*b0*t0; t = a + d
    U = b*(al + ga) + t*be; W_ = (a - d)*be - b*(al - ga)
    a1, g1, b1 = 2*(a*al + b*be), 2*(d*ga + b*be), c*U
    U1 = b0*(a1 + g1) + t0*b1; W1 = (a0 - d0)*b1 - b0*(a1 - g1)
    ok = (U1 == c*t0*U + 2*b0*(a*al + d*ga + 2*b*be) and t0*W1 == c*t*W_ - 2*(1 - u)*b0*t0*(a*al - d*ga)
          and t0*t0 - t == 2*(a0*d0 - b0*b0))
    report('A2 recursion of U and V', ok, 'polynomial identities')

    tests = 0; best = None
    for _ in range(400):                                     # integers throughout: matrices and gradients are kept up to positive factors
        p, q = rand_c(rng, 30); X = rand_psd(rng, 2, 9, rng.choice([1, 2])); X[0][1] = X[1][0] = abs(X[0][1]); n = rng.randint(1, 8)
        orbit = [X]
        for _ in range(n): orbit.append(iterate_int(orbit[-1], p, q, 1))
        for G in ([[q*q, 0], [0, p*p]], [[p*p, 0], [0, q*q]]):                        # q^2 grad p_0
            for m in range(n):                               # G is a positive multiple of grad p_m at Q^(n-m)(X)
                B = mat(2, lambda i, j: (q if i == j else p)*orbit[n - m - 1][i][j]); al_, be_, ga_ = G[0][0], G[0][1], G[1][1]
                UU = B[0][1]*(al_ + ga_) + (B[0][0] + B[1][1])*be_; VV = (B[0][0] - B[1][1])*be_ - B[0][1]*(al_ - ga_)
                G = anti(B, G); G = mat(2, lambda i, j: (q if i == j else p)*G[i][j])
                if min(al_, be_, ga_) < 0 or q*q*abs(VV) > (q*q - p*p)*UU or (2*q*q - p*p)*G[0][1]**2 > q*q*G[0][0]*G[1][1]:
                    report('A3 invariant', False, str((X, p, q, n)))
                tests += 1
    report('A3 invariant |V| <= (1-u)U and (2-u) beta^2 <= alpha gamma', True, '%d exact steps, rungs up to 8' % tests)

    cnt = 0
    for _ in range(300):
        ca, cb = rand_c(rng); X = rand_psd(rng, 2, 30, rng.choice([1, 2])); Y = rand_psd(rng, 2, 30, rng.choice([1, 2])); n = rng.randint(1, 8)
        for k in (0, 1):
            r = [root_floor(rung_int(M, ca, cb, n, k), n, 30) for M in (X, Y, int_sum(X, Y))]
            if r[2] > r[0] + r[1] + 2: report('A4 subadditivity', False, str((X, Y, ca, cb, n, k)))
            cnt += 1
    report('A4 pieces N_n^(k), n <= 8, subadditive at random pairs on two slots', True, '%d pairs' % cnt)


# ================================================================ B: the strongest criterion
def sym_part(A, Y): return scal(F(1, 2), anti(A, Y))
def g_low(M, a, b, n, digits):
    M = iterate_int(M, a, b, n); return root_floor(max(M[i][i] for i in range(len(M)))*b*b, n, digits)      # 10^digits b^2 G from below
def g_up(M, a, b, n, digits):
    M = iterate_int(M, a, b, n); return root_floor(tr(M)*b*b, n, digits) + 1                                 # ... from above


def part_B(rng):
    cnt = 0; tight = F(0)
    for _ in range(1500):
        d = rng.randint(2, 6); ca, cb = rand_c(rng); c = F(ca, cb); mode = rng.randint(0, 2)
        A = rand_psd(rng, d, 5, rng.choice([1, 2, d])) if mode else mat(d, lambda i, j: 0)
        if not mode:
            for i in range(d):
                for j in range(i, d): A[i][j] = A[j][i] = rng.randint(-6, 6)
        Om = [[0]*d for _ in range(d)]
        for i in range(d):
            for j in range(i, d): Om[i][j] = Om[j][i] = rng.randint(-6, 6) if mode < 2 else rng.choice([0, 0, 1, -1])*A[i][j]
        M = sym_part(A, Om); left = dot(M, deph(M, c)); right = tr(mul(deph(mul(A, A), c), mul(Om, Om)))
        if left > right: report('B1 operator inequality', False, str((A, Om, c)))
        if right: tight = max(tight, left/right)
        cnt += 1
    report('B1 S(X)^2 <= S(Q(X)): <M,DM> <= Tr(D(A^2) W^2), M = (AW+WA)/2', True, '%d exact cases, largest ratio %.4f' % (cnt, tight))

    cnt = 0
    for _ in range(60):
        d = rng.randint(2, 4); s = F(rng.randint(1, 9), 10); c = s*s; n = rng.randint(1, 4)                    # D^(1/2) multiplies by s
        X = [[F(x) for x in r] for r in rand_psd(rng, d, 3)]; Y = mat(d, lambda i, j: F(0))
        for i in range(d):
            for j in range(i, d): Y[i][j] = Y[j][i] = F(rng.randint(-4, 4))
        S = lambda Z, y: deph(sym_part(deph(Z, c), deph(y, s)), s)
        P, dP, y = X, Y, deph(Y, s)
        for _ in range(n):
            y = scal(2, S(P, y)); A = deph(P, c); dP = anti(A, deph(dP, c)); P = mul(A, A)
            if deph(dP, s) != y: report('B2 derivative', False)
        cnt += 1
    report('B2 derivative of Q^n as a product of 2 S(Q^j X)', True, '%d exact cases' % cnt)

    cnt = 0
    for _ in range(400):
        d = rng.randint(2, 5); ca, cb = rand_c(rng, 12); X = rand_psd(rng, d, 12, rng.choice([1, 2, d])); v = [rng.randint(-9, 9) for _ in range(d)]
        Y = add(X, mat(d, lambda i, j: v[i]*v[j])) if rng.random() < .5 else rand_psd(rng, d, 12)
        lo, up = g_low(Y, ca, cb, 9, 20), g_up(X, ca, cb, 9, 20); e = add(Y, scal(-1, X))
        n2 = sum((F(ca, cb) if i != j else 1)*e[i][j]**2 for i in range(d) for j in range(d))                 # |D^(1/2)(Y-X)|^2
        if lo > up and F(lo - up, 10**20*cb*cb)**2 > n2: report('B3 Lipschitz bound', False, str((X, Y, ca, cb)))
        cnt += 1
    report('B3 |G(X)-G(Y)| <= |D^(1/2)(X-Y)| within rational brackets', True, '%d pairs' % cnt)

    def state(rng, size, a_of):
        """a random state [[a, v'], [v, R]] with a = a_of(R), R of trace about size, |v| up to 0.99 of what positivity allows"""
        while True:
            d = rng.randint(2, 5); p, q = rand_c(rng, 12); R = rand_psd(rng, d, 6, rng.choice([1, 2, d]))
            if max(R[i][i] for i in range(d)) == 0: continue
            R = scal(size, R); a = a_of(R, p, q); z = [rng.randint(-5, 5) for _ in range(d)]; Rz = [sum(x*y for x, y in zip(R[i], z)) for i in range(d)]; s = sum(x*y for x, y in zip(z, Rz))
            if s == 0: continue
            t = F(isqrt(a*10**40//s), 10**20)*F(rng.choice([0, 30, 70, 99]), 100); v = [int(t*x) for x in Rz]; M = [[a] + v] + [[v[i]] + R[i] for i in range(d)]
            if is_psd(M): return M, p, q
    def winner(M, beats, step):
        """beats until one slot carries more than half (that slot then wins, proved in the book)"""
        for n in range(beats):
            T = tr(M)
            for i in range(len(M)):
                if 2*M[i][i] > T: return i, n
            M = step(M)
        return -1, beats
    kappa = lambda m, p, q: (F(p, q)/(F(p, q) + F(q - p, q*m)))**2                                            # (c/(c+(1-c)/m))^2
    def beats_bound(M, p, q, r0):
        m = sum(1 for i in range(1, len(M)) if M[i][i]); k = float(kappa(m, p, q)); return 0 if m == 1 else max(0, ceil(log((m - 1)/r0)/log(2/(1 + k))))
    res = []
    for _ in range(150):
        M, p, q = state(rng, 10**6, lambda R, p, q: g_up(R, p, q, 9, 3)*21//(20*10**3*q*q) + 1); res.append(winner(M, 12, lambda M: iterate_int(M, p, q, 1)) + (beats_bound(M, p, q, .05),))
    report('B4 states with rho_ii >= 1.05 G(R) settle in slot i', all(r[0] == 0 and r[1] <= r[2] + 1 for r in res), '%d exact orbits, at most %d beats to pass one half, never more than the bound (largest bound %d)' % (len(res), max(r[1] for r in res), max(r[2] for r in res)))
    def rounded(M, p, q, digits=120):
        M = iterate_int(M, p, q, 1); s = 10**max(0, len(str(tr(M))) - digits); return [[(x + s//2)//s for x in r] for r in M]
    def g_num(R, p, q):                                      # G(R) = Tr R * prod tau_n^(1/2^(n+1)), forty beats with 120 digits
        g = Decimal(1)
        for n in range(40):
            T = tr(R); R2 = iterate_int(R, p, q, 1); g *= ((Decimal(tr(R2))/Decimal(q*q*T*T)).ln()/2**(n + 1)).exp(); R = rounded(R, p, q)
        return g
    res = []; getcontext().prec = 60
    for _ in range(120):
        M, p, q = state(rng, 10**30, lambda R, p, q: int(Decimal(tr(R))*g_num(R, p, q)*(1 + Decimal(10)**-8)) + 1); res.append(winner(M, 100, lambda M: rounded(M, p, q)) + (beats_bound(M, p, q, 1e-8),))
    report('B5 the same for rho_ii = (1+10^-8) G(R)', all(r[0] == 0 and r[1] <= r[2] + 1 for r in res), '%d orbits with 120 digits (numerical), at most %d beats, largest bound %d' % (len(res), max(r[1] for r in res), max(r[2] for r in res)))

    cnt = 0
    for i in range(300):
        d = rng.randint(1, 6); p, q = rand_c(rng, 12); R = rand_psd(rng, d, 6, rng.choice([1, 2, d])) if i % 3 else mat(d, lambda i, j: 1)
        if max(R[j][j] for j in range(d)) == 0: continue
        m = sum(1 for j in range(d) if R[j][j]); up = F(g_up(R, p, q, 11, 12), 10**12*q*q); t = up/(F(p, q) + F(q - p, q*m))**2
        if not is_psd(mat(d, lambda i, j: (t if i == j else 0) - R[i][j])): report('B6 lower bound of G', False, str((R, p, q)))
        cnt += 1
    report('B6 G(R) >= (c+(1-c)/m)^2 lambda_max(R), m = number of slots of R', True, '%d exact cases' % cnt)
    cnt = 0; worst = Decimal(9)
    for _ in range(150):
        f = rng.choice([1001, 1010, 1100, 2000, 5000]); M, p, q = state(rng, 10**9, lambda R, p, q: g_up(R, p, q, 10, 3)*f//(10**6*q*q) + 1); R = [r[1:] for r in M[1:]]; M1 = iterate_int(M, p, q, 1); R1 = [r[1:] for r in M1[1:]]
        m = sum(1 for i in range(1, len(M)) if M[i][i]); k = kappa(m, p, q); low = F(M[0][0]*q*q*10**12, g_up(R, p, q, 10, 12)); high = F(M1[0][0]*q*q*10**12, g_low(R1, p, q, 10, 12))
        if not (low > 1 and high >= low*(low + k)/(1 + k*low) >= 1 + 2/(1 + k)*(low - 1)): report('B7 growth of the ratio', False, str((M, p, q)))
        r, r1 = Decimal(M[0][0])/(tr(R)*g_num(R, p, q)), Decimal(M1[0][0])/(tr(R1)*g_num(R1, p, q)); worst = min(worst, (r1 - 1)/(r - 1)*Decimal(1 + float(k))/2); cnt += 1
    report('B7 one beat: r = rho_ii/G(R) > 1 goes to at least r(r+k)/(1+kr), so r-1 grows by the factor 2/(1+k)', True, '%d exact bracket cases; numerically (r1-1)/(r-1) >= %.4f * 2/(1+k)' % (cnt, worst))

    cnt = 0
    for _ in range(60):
        d = rng.randint(2, 4); ca, cb = rand_c(rng, 9); R = scal(10**4, rand_psd(rng, d, 6))
        if max(R[i][i] for i in range(d)) == 0: continue
        a = g_low(R, ca, cb, 9, 3)*95//(100*10**3*cb*cb); M = iterate_int(R, ca, cb, 9); x = (a*cb*cb)**512//(cb*cb)
        if not 100*x < tr(M): report('B8 without coherence', False, str((R, ca, cb)))
        cnt += 1
    report('B8 without coherence rho_ii <= 0.95 G(R) loses', True, '%d direct sums, weight of slot i below 1/100 after nine beats' % cnt)
    E = [[F(1), F(3, 4), F(3, 4)], [F(3, 4), F(1), F(1, 8)], [F(3, 4), F(1, 8), F(1)]]; X = [[9, 3, 3], [3, 1, 1], [3, 1, 1]]; Om = [[0, 1, 1], [1, -3, -3], [1, -3, -3]]
    had = lambda P, R: mat(3, lambda i, j: P[i][j]*R[i][j]); A = had(E, X); M = sym_part(A, Om); left, right = dot(M, had(E, M)), tr(mul(had(E, mul(A, A)), mul(Om, Om)))
    report('B9 scope: B1 fails for a non-uniform dephasing matrix', is_psd(E) and is_psd(X) and (left, right) == (F(2025, 64), F(1817, 64)), 'E = (1, 3/4, 3/4; 3/4, 1, 1/8; 3/4, 1/8, 1), A = E o xx^T with x = (3, 1, 1): %s > %s' % (left, right))


# ================================================================ C: four slots and more
PAIR_A = dict(c=(1, 7),
              X1=[[3000000000, 200000000, -500000000, 50001], [200000000, 100000000, 0, -3503550], [-500000000, 0, 100000000, 2001420], [50001, -3503550, 2001420, 12000000]],
              X2=[[3000000000, 200000000, -500000000, 49999], [200000000, 100000000, 0, -3496450], [-500000000, 0, 100000000, 1998580], [49999, -3496450, 1998580, 4000000]])
PAIR_B = dict(c=(3, 5),
              X1=[[10, 4, 4, -8], [4, 11, -5, 1], [4, -5, 11, 1], [-8, 1, 1, 20]],
              X2=[[10, 4, 4, -8], [4, 5, 5, 1], [4, 5, 5, 1], [-8, 1, 1, 20]])


PAIR_C = dict(c=(3, 4),
              X1=[[79953774609, 78816297408, 78816297408, -164952496, 345495], [78816297408, 78319296391, 78019024646, 83441187, -174122], [78816297408, 78019024646, 78319296391, 83441187, -174122],
                  [-164952496, 83441187, 83441187, 370833805, 135062680], [345495, -174122, -174122, 135062680, 270242473]],
              X2=[[79953774609, 78816297408, 78816297408, -164952496, 345438], [78816297408, 78319296391, 78019024646, 83441187, -174092], [78816297408, 78019024646, 78319296391, 83441187, -174092],
                  [-164952496, 83441187, 83441187, 370833805, 134562223], [345438, -174092, -174092, 134562223, 91735258]])


def vanishing_slot(M, c, mm=mul):
    """B0, B1, B2 of p_3([[M, h w], [h w', z]]) = p_3(M) + u z^8 + h^2 w'(B0 + B1 z + B2 z^2 + ...) w + O(h^4), piece 0"""
    d = len(M); u = c*c; dg = lambda x, y: mat(d, lambda i, j: (x if i == 0 else y) if i == j else 0*u)
    A0 = deph(M, c); A1 = deph(mm(A0, A0), c); A2 = deph(mm(A1, A1), c); De, S = dg(1 + 0*u, u), dg(1 + u, 2*u)
    G2 = deph(add(mm(A2, De), mm(De, A2)), c); G1 = deph(add(mm(A1, G2), mm(G2, A1)), c); P = mm(mm(A1, S), A1); L = add(mm(S, A1), mm(A1, S))
    return (add(scal(u, G1), scal(u*u, mm(mm(A0, G2), A0)), scal(u*u*u, mm(mm(A0, P), A0))),
            add(scal(u*u, add(mm(G2, A0), mm(A0, G2))), scal(u*u*u, add(mm(P, A0), mm(A0, P)))), add(scal(u*u, G2), scal(u*u*u, add(P, mm(mm(A0, L), A0)))))
def pair_form(B, sh, shift):
    """the matrix [[B0, B1], [B1, B2]]; entry (i, j) of each block is multiplied by e^(sh_i + sh_j)"""
    d = len(sh); return mat(2*d, lambda i, j: shift(B[i//d + j//d][i % d][j % d], sh[i % d] + sh[j % d]))
def det6(H, times):                                          # Laplace expansion along the first three rows
    def minor(rows, cols):
        (a, b, d), (f, g, h), (k, l, o) = [[H[r][q] for q in cols] for r in rows]
        return times(a, times(g, o) - times(h, l)) - times(b, times(f, o) - times(h, k)) + times(d, times(f, l) - times(g, k))
    out = ZERO
    for cols in combinations(range(6), 3): out = out + times(minor((0, 1, 2), cols), minor((3, 4, 5), [q for q in range(6) if q not in cols]))*(-1)**(sum(cols) - 3)
    return out
def vanishing_pair(M, c, e, sh, h, t, unit):
    """integer matrices X1, X2 = unit [[M, h(w +- t w')], [., (2 +- 1) t]] with (w', w) a direction in which the form is negative; None if there is none"""
    d = len(M); H = pair_form(vanishing_slot(M, c), sh, lambda x, k: x*e**k); L = mat(2*d, lambda i, j: F(i == j))
    for i in range(2*d):                                     # symmetric elimination: a negative pivot gives the direction
        if H[i][i] < 0: break
        if H[i][i] == 0 or i == 2*d - 1: return None
        for j in range(i + 1, 2*d): f = H[j][i]/H[i][i]; H[j] = [x - f*y for x, y in zip(H[j], H[i])]; L[j] = [x - f*y for x, y in zip(L[j], L[i])]
    v = [x*e**k for x, k in zip(L[i], tuple(sh)*2)]; out = []
    for sg in (1, -1):
        w = [h*(y + sg*t*x) for x, y in zip(v[:d], v[d:])]; X = [M[i] + [w[i]] for i in range(d)] + [w + [(2 + sg)*t]]
        out.append([[round(unit*x) for x in r] for r in X])
    return out
# the three polynomials that decide the third rung near a dominant slot (lowest degree first)
P_LEAD = (56, 32, 28, -520, -548, -1390, -944, -1395, -609, -693, -103, -145, 53, 3, 19, 12)
P_POS = (-8, 48, 172, 712, 794, 1612, 1241, 1750, 950, 1062, 376, 378, 56, 70, 3)
P_ROOT = (-168, -240, -740, 200, -262, 1172, 833, 1814, 1270, 1690, 776, 1070, 280, 378, 59, 60)
def horner(co, x):
    r = 0*x
    for a in reversed(co): r = r*x + a
    return r
def bernstein_on(co, lo, hi):                                # Bernstein coefficients of the polynomial on [lo, hi]
    n = len(co) - 1; q = [F(0)]*(n + 1)
    for k, a in enumerate(co):
        for j in range(k + 1): q[j] += a*comb(k, j)*F(lo)**(k - j)*(F(hi) - F(lo))**j
    return [sum(F(comb(i, j), comb(n, j))*q[j] for j in range(i + 1)) for i in range(n + 1)]


def defect(X1, X2, a, b, n, digits):
    """integers lo, up with lo <= 10^digits b^2 (N_n(X1+X2) - N_n(X1) - N_n(X2)) <= up"""
    r = [root_floor(rung_int(M, a, b, n), n, digits) for M in (X1, X2, int_sum(X1, X2))]
    return r[2] - r[0] - r[1] - 2, r[2] + 1 - r[0] - r[1]


def part_C(rng):
    for name, P, first, last, digits in (('C1', PAIR_A, 3, 12, 40), ('C2', PAIR_B, 5, 13, 30)):
        a, b = P['c']; X1, X2 = P['X1'], P['X2']; S = int_sum(X1, X2)
        report('%s the two matrices (c = %d/%d) are positive definite' % (name, a, b) if is_psd(X1, True) and is_psd(X2, True) else name + ' the two matrices (c = %d/%d) are positive semidefinite' % (a, b), is_psd(X1) and is_psd(X2))
        rel = []; ok = True
        for n in range(first, last + 1):
            lo, up = defect(X1, X2, a, b, n, digits); ok &= lo > 0
            rel.append('%.4g' % (lo/root_floor(rung_int(S, a, b, n), n, digits)))
        report('   N_n(X1+X2) > N_n(X1) + N_n(X2) for n = %d..%d' % (first, last), ok, 'relative excess ' + ', '.join(rel[:3]) + ', ..., ' + rel[-1])
        s = sum(root_floor(rung_int(M, a, b, last), last, digits) + 1 for M in (X1, X2)); g = g_low(S, a, b, last, digits)
        report('   N_%d(X1) + N_%d(X2) < (largest diagonal entry of Q^%d(X1+X2))^(1/2^%d) <= G(X1+X2)' % (last, last, last, last), s <= g, 'so every n >= %d and G fail on this pair' % first)
        ok = all(defect(X1, X2, a, b, n, digits)[1] < 0 for n in range(1, first))
        report('   the rungs below are not violated by this pair', ok, 'n = 1..%d' % (first - 1))
    a, b = PAIR_A['c']; pad = lambda M: [r + [0]*4 for r in M] + [[0]*8 for _ in range(4)]
    ok = all(rung_int(pad(M), a, b, n) == rung_int(M, a, b, n) for M in (PAIR_A['X1'], PAIR_A['X2']) for n in range(6))
    report('C3 adding empty slots does not change N_n', ok, 'so the failure holds on every number of slots >= 4')
    bad = 0
    for _ in range(200):
        d = rng.randint(2, 6); ca, cb = rand_c(rng); X, Y = rand_psd(rng, d, 9), rand_psd(rng, d, 9)
        for n in (0, 1, 2): bad += defect(X, Y, ca, cb, n, 25)[0] > 0
    report('C4 N_0, N_1, N_2 subadditive at random pairs', bad == 0, '600 tests, two to six slots')

    # near a dominant slot: X = [[1, e v'], [e v, R]] has G(X) = 1 + e^2 f(v, R) + O(e^4); second derivative of f along (v', R')
    dl, t, a, T, c = V[0], V[1], V[2], V[3], V[6]; half = F(1, 2)
    keep = lambda P: Poly({k: v for k, v in Poly.of(P).d.items() if (k >> (W*(NV - 1))) <= 4 and ((k >> (W*(NV - 2))) & 255) <= 2})     # delta^0..4, t^0..2
    mulk = lambda A, B: mat(3, lambda i, j: keep(sum((A[i][l]*B[l][j] for l in range(3)), ZERO)))
    act = lambda A, x: [keep(x[i] + sum((A[i][l]*x[l] for l in range(3)), ZERO)) for i in range(3)]                                      # (1 + A) x
    norm2 = lambda x: keep(sum((y*y for y in x), ZERO))
    rho = -(c*c*c*c*(4 - 3*c))*half; v = [ONE, -(c*c*dl), c*c*c*c*c*half*dl*dl*t]
    R = [[a*dl, dl, rho*dl*dl*t], [dl, a*dl, dl], [rho*dl*dl*t, dl, a*dl + t]]; k = c*c*half; A = deph(R, c); f = k*norm2(v); x = v; pw = k
    for j in range(1, 4): x = act(A, x); pw = pw*k; f = f + pw*norm2(x)*(T if j == 3 else ONE); A = deph(mulk(A, A), c)
    P0 = 8 + 22*c - 18*c*c - 33*c*c*c + 27*c*c*c*c; P1 = -12 + 12*c + 20*c*c - 12*c*c*c - 33*c*c*c*c + 27*c*c*c*c*c; c13 = ONE
    for _ in range(13): c13 = c13*c
    got = Poly({k_: v_ for k_, v_ in keep(f).d.items() if ((k_ >> (W*(NV - 2))) & 255) == 2}); want = -(c13*(1 - c)*(2*P0 + T*c*P1)*F(1, 64))*(t*t)*(dl*dl*dl*dl)
    report('C5 second variation of f along the chain direction', got == want, '-delta^4 c^13 (1-c) (2 P0 + T c P1)/32, lower orders in delta vanish, independent of the diagonal of R')
    def bernstein(P):
        co = {e[6]: v for e, v in P.terms()}; n = max(co); return [sum(F(comb(i, j), comb(n, j))*co.get(j, 0) for j in range(i + 1)) for i in range(n + 1)]
    b0, b2 = bernstein(P0), bernstein(P0 + c*P1)
    report('C6 2 P0 + T c P1 > 0 for 0 < c < 1 and 0 <= T <= 2', min(b0 + b2) > 0, 'Bernstein coefficients at T = 0: %s; half of T = 2: %s' % (', '.join(map(str, b0)), ', '.join(map(str, b2))))
    def spectral(M, a, b, n, digits):                        # floor and ceiling of 10^digits b^2 S_n(M), S_n = lambda_max(Q^n)^(1/2^n)
        P = iterate_int(M, a, b, n); E = P
        for _ in range(3): E = mul(E, E)
        return root_floor(b*b*mul(E, P)[0][0]//E[0][0], n, digits), root_floor(tr(E)*b**16, n + 3, digits) + 1
    rel = []; off = F(0)
    for i in range(1, 10):                                   # delta = 10^-2m, e = 10^-5m, t = 10^-6m : exact pairs X0 + tY, X0 - tY
        m = 4 if i == 1 else (3 if i < 4 else 2); C = F(i, 10); d, e, h = F(1, 10**(2*m)), F(1, 10**(5*m)), F(1, 10**(6*m)); unit = 2*10**(16*m)*10**5; pair = []; g = 40*m
        for sg in (1, -1):
            r_, n_ = -C**4*(4 - 3*C)/2*d*d*h*sg, C**5/2*e*d*d*h*sg
            X = [[F(1), e, -C*C*e*d, n_], [e, 2*d, d, r_], [-C*C*e*d, d, 2*d, d], [n_, r_, d, 2*d + sg*h]]; X = scal(unit, X)
            assert all(x.denominator == 1 for r in X for x in r) and is_psd(X, True); pair.append([[int(x) for x in r] for r in X])
        q = C*C/2; lead = lambda T_: C**13*(1 - C)*(2*sum(v*C**k for k, v in enumerate((8, 22, -18, -33, 27))) + T_*C*sum(v*C**k for k, v in enumerate((-12, 12, 20, -12, -33, 27))))/32*(e*h*d*d)**2
        tail = lambda n, last: sum(q**k for k in range(n - 3)) + last*q**(n - 4); both = int_sum(*pair); worst = []
        for n in range(4, 9): lo, up = defect(pair[0], pair[1], i, 10, n, g); worst.append((lo, up, lead(tail(n, C*C))))
        for n in range(4, 7): lo = spectral(both, i, 10, n, g)[0] - sum(spectral(M, i, 10, n, g)[1] for M in pair); up = spectral(both, i, 10, n, g)[1] - sum(spectral(M, i, 10, n, g)[0] for M in pair); worst.append((lo, up, lead(tail(n, 1))))
        for lo, up, want in worst:
            want *= unit*100*10**g; off = max(off, abs(lo/want - 1), abs(up/want - 1))
            if lo <= 0: report('C7 pairs from the construction', False, 'c = %s' % C)
        rel.append('%.1e' % (F(worst[0][0], 2*unit*100*10**g)))
    report('C7 pairs from the construction violate N_4..N_8 and S_4..S_6 at c = 1/10, ..., 9/10', off < F(1, 100), 'relative excess of N_4 ' + ', '.join(rel) + '; every excess agrees with the formula of C5 up to %.1e' % off)

    # N_3 with one more slot of weight z -> 0: convexity needs [[B0, B1], [B1, B2]] >= 0.  M = [[1, e, m], [e, 2e^2, e^2], [m, e^2, 2e^2]], m = -c e^3 + nu e^5
    e, nu, c = V[0], V[1], V[6]; top = W*(NV - 1); cut = lambda P, n: Poly({k: v for k, v in Poly.of(P).d.items() if (k >> top) <= n}); low = []
    def times(n): return lambda A, B: mat(len(A), lambda i, j: cut(sum((A[i][l]*B[l][j] for l in range(len(A))), ZERO), n))
    def shift(keep):
        def act(P, k):
            low.extend(x for x in P.d if (x >> top) + k < 0); return Poly({x + (k << top) if k >= 0 else x - (-k << top): v for x, v in P.d.items() if 0 <= (x >> top) + k <= keep})
        return act
    power = lambda x, n: x if n == 1 else power(x, n - 1)*x; m = -(c*e*e*e) + nu*power(e, 5)
    det = det6(pair_form(vanishing_slot([[ONE, e, m], [e, 2*e*e, e*e], [m, e*e, 2*e*e]], c, times(10)), (0, -1, -3), shift(4)), lambda x, y: cut(x*y, 4))
    part = lambda n: Poly({k - (4 << top) - (n << (W*(NV - 2))): v for k, v in det.d.items() if ((k >> (W*(NV - 2))) & 255) == n}); l0, l1, l2 = part(0), part(1), part(2)
    c42 = power(c, 42)*power(1 - c, 6)*(1 + c)
    ok = not low and all((k >> top) == 4 for k in det.d) and l2 == -(c42*4*(1 + c*c)*horner(P_LEAD, c)) and max((k >> (W*(NV - 2))) & 255 for k in det.d) == 2
    ok &= l1*l1 - 4*l2*l0 == c42*c42*4*power(c, 4)*(c*c - 1)*(9*c*c + 7)*(4 - c*c)*(4 - c*c)*horner(P_POS, c)*horner(P_ROOT, c)
    report('C8 four slots, N_3: the scaled 6x6 determinant is e^4 (l2 nu^2 + l1 nu + l0) + O(e^5)', ok, 'l2 and the discriminant l1^2 - 4 l2 l0 factor as stated')
    b_root = bernstein_on(P_ROOT, 0, 1); lo_, hi_ = F(71071999481, 10**11), F(71071999482, 10**11)
    ok = min(bernstein_on(P_LEAD, 0, F(2, 5))) > 0 and P_POS[0] < 0 < min(P_POS[1:]) and horner(P_POS, F(1, 5)) > 0
    ok &= sum((x < 0) != (y < 0) for x, y in zip(b_root, b_root[1:])) == 1 and 0 not in b_root and horner(P_ROOT, lo_) < 0 < horner(P_ROOT, hi_)
    report('C9 four slots, N_3: for every 0 < c < c2 some nu makes the leading coefficient negative', ok, 'c2 = 0.71071999481..., the only root in (0, 1) of a polynomial of degree 15')
    def excess(cases):
        rel = []; good = True
        for (a, b), M, e_, sh, h, t in cases:
            pair = vanishing_pair(M, F(a, b), e_, sh, h, t, 10**80); good &= pair is not None and is_psd(pair[0], True) and is_psd(pair[1], True)
            lo = defect(pair[0], pair[1], a, b, 3, 60)[0] if good else 0; good &= lo > 0
            rel.append('%.1e' % F(lo, root_floor(rung_int(int_sum(*pair), a, b, 3), 3, 60)) if good else 'none')
        return good, 'relative excess ' + ', '.join(rel)
    def four(a, b, nu_): e_ = F(1, 1000); m_ = -F(a, b)*e_**3 + nu_*e_**5; return (a, b), [[F(1), e_, m_], [e_, 2*e_*e_, e_*e_], [m_, e_*e_, 2*e_*e_]], e_, (0, -1, -3), F(1, 10**29), F(1, 10**30)
    ok, text = excess([four(1, 20, -3), four(1, 10, -3), four(1, 5, -3), four(3, 10, -3), four(2, 5, -3), four(1, 2, -F(27, 20)), four(3, 5, -F(7, 10)), four(7, 10, -F(11, 20))])
    report('C10 four slots: pairs from this construction violate N_3 at c = 1/20, 1/10, 1/5, 3/10, 2/5, 1/2, 3/5, 7/10', ok, text)

    # five slots: M = f f' + e (g e_3' + e_3 g') + e diag(1, 1, 1, 10), f = (1, s, s, 0), g = (-2s, 1, 1, 0) orthogonal to f; here s = 1
    def five(s, e): f, g = (1, s, s, 0), (-2*s, 1, 1, 0); return mat(4, lambda i, j: f[i]*f[j] + e*((g[i] if j == 3 else 0) + (g[j] if i == 3 else 0) + ((10 if i == 3 else 1) if i == j else 0)))
    low.clear(); Bs = vanishing_slot([[Poly.of(x) for x in r] for r in five(1, e)], c, times(2)); H = pair_form(Bs, (0, 0, 0, -1), shift(0)); group = ((0,), (1, 2), (3,), (4,), (5, 6), (7,))
    det = det6(mat(6, lambda i, j: sum((H[p][q] for p in group[i] for q in group[j]), ZERO)), lambda x, y: x*y); co = [0]*(max(k for k in det.d) + 1)
    for k, v in det.d.items(): co[k] = v
    ok = not low and not any(co[:33]); co = co[33:]
    for _ in range(9):                                       # divide by 1 - c
        for k in range(1, len(co)): co[k] += co[k - 1]
        ok &= co.pop() == 0
    b5 = bernstein_on(co, F(7, 10), 1); ok &= max(b5) < 0
    report('C11 five slots, N_3: the scaled determinant at s = 1 is c^33 (1-c)^9 R(c), and R < 0 on [7/10, 1]', ok, 'degree of R: %d; largest Bernstein coefficient %.3g' % (len(co) - 1, float(max(b5))))
    case5 = lambda a, b, s, k: ((a, b), five(s, F(1, 10**k)), F(1, 10**k), (0, 0, 0, -1), F(1, 10**12), F(1, 10**10))
    ok, text = excess([case5(3, 4, F(9, 10), 4), case5(4, 5, F(9, 10), 4), case5(9, 10, F(9, 10), 4), case5(19, 20, F(9, 10), 4), case5(99, 100, F(99, 100), 4)])
    report('C12 five slots: pairs from this construction violate N_3 at c = 3/4, 4/5, 9/10, 19/20, 99/100', ok, text)
    (a, b), X1, X2 = PAIR_C['c'], PAIR_C['X1'], PAIR_C['X2']; lo = [defect(X1, X2, a, b, n, 40) for n in (1, 2, 3)]
    ok = is_psd(X1, True) and is_psd(X2, True) and lo[0][1] < 0 and lo[1][1] < 0 < lo[2][0]
    report('C13 a pair of integer matrices on five slots violates N_3 but not N_1, N_2 at c = %d/%d' % (a, b), ok, 'relative excess %.4g' % (lo[2][0]/root_floor(rung_int(int_sum(X1, X2), a, b, 3), 3, 40)))


# ================================================================ D: three slots, N_3
def G_matrices(g, c, k=0):
    """B = D(g), G1 = K o B^2, G2 = D(G1 B + B G1); numerical entries"""
    u = c*c; d = weight(k, 3, u); B = deph(g, c); B2 = mul(B, B)
    G1 = mat(3, lambda i, j: (2*d[i] if i == j else u*(d[i] + d[j]))*B2[i][j])
    return B, G1, deph(anti(G1, B), c)
def form_F(A, T, c, k=0):
    """half the second derivative of p_3 at X along X', where A = D(X), T = D(X')"""
    B, G1, G2 = G_matrices(mul(A, A), c, k); B1 = deph(anti(A, T), c); R1 = deph(anti(B, B1), c); d = weight(k, 3, c*c)
    return dot(G2, mul(T, T)) + dot(G1, mul(B1, B1)) + sum(d[i]*sum(x*x for x in R1[i]) for i in range(3))


# polynomial matrices in the reduced form (M_ii, m_ij), M_ij = r_i r_j m_ij, with R_i = r_i^2
def rmul(X, Y, R):
    Z = [[None]*3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            if i == j: Z[i][i] = X[i][i]*Y[i][i] + R[i]*sum((R[l]*(X[i][l]*Y[l][i]) for l in range(3) if l != i), ZERO)
            else: l = 3 - i - j; Z[i][j] = X[i][i]*Y[i][j] + X[i][j]*Y[j][j] + R[l]*(X[i][l]*Y[l][j])
    return Z
def reduced_G2(p, q, R, k):
    c = V[6]; u = c*c; d = [ONE if i == k else u for i in range(3)]
    B = mat(3, lambda i, j: p[i] if i == j else c*q[i][j]); B2 = rmul(B, B, R)
    G1 = mat(3, lambda i, j: (2*d[i] if i == j else u*(d[i] + d[j]))*B2[i][j]); S, S2 = rmul(G1, B, R), rmul(B, G1, R)
    return mat(3, lambda i, j: (S[i][j] + S2[i][j])*(ONE if i == j else c))
def reduced_det(M, R):
    r12, r13, r23 = R[0]*R[1], R[0]*R[2], R[1]*R[2]
    return (M[0][0]*(M[1][1]*M[2][2] - r23*(M[1][2]*M[1][2])) + 2*(R[0]*(M[0][1]*(r23*(M[0][2]*M[1][2]))))
            - M[1][1]*(r13*(M[0][2]*M[0][2])) - M[2][2]*(r12*(M[0][1]*M[0][1])))
def sym3(a, b, e): return [[None, a, b], [a, None, e], [b, e, None]]


K2, K3, C1 = 3, F(7, 10), F(1, 5)
def lap(m1, m2, m3):
    R = [ONE, V[0], V[1]]; return [R[1]*m3 + R[2]*m2 + V[5], m3 + R[2]*m1, m2 + R[1]*m1], sym3(-m3, -m2, -m1), R, 0
def chain(k):
    a, w, y1, y2, z = V[:5]; L = [[ONE, ZERO, ZERO], [y1*(a + w), y1, ZERO], [y2*a, y2, z]]
    g = mat(3, lambda i, j: sum((L[i][l]*L[j][l] for l in range(3)), ZERO)); return [g[0][0], g[1][1], g[2][2]], sym3(g[0][1], g[0][2], g[1][2]), [ONE]*3, k
def class_data(name):
    """p (diagonal of g), q (g_ij = r_i r_j q_ij), R, slot of weight one, kind of the c-range"""
    x = V; c = V[6]
    if name == 'star': return ([ONE + x[2], x[0] + x[3], x[1] + x[4]], sym3(ONE, ONE, ONE), [ONE, x[0], x[1]], 0), 'unit'
    if name == 'chain1': return chain(0), 'unit'
    if name == 'chain2': return chain(1), 'unit'
    m = [x[2], x[2] + x[3], x[2] + x[3] + x[4]]                                    # the ordered mu's
    if name == 'o123': return lap(m[0], m[1], m[2]), 'large'
    if name == 'o213': return lap(m[1], m[0], m[2]), 'large'
    if name == 'o231': return lap(m[2], m[0], m[1]), 'large'
    p = [ONE, 2*c + x[0], x[1]] if name == 'regB' else [ONE, 2*c*x[0], 2*c*x[1]]
    return (p, sym3(x[2], x[3], -x[4]), p, 0), 'small'
CLASSES = ('star', 'chain1', 'chain2', 'o123', 'o213', 'o231', 'regB', 'regA')
FREE = {'regB': 2, 'regA': 0}                                                      # the other variables of these classes lie in [0,1]


def class_matrix(name, k2=K2, k3=K3):
    (p, q, R, k), kind = class_data(name); M = reduced_G2(p, q, R, k); scale = 1
    if name == 'regA':                                       # the corrected matrix, multiplied by 10
        scale = 10; u = V[6]*V[6]; M = mat(3, lambda i, j: scale*M[i][j])
        M[0][0] = M[0][0] - int(2*k2*scale)*(u*u); e = int(k3*scale)*(u*u)*(q[0][1]*q[0][2]); M[1][2] = M[1][2] + e; M[2][1] = M[2][1] + e
    return p, q, R, k, kind, M, scale


def class_polynomial(name, k2=K2, k3=K3):
    """integer coefficients: {(exponents of x1..x6, exponent of v or w): coefficient}, common monomial removed.
    kind unit: c = v/(1+v); large: c = (1/5+v)/(1+v); small: c = w/5, w in [0,1]"""
    p, q, R, k, kind, M, scale = class_matrix(name, k2, k3); D = reduced_det(M, R)
    if name == 'regB':                                       # divide by p_2 = x1 + 2c, which divides the determinant
        part = {}
        for e, v in D.terms(): part.setdefault(e[0], {})[e[1:]] = v
        top = max(part); E = {top: {}}
        for i in range(top, -1, -1):                         # D_i = E_(i-1) + 2c E_i
            r = dict(part.get(i, {}))
            for e, v in E[i].items():
                e2 = e[:-1] + (e[-1] + 1,); t = r.get(e2, 0) - 2*v
                if t: r[e2] = t
                else: r.pop(e2, None)
            if i: E[i - 1] = r
            else: assert not r, 'the determinant is not divisible by p_2'
        items = [((i,) + e, v) for i, r in E.items() for e, v in r.items()]
    else: items = list(D.terms())
    n = max(e[6] for e, _ in items); f = {}
    if kind == 'small':
        for e, v in items: f[e] = f.get(e, 0) + v*5**(n - e[6])
    else:
        c0, den = (0, 1) if kind == 'unit' else (1, 5)       # c = (c0/den + v)/(1+v); multiply by den^n (1+v)^n
        table = []
        for m in range(n + 1):
            row = [0]*(n + 1)
            for i in range(m + 1):
                w = comb(m, i)*c0**(m - i)*den**(n - m + i)
                if w:
                    for j in range(n - m + 1): row[i + j] += w*comb(n - m, j)
            table.append(row)
        for e, v in items:
            for j, t in enumerate(table[e[6]]):
                if t: key = e[:6] + (j,); f[key] = f.get(key, 0) + v*t
    f = {e: v for e, v in f.items() if v}; low = tuple(min(e[i] for e in f) for i in range(7))
    return {tuple(a - b for a, b in zip(e, low)): v for e, v in f.items()}, low, n, scale


def certificate_ok(name, f, pairs, unit=10**6, bits=80):
    """every negative term is dominated by products of shares of positive terms (arithmetic-geometric mean)"""
    free = FREE.get(name, 7); mons = sorted(f); co = [f[m] for m in mons]; used = {}; got = {}
    for b, i, j, si, sj in pairs:
        B, X, Y = mons[b], mons[i], mons[j]
        if not (co[b] < 0 < co[i] and co[j] > 0 and si > 0 and sj >= 0): return False, 'sign'
        if any(X[t] + Y[t] != 2*B[t] for t in range(free)) or any(X[t] + Y[t] > 2*B[t] for t in range(free, 7)): return False, 'exponents'
        used[i] = used.get(i, 0) + si
        if i == j: g = (si*co[i]) << bits
        else: used[j] = used.get(j, 0) + sj; g = 2*isqrt((si*sj*co[i]*co[j]) << (2*bits))
        got[b] = got.get(b, 0) + g                           # lower bound of unit * 2^bits * (what the pair pays)
    if max(used.values()) > unit: return False, 'a term is spent twice'
    neg = [b for b in range(len(co)) if co[b] < 0]
    if any(got.get(b, 0) < (-co[b]*unit) << bits for b in neg): return False, 'a negative term is not covered'
    left = sum(1 for i in range(len(co)) if co[i] > 0 and used.get(i, 0) < unit)
    return left > 0, '%d terms, %d negative, %d pairs, %d positive terms left over' % (len(co), len(neg), len(pairs), left)


def class_point(name, rng, one=False):
    """a rational parameter point of the open domain with rational r_i; returns (x, r, c)"""
    q = lambda lo=1, hi=9: F(rng.randint(lo, hi), rng.randint(1, 9))
    s2, s3 = (F(1), F(1)) if one else (q(), q()); rest = [F(1)]*4 if one else [q() for _ in range(4)]
    if name == 'star' or name[0] == 'o':
        c = F(1, 2) if one else (F(rng.randint(1, 19), 20) if name == 'star' else F(rng.randint(5, 24), 25)); return [s2*s2, s3*s3] + rest, [F(1), s2, s3], c
    if name[:5] == 'chain': return [s2, s3] + rest, [F(1)]*3, F(1, 2) if one else F(rng.randint(1, 19), 20)
    c = F(1, 10) if one else F(rng.randint(1, 9), 50); box = [F(1, 2)]*3 if one else [F(rng.randint(1, 9), 10) for _ in range(3)]
    if name == 'regB': s2 = F(isqrt(int(2*c*400)) + 1, 20) + (0 if one else F(rng.randint(0, 9), 10)); return [s2*s2 - 2*c, s3*s3] + box + [F(0)], [F(1), s2, s3], c
    top = isqrt(int(2*c*10000)); s2, s3 = [F(rng.randint(1, top - 1), 100) if not one else F(top//2, 100) for _ in range(2)]
    return [s2*s2/(2*c), s3*s3/(2*c)] + box + [F(0)], [F(1), s2, s3], c


def actual_g(name, x, r, c):
    (p, q, R, k), kind = class_data(name); pt = x + [c]
    return mat(3, lambda i, j: p[i].value(pt) if i == j else r[i]*r[j]*q[i][j].value(pt)), k
def corrected(G, g, c):
    """region A: G2 - 2 u^2 k2 g11^3 E11 + u^2 k3 g11 g12 g13 (e2 e3' + e3 e2')"""
    u = c*c; G = [r[:] for r in G]; G[0][0] -= 2*u*u*K2*g[0][0]**3; e = u*u*K3*g[0][0]*g[0][1]*g[0][2]; G[1][2] += e; G[2][1] += e; return G
def det3(M):
    return (M[0][0]*(M[1][1]*M[2][2] - M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2] - M[1][2]*M[2][0]) + M[0][2]*(M[1][0]*M[2][1] - M[1][1]*M[2][0]))


def hessian_form(A, c, k):
    """the 6x6 matrix of F(T) in the basis E_ii, E_ij + E_ji"""
    base = []
    for i in range(3):
        for j in range(i, 3): base.append(mat(3, lambda a, b: 1 if (a, b) in ((i, j), (j, i)) else 0))
    dia = [form_F(A, T, c, k) for T in base]
    return [[dia[a] if a == b else (form_F(A, add(base[a], base[b]), c, k) - dia[a] - dia[b])/2 for b in range(6)] for a in range(6)]


def classify(g, c):
    """which class covers g (positive definite, no zero entry), after the sign flips and the exchange of slots 2 and 3; checks the parameters"""
    g = [r[:] for r in g]
    def swap(g): o = (0, 2, 1); return mat(3, lambda i, j: g[o[i]][o[j]])
    if g[0][1]*g[0][2]*g[1][2] > 0:
        g = mat(3, lambda i, j: abs(g[i][j])); cv = [g[(i + 1) % 3][(i + 2) % 3]*g[i][i] - g[i][(i + 1) % 3]*g[i][(i + 2) % 3] for i in range(3)]
        neg = [i for i in range(3) if cv[i] < 0]
        assert len(neg) <= 1
        if not neg:
            v1 = g[0][1]*g[0][2]/g[1][2]; r = [F(1), g[1][2]/g[0][2], g[1][2]/g[0][1]]; h = scal(1/v1, g); e = [h[i][i] - r[i]**2 for i in range(3)]
            assert min(e) >= 0 and all(h[i][j] == r[i]*r[j] for i in range(3) for j in range(3) if i != j); return 'star'
        if neg[0] == 2: g = swap(g); neg = [1]
        P, S, T = (0, 1, 2) if neg[0] == 1 else (1, 0, 2); h = scal(1/g[P][P], g)
        y1y1 = h[S][S] - h[P][S]**2; cP = h[S][T] - h[P][S]*h[P][T]                # y1^2 and y1 y2
        wn = h[P][S]*cP - h[P][T]*y1y1; zz = det3(h)/y1y1                        # y1^2 y2 w ; z^2
        assert min(y1y1, cP, wn, zz) > 0 and wn == -(h[P][T]*h[S][S] - h[P][S]*h[S][T]); return 'chain1' if neg[0] == 1 else 'chain2'
    if c >= C1:
        g = mat(3, lambda i, j: g[i][j] if i == j else -abs(g[i][j])); det = det3(g)
        r = [g[1][1]*g[2][2] - g[1][2]**2, g[0][2]*g[1][2] - g[0][1]*g[2][2], g[0][1]*g[1][2] - g[0][2]*g[1][1]]; eps = det/r[0]; r = [x/r[0] for x in r]
        mu_ = [-g[1][2]/(r[1]*r[2]), -g[0][2]/(r[0]*r[2]), -g[0][1]/(r[0]*r[1])]
        assert min(mu_) > 0 and eps > 0 and g[0][0] == r[1]**2*mu_[2] + r[2]**2*mu_[1] + eps and g[1][1] == mu_[2] + r[2]**2*mu_[0] and g[2][2] == mu_[1] + r[1]**2*mu_[0]
        m1, m2, m3 = mu_[0], min(mu_[1:]), max(mu_[1:]); return 'o123' if m1 <= m2 else ('o213' if m1 <= m3 else 'o231')
    assert all(g[i][j]**2 <= g[i][i]*g[j][j] for i in range(3) for j in range(3))
    return 'regB' if max(g[1][1], g[2][2]) >= 2*c*g[0][0] else 'regA'


def region_A_point(rng):
    while True:
        c = F(rng.randint(1, 20), 100); s = [F(1), F(rng.randint(1, 40), 100), F(rng.randint(1, 40), 100)]; r = [F(rng.randint(-99, 99), 100) for _ in range(3)]
        A = [[s[0]**2, s[0]*s[1]*r[0], s[0]*s[2]*r[1]], [s[0]*s[1]*r[0], s[1]**2, s[1]*s[2]*r[2]], [s[0]*s[2]*r[1], s[1]*s[2]*r[2], s[2]**2]]
        if not is_psd(A, True): continue
        g = mul(A, A)
        if g[0][1]*g[0][2]*g[1][2] < 0 and max(g[1][1], g[2][2]) <= 2*c*g[0][0]:
            sg = [1, 1 if g[0][1] > 0 else -1, 1 if g[0][2] > 0 else -1]; f = lambda M: mat(3, lambda i, j: sg[i]*sg[j]*M[i][j]); return f(A), f(g), c


FAILURE = dict(c=F(1, 20), x=F(-247502, 10**9))                # archived point where the gradient of p_2 is not PSD on the image of Q
def failure_point(x=FAILURE['x'], c=FAILURE['c'], h=F(1, 10**9)):
    A = [[F(1), x, F(99, 400000)], [x, F(2*10**9), F(1)], [F(99, 400000), F(1), F(1, 40000)]]; s = [F(1), h, F(1)]; return mat(3, lambda i, j: s[i]*s[j]*A[i][j]), c


def part_D(rng, data):
    ok = True
    for _ in range(40):
        c = F(rng.randint(1, 19), 20); k = rng.randint(0, 2); X = [[F(x) for x in r] for r in rand_psd(rng, 3, 4)]; Y = mat(3, lambda i, j: F(0))
        for i in range(3):
            for j in range(i, 3): Y[i][j] = Y[j][i] = F(rng.randint(-5, 5))
        P = [X, Y, mat(3, lambda i, j: F(0))]                # Taylor coefficients of Q^3(X + tY)
        for _ in range(3): a = [deph(M, c) for M in P]; P = [mul(a[0], a[0]), anti(a[0], a[1]), add(anti(a[0], a[2]), mul(a[1], a[1]))]
        ok &= ell(P[2], k, c) == form_F(deph(X, c), deph(Y, c), c, k)
    report('D1 second variation F(T) = Tr(G2 T^2) + Tr(G1 B1^2) + Tr(Delta R1^2)', ok, '40 exact cases')
    x1, x2, x3, c = V[0], V[1], V[2], V[6]; u = c*c; xs = [x1, x2, x3]; dk = [ONE, u, u]
    lhs = sum((xs[i]*xs[j]*(2*dk[i] if i == j else u*(dk[i] + dk[j])) for i in range(3) for j in range(3)), ZERO); al, be = (1 - u)*x1, u*(x1 + x2 + x3)
    ok = lhs == 2*u*(1 - u)*(x1*x1 + x2*x2 + x3*x3) + al*al + be*be + (al + be)*(al + be)
    report('D2 K is positive definite', ok, 'polynomial identity; so G1 = K o B^2 >= 0')

    seen = {}
    for t in range(3000):
        c = F(rng.randint(1, 19), 100) if t % 2 else F(rng.randint(20, 99), 100); s = [F(1), F(rng.randint(1, 30), rng.randint(1, 60)), F(rng.randint(1, 30), rng.randint(1, 60))]
        L = [[rng.randint(-9, 9) for _ in range(3)] for _ in range(3)]; g = mat(3, lambda i, j: s[i]*s[j]*sum(a*b for a, b in zip(L[i], L[j])))
        if det3(g) == 0 or 0 in (g[0][1], g[0][2], g[1][2]): continue
        nm = classify(g, c); seen[nm] = seen.get(nm, 0) + 1
    report('D3 every random positive definite g falls into one of the eight classes', set(seen) == set(CLASSES), ', '.join('%s %d' % (n, seen.get(n, 0)) for n in CLASSES))

    for name in CLASSES:
        f, low, n, scale = class_polynomial(name); (p, q, R, k), kind = class_data(name); M = class_matrix(name)[5]; good = True
        for _ in range(2):
            x, r, c = class_point(name, rng); g, k = actual_g(name, x, r, c); G = G_matrices(g, c, k)[2]
            if name == 'regA': G = corrected(G, g, c)
            pt = x + [c]; good &= all(scale*G[i][j] == M[i][j].value(pt)*(1 if i == j else r[i]*r[j]) for i in range(3) for j in range(3))
            v = {'unit': c/(1 - c), 'large': (c - C1)/(1 - c), 'small': 5*c}[kind]; pt = x + [v]; pw = [[F(1)] for _ in range(7)]
            for i in range(7):
                for _ in range(max(e[i] for e in f) + low[i]): pw[i].append(pw[i][-1]*pt[i])
            val = F(0)
            for e, co in f.items():
                t = co
                for i in range(7):
                    if e[i]: t = t*pw[i][e[i]]
                val += t
            for i in range(7): val *= pw[i][low[i]]
            factor = scale**3*{'unit': (1 + v)**n, 'large': (5*(1 + v))**n, 'small': 5**n}[kind]
            good &= val*(p[1].value(x + [c]) if name == 'regB' else 1) == factor*det3(G)
        x, r, c = class_point(name, rng, True); g, k = actual_g(name, x, r, c); G = G_matrices(g, c, k)[2]
        if name == 'regA': G = corrected(G, g, c)
        report('D4 %s: polynomial agrees with det of the matrix' % name, good, 'two random rational points')
        ok, msg = certificate_ok(name, f, data['classes'][name], data['unit']); report('   coefficient certificate, so det > 0', ok, msg)
        report('   positive definite at one point', is_psd(G, True), 'so positive definite on the whole class')

    u = F(1, 25); k1 = 2 - u - u*u; top = F(26650, 10000); P = 1 + 4*C1
    ok = (top - F(7, 5))**2 >= 4*F(2, 5) and k1/top >= K3 and 1 + P/(1 - u) <= K2
    report('D5 constants of region A', ok, '(1+sqrt(2/5))^2 <= 2.665, kappa1/2.665 = %.4f >= 7/10, 1+1.8/0.96 = %.3f <= 3' % (k1/top, 1 + P/(1 - u)))
    cnt = bad2 = 0
    for _ in range(400):
        A, g, c = region_A_point(rng); G2 = G_matrices(g, c)[2]; H = corrected(G2, g, c); T = mat(3, lambda i, j: F(0)); bad2 += not is_psd(G2)
        for i in range(3):
            for j in range(i, 3): T[i][j] = T[j][i] = F(rng.randint(-9, 9), rng.choice([1, 10, 100]))
        if not (A[0][1]*(A[0][0] + A[1][1]) >= g[0][1] > 0 and A[0][2]*(A[0][0] + A[2][2]) >= g[0][2] > 0 > A[1][2]): report('D6 sign lemma', False, str((A, c)))
        if form_F(A, T, c) < dot(H, mul(T, T)) or not is_psd(H, True): report('D6 region A', False, str((A, T, c)))
        cnt += 1
    report('D6 region A: sign lemma, F(T) >= Tr(corrected G2 T^2), corrected G2 > 0', True, '%d exact cases' % cnt)

    A, c = failure_point(); g = mul(A, A); G2 = G_matrices(g, c)[2]
    ok = is_psd(A, True) and det3(G2) < 0 and is_psd(hessian_form(A, c, 0))
    report('D7 archived point c = 1/20 where G2 itself is not PSD', ok, 'the full second variation is PSD there')
    cnt = 0
    for t in range(300):
        if t < 60: A, c = failure_point(F(-247502 + rng.randint(-40, 40), 10**9)); k = 0
        elif t < 150: A, g, c = region_A_point(rng); k = 0
        else:
            c = F(rng.randint(1, 99), 100); s = [F(1), F(rng.randint(1, 30), rng.randint(1, 60)), F(rng.randint(1, 30), rng.randint(1, 60))]; X = rand_psd(rng, 3, 6); k = rng.randint(0, 2)
            A = mat(3, lambda i, j: s[i]*s[j]*X[i][j])
            if det3(A) == 0: continue
        if not is_psd(hessian_form(A, c, k)): report('D8 second variation', False, str((A, c, k)))
        cnt += 1
    report('D8 second variation of p_3 is PSD at rational points', True, '%d exact 6x6 matrices' % cnt)
    cnt = 0
    for _ in range(300):
        ca, cb = rand_c(rng); X, Y = rand_psd(rng, 3, 30, rng.choice([1, 2, 3])), rand_psd(rng, 3, 30, rng.choice([1, 2, 3]))
        if defect(X, Y, ca, cb, 3, 30)[0] > 0: report('D9 subadditivity', False, str((X, Y, ca, cb)))
        cnt += 1
    report('D9 N_3 subadditive at random pairs on three slots', True, '%d pairs' % cnt)


# ================================================================ E: the example of the book
def part_E(rng):
    R = [[9, 6], [6, 4]]
    def poly_rung(n):                                        # 23^(2^n) p_n^(1)(R) as a polynomial in u: list of coefficients
        c = V[6]; M = [[Poly.of(x) for x in r] for r in R]
        for _ in range(n):
            A = mat(2, lambda i, j: M[i][j] if i == j else c*M[i][j]); M = mat(2, lambda i, j: sum((A[i][l]*A[l][j] for l in range(2)), ZERO))
        p = M[0][0] + c*c*M[1][1]; out = {}
        for e, v in p.terms(): out[e[6]] = v
        assert all(e % 2 == 0 for e in out); return [out.get(2*i, 0) for i in range(max(out)//2 + 1)]
    want = [43046721, 76593040, 131442408, 148430340, 213693588, 170985168, 31539456]; got = poly_rung(3)
    report('E1 the polynomial of N_3 printed in the book', got == want and min(got) >= 0, 'coefficients in c^2')
    line = []; ok = True
    for n, lo, hi in ((1, 5497, 5498), (2, 5885, 5886), (3, 6021, 6022), (4, 6052, 6053), (5, 6058, 6059), (6, 6059, 6060)):
        co = poly_rung(n); val = lambda c: sum(a*(c*c)**i for i, a in enumerate(co))
        ok &= min(co) >= 0 and val(F(lo, 10**4)) < 10**(2**n) < val(F(hi, 10**4)); line.append('N_%d %.4f..%.4f' % (n, lo/10**4, hi/10**4))
    report('E2 thresholds of the rungs (rho_33 = 10/23 > N_n(R))', ok, ', '.join(line))
    a = 10; yes = g_up(R, 6059, 10**4, 12, 12); no = g_low(R, 6060, 10**4, 12, 12); unit = 10**12*10**8
    report('E3 rho_33 > G(R) at c = 0.6059, rho_33 < G(R) at c = 0.6060', yes < a*unit < no, 'G(23 R) <= %.7f and >= %.7f' % (yes/unit, no/unit))
    S = [[9, 6, 3], [6, 4, 2], [3, 2, 10]]; res = []
    for ca, cb in ((6426, 10**4), (6427, 10**4)):
        M = S; w = None
        for n in range(16):
            T = tr(M)
            for i in range(3):
                if 2*M[i][i] > T: w = (i + 1, n)
            if w: break
            M = iterate_int(M, ca, cb, 1)
        res.append((ca/cb, w))
    report('E4 the winner changes between c = 0.6426 and c = 0.6427', res[0][1] is not None and res[1][1] is not None and res[0][1][0] == 3 and res[1][1][0] == 1, 'exact orbits: slot %d passes one half after %d beats, slot %d after %d' % (res[0][1] + res[1][1]))
    low = g_low(R, 6426, 10**4, 12, 12)
    report('E5 at c = 0.6426 slot 3 wins although rho_33 < G(R): the criterion is not necessary', low > a*unit, 'G(23 R) >= %.7f > 10' % (low/unit))


# ================================================================ F: the checks reject damaged data
def part_F(data):
    f = class_polynomial('chain1')[0]; good = data['classes']['chain1']; unit = data['unit']; b0 = good[0][0]
    tries = {'missing pair': [p for p in good if p[0] != b0], 'shares too small': [[b, i, j, si//10, sj//10] if b == b0 else [b, i, j, si, sj] for b, i, j, si, sj in good],
             'a term spent twice': good + [good[0]]*(unit//good[0][3] + 1), 'wrong exponent': [[good[0][0], good[0][1] + 1] + good[0][2:]] + good[1:]}
    ok = certificate_ok('chain1', f, good, unit)[0] and not any(certificate_ok('chain1', f, bad, unit)[0] for bad in tries.values())
    report('F1 damaged certificates are rejected', ok, ', '.join(tries))
    f = class_polynomial('regA', 0, 0)[0]; pos = [m for m in f if f[m] > 0]
    def has_pair(b):
        near = [m for m in pos if all(x <= 2*y for x, y in zip(m, b))]
        return any(all(x + z <= 2*y for x, z, y in zip(m1, m2, b)) for i, m1 in enumerate(near) for m2 in near[i:])
    lonely = sum(1 for b in f if f[b] < 0 and not has_pair(b))
    try: r = certificate_ok('regA', f, data['classes']['regA'], unit)[0]
    except IndexError: r = False
    report('F2 without the correction (k2 = k3 = 0) region A is not certified', not r and lonely > 0, '%d negative terms admit no pair at all; G2 itself is not PSD there (D7)' % lonely)
    a, b = PAIR_A['c']; X1, X2 = PAIR_A['X1'], PAIR_A['X2']
    report('F3 the pair of C1 does not violate N_3 at c = 1/2', defect(X1, X2, 1, 2, 3, 40)[1] <= 0)


def main():
    parts = sys.argv[1].upper() if len(sys.argv) > 1 else 'ABCDEF'
    data = json.load(open(os.path.splitext(os.path.abspath(__file__))[0] + '.json'))
    if 'A' in parts: part_A(random.Random(1))
    if 'B' in parts: part_B(random.Random(2))
    if 'C' in parts: part_C(random.Random(3))
    if 'D' in parts: part_D(random.Random(4), data)
    if 'E' in parts: part_E(random.Random(5))
    if 'F' in parts: part_F(data)
    print('%d checks' % COUNT[0])
    print('all checks passed')


if __name__ == '__main__':
    main()
