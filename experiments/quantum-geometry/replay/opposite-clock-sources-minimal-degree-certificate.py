#!/usr/bin/env python3
"""Replay for the note "Opposite clock sources with the same seven moments: the minimal degree".

Requirements: Python 3.10 or later and python-flint (exact polynomials over Q,
factorisation, and arb ball arithmetic with certified root enclosures).
The option --full also needs sympy and mpmath.

Sections, in order: the degree-29 pair printed on the page, recomputed with
the formulas below; the Hankel bound; the exact enumeration of three-value
types (lower bounds 23 for symmetric sources and 19 for all real sources);
the symmetric degree-23 pair; the degree-19 pair with common drift 117/100;
the zero-drift degree-21 pair; with --full, an independent recomputation of
every type with sympy.  The options --threshold-sym and --threshold-gen
replace 3/350 and 3/175 in the enumeration, for mutation tests.

Every check prints one line starting with [ok] or [FAIL].  When all checks pass
the last line is "RESULT: as stated" and the exit status is 0; otherwise the
last line is "RESULT: FAILED" and the exit status is 1.

Notation.  A real source of degree n+1 is P(z) = z prod_{j=1}^n (1 - sqrt(c) v_j z)
with real nonzero v_j, normalised moments p_k = sum_j v_j^k.  The balanced
doubly critical slice is p_2 = 1, p_3 = 0, p_4 = 1/5, p_6 = 2/35, and
D = 175 p_8 - 3.  In the symmetric family v = (+-sqrt(q_j)), j = 1..m, so the
slice reads sum q = 1/2, sum q^2 = 1/10, sum q^3 = 1/35 and D = 350 sum q^4 - 3.

Weighted three-value systems.  With w_j = v_j^2 the slice gives
sum w = 1, sum w^2 = 1/5, sum w^3 = 2/35 and p_8 = sum w^4.  A multiplicity
type k = (k1,k2,k3) asks for values y_i with sum_i k_i y_i^p = M_p (p = 1,2,3),
M = (1, 1/5, 2/35).  The symmetric family is the set of even types
(2a,2b,2c), with y = q.
"""

import argparse
import sys
import time
from fractions import Fraction as Fr

from flint import arb, ctx, fmpq, fmpq_poly, fmpz_poly

T0 = time.time()
FAILED = []
COUNT = [0]


def check(ok, text):
    COUNT[0] += 1
    print(('[ok] ' if ok else '[FAIL] ') + text, flush=True)
    if not ok:
        FAILED.append(text)


MW = (fmpq(1), fmpq(1, 5), fmpq(2, 35))   # targets sum k y, sum k y^2, sum k y^3
Y1 = fmpq_poly([0, 1])


# ---------------------------------------------------------------------------
# 1. Hankel bound for every real source on the slice
# ---------------------------------------------------------------------------

def hankel_bound(K):
    """Smallest p_8 allowed by positivity of the 3x3 Hankel matrix of the
    counting measure of w = v^2 with total mass K: Schur complement."""
    M0, M1, M2, M3 = Fr(K), Fr(1), Fr(1, 5), Fr(2, 35)
    det = M0 * M2 - M1 * M1
    return (M2 * M2 * M2 - 2 * M1 * M2 * M3 + M0 * M3 * M3) / det


def section_hankel():
    ok = all(175 * hankel_bound(K) - 3 == Fr(14 - K, 7 * (K - 5)) for K in range(6, 61))
    check(ok, 'Schur complement of the Hankel matrix of w = v^2 (mass K, moments 1, 1/5, 2/35): '
              'D >= (14-K)/(7(K-5)) for K = 6..60 nonzero roots')
    # K <= 5: sum w^2 >= (sum w)^2/K, with equality only for equal w, which gives sum w^3 = 1/25.
    check(all(Fr(1, K) > Fr(1, 5) for K in range(1, 5)) and Fr(5, 125) != Fr(2, 35),
          'K <= 4 nonzero roots: sum w^2 >= 1/K > 1/5; K = 5: equality forces w = 1/5 and '
          'sum w^3 = 1/25 != 2/35; so the slice needs K >= 6')
    # K = 14: equality needs a two-point measure; its atoms solve y^2 - a y - b = 0
    K = 14
    b = (Fr(1, 5) - Fr(2, 7)) / (K - 5)      # from 1/5 = a + K b, 2/35 = a/5 + b, a = 2/7 - 5 b
    a = Fr(2, 7) - 5 * b
    disc = a * a + 4 * b
    num, den = disc.numerator, disc.denominator
    from math import isqrt
    square = isqrt(num) ** 2 == num and isqrt(den) ** 2 == den
    check(not square and disc > 0,
          'K = 14: the only two-point measure with these moments has atoms '
          f'(a +- sqrt({disc}))/2 with a = {a}; the discriminant is not a rational square, so its '
          'weights are irrational, equality is impossible and D > 0 for every source with at most 14 '
          'nonzero roots')


# ---------------------------------------------------------------------------
# 2. Exact elimination and ball isolation for three-value types
# ---------------------------------------------------------------------------

def _clean(d):
    return {e: c for e, c in d.items() if not c.is_zero()}


def bmul(a, b):
    out = {}
    for i, ai in a.items():
        for j, bj in b.items():
            out[i + j] = out.get(i + j, fmpq_poly([])) + ai * bj
    return _clean(out)


def badd(a, b, s=1):
    out = dict(a)
    for j, bj in b.items():
        out[j] = out.get(j, fmpq_poly([])) + s * bj
    return _clean(out)


def bscale(a, s):
    return _clean({e: s * c for e, c in a.items()})


def bpow(a, e):
    r = {0: fmpq_poly([1])}
    for _ in range(e):
        r = bmul(r, a)
    return r


def reduce_mod(h, A, B, C):
    """Remainder of h (dict: power of y2 -> polynomial in y1) modulo
    A y2^2 + B y2 + C, where A is a nonzero rational."""
    h = dict(h)
    while h and max(h) >= 2:
        d = max(h)
        c = h.pop(d)
        h[d - 1] = h.get(d - 1, fmpq_poly([])) - c * B / A
        h[d - 2] = h.get(d - 2, fmpq_poly([])) - c * C / A
        h = _clean(h)
    return h.get(1, fmpq_poly([])), h.get(0, fmpq_poly([]))


def ev(p, x):
    r = arb(0)
    for c in reversed(p.coeffs()):
        r = r * x + arb(c)
    return r


def type_system(k, M=MW):
    """y3 = (M1 - k1 y1 - k2 y2)/k3 eliminated; returns g2, g3 and F = sum k y^4."""
    k1, k2, k3 = k
    y1 = {0: Y1}
    y2 = {1: fmpq_poly([1])}
    L = {0: (M[0] - k1 * Y1) / k3, 1: fmpq_poly([fmpq(-k2, k3)])}

    def P(p):
        s = bscale(bpow(y1, p), k1)
        s = badd(s, bscale(bpow(y2, p), k2))
        return badd(s, bscale(bpow(L, p), k3))
    g2 = badd(P(2), {0: fmpq_poly([M[1]])}, -1)
    g3 = badd(P(3), {0: fmpq_poly([M[2]])}, -1)
    return g2, g3, P(4)


def solve_type(k, prec=192):
    """All real solutions of the type-k system (k2 != k3), each as arb balls
    (y1, y2, y3) with an enclosure of F.  y2 = -c0(y1)/c1(y1) where
    c1 y2 + c0 is the remainder of g3 modulo g2, and y1 runs over the real
    roots of the resultant A c0^2 - B c0 c1 + C c1^2."""
    old = ctx.prec
    ctx.prec = prec
    try:
        g2, g3, F = type_system(k)
        A = g2[2].coeffs()[0]
        B = g2.get(1, fmpq_poly([]))
        C = g2.get(0, fmpq_poly([]))
        c1, c0 = reduce_mod(g3, A, B, C)
        f1, f0 = reduce_mod(F, A, B, C)
        R = A * c0 * c0 - B * c0 * c1 + C * c1 * c1
        if R.is_zero():
            raise RuntimeError(f'type {k}: the system is not zero-dimensional')
        sols = []
        _, facs = fmpz_poly(R.numer().coeffs()).factor()
        for phi, _m in facs:
            if phi.degree() < 1:
                continue
            if fmpq_poly(phi.coeffs()).gcd(c1).degree() > 0:
                raise RuntimeError(f'type {k}: c1 vanishes at a root of the resultant')
            for r, _mm in phi.complex_roots():
                if not r.imag == 0:      # real roots are returned with exact zero imaginary part
                    continue
                x1 = r.real
                c1v = ev(c1, x1)
                if c1v.contains(0):
                    raise RuntimeError(f'type {k}: precision too low')
                x2 = -ev(c0, x1) / c1v
                x3 = (arb(MW[0]) - k[0] * x1 - k[1] * x2) / k[2]
                sols.append(((x1, x2, x3), ev(f1, x1) * x2 + ev(f0, x1)))
        return sols, R
    finally:
        ctx.prec = old


def equal_type(kk):
    """Type (kk,kk,kk): Newton's identities fix the cubic of the values."""
    p1, p2, p3 = [x / kk for x in MW]
    e1 = p1
    e2 = (e1 * p1 - p2) / 2
    e3 = (e2 * p1 - e1 * p2 + p3) / 3
    cub = fmpq_poly([-e3, e2, -e1, 1])
    return sum(1 for r, _ in fmpz_poly(cub.numer().coeffs()).complex_roots() if r.imag == 0)


def sgn(x):
    if x > 0:
        return 1
    if x < 0:
        return -1
    raise RuntimeError('undecided sign; raise the precision')


def two_value_gcd(K1, K2):
    y2 = (MW[0] - K1 * Y1) / K2
    g2 = K1 * Y1 ** 2 + K2 * y2 ** 2 - MW[1]
    g3 = K1 * Y1 ** 3 + K2 * y2 ** 3 - MW[2]
    return g2.gcd(g3).degree()


def multisets(nmax):
    for s in range(3, nmax + 1):
        for k1 in range(1, s // 3 + 1):
            for k2 in range(k1, (s - k1) // 2 + 1):
                k3 = s - k1 - k2
                if k3 >= k2:
                    yield (k1, k2, k3)


def enumerate_types(nmax):
    """Return {multiset type: list of (F ball, values)} over feasible solutions
    (all three values positive) and the number of distinct real solutions.
    When two multiplicities agree the order puts them first (k1 = k2 != k3),
    and each point appears twice, as (y1, y2) and (y2, y1); only y1 < y2 is
    kept (y1 = y2 would be a two-value solution, excluded separately)."""
    table, nreal = {}, 0
    for k in multisets(nmax):
        a, b, c = k
        if a == b == c:
            if equal_type(a) == 3:
                raise RuntimeError(f'type {k}: unexpected three real values')
            table[k] = []
            continue
        order = (b, c, a) if b == c else (a, b, c)
        sols, _ = solve_type(order)
        feas = []
        for ys, F in sols:
            if order[0] == order[1] and sgn(ys[1] - ys[0]) < 0:
                continue
            nreal += 1
            signs = [sgn(y) for y in ys]
            if all(s == 1 for s in signs):
                feas.append((F, ys, order))
        table[k] = feas
    return table, nreal


def extremes(table, N, keep):
    """Candidates with total multiplicity <= N; the smallest and the largest,
    certified: every other candidate ball lies strictly above the smallest and
    strictly below the largest."""
    cands = [(F, k, ys, order) for k, fl in table.items() if sum(k) <= N and keep(k)
             for (F, ys, order) in fl]
    if not cands:
        return None
    lo = min(cands, key=lambda c: c[0].mid())
    hi = max(cands, key=lambda c: c[0].mid())
    if not all(c is lo or c[0] > lo[0] for c in cands) or not all(c is hi or c[0] < hi[0] for c in cands):
        raise RuntimeError(f'N = {N}: extremal candidate not separated; raise the precision')
    return cands, lo, hi


def section_enumeration(nmax, thr_sym, thr_gen):
    bad = [(K1, K2) for K1 in range(1, nmax) for K2 in range(1, nmax + 1 - K1)
           if two_value_gcd(K1, K2) > 0]
    one = [K for K in range(1, nmax + 1)
           if K * (MW[0] / K) ** 2 == MW[1] and K * (MW[0] / K) ** 3 == MW[2]]
    check(not bad and not one,
          f'no solution with one or two distinct positive values for total multiplicity <= {nmax}: '
          'at a minimiser or maximiser the three constraint gradients are independent')
    t = time.time()
    table, nreal = enumerate_types(nmax)
    nfeas = sum(len(v) for v in table.values())
    check(True, f'{len(table)} three-value types with total multiplicity <= {nmax} solved exactly '
                f'({nreal} real solutions, {nfeas} with three positive values, every sign certified '
                f'in ball arithmetic; types (k,k,k) have one real value only) in {time.time() - t:.1f} s')

    def sign_vs(F, thr, scale):
        return sgn(scale * F - scale * arb(thr))

    # symmetric family: even types, q = y, sum q^4 = F/2
    def sym(k):
        return all(x % 2 == 0 for x in k)
    rows = []
    for m in range(1, nmax // 2 + 1):
        ex = extremes(table, 2 * m, sym)
        rows.append((m, ex))
    infeas = [m for m, ex in rows if ex is None]
    check(infeas == list(range(1, 7)),
          'symmetric family: the slice sum q = 1/2, sum q^2 = 1/10, sum q^3 = 1/35 has no point with '
          f'm <= 6 coordinates (infeasible m: {infeas})')
    for m, ex in rows:
        if ex is None or m > 12:
            continue
        cands, lo, hi = ex
        neg = [c for c in cands if sign_vs(c[0] / 2, thr_sym, 1) < 0]
        qt = tuple(x // 2 for x in sorted(lo[1]))
        line = (f'symmetric m = {m}: min sum q^4 = {(lo[0] / 2).mid().str(11)} at q-multiplicities {qt}, '
                f'max sum q^4 = {(hi[0] / 2).mid().str(11)}; ')
        if m <= 10:
            check(not neg, line + f'every candidate has sum q^4 > {thr_sym}, so D > 0 on the closed slice')
        else:
            check(bool(neg), line + f'some candidate has sum q^4 < {thr_sym} (D < 0)')
    # general real roots: all types (relaxation that ignores p_1, p_3, p_5, p_7)
    infg = [N for N in range(1, 19) if extremes(table, N, lambda k: True) is None]
    check(infg == list(range(1, 8)),
          f'general real roots: sum w = 1, sum w^2 = 1/5, sum w^3 = 2/35 has no nonnegative solution with '
          f'at most 7 nonzero w (infeasible N: {infg})')
    for N in range(8, 19):
        cands, lo, hi = extremes(table, N, lambda k: True)
        neg = [c for c in cands if sign_vs(c[0], thr_gen, 1) < 0]
        line = (f'general real roots, N = {N} nonzero roots: min p_8 = {lo[0].mid().str(11)} at '
                f'w-multiplicities {tuple(sorted(lo[1]))}; ')
        if N <= 17:
            check(not neg, line + f'every candidate has p_8 > {thr_gen}, so D > 0 for every source with '
                                  f'{N} nonzero roots (any p_1, p_3, p_5, p_7)')
        else:
            check(bool(neg), line + f'some candidate has p_8 < {thr_gen}')
    return table


# ---------------------------------------------------------------------------
# 3. Exact certificates
# ---------------------------------------------------------------------------

def isolate(f, lo, hi, n_grid, width):
    pts = [lo + (hi - lo) * Fr(i, n_grid) for i in range(n_grid + 1)]
    vals = [f(x) for x in pts]
    if any(v == 0 for v in vals):
        raise RuntimeError('grid point is a root')
    out = []
    for (a, fa), (b, fb) in zip(zip(pts, vals), zip(pts[1:], vals[1:])):
        if (fa < 0) != (fb < 0):
            while b - a > width:
                mid = (a + b) / 2
                fm = f(mid)
                if fm == 0:
                    raise RuntimeError('rational root')
                if (fm < 0) == (fa < 0):
                    a, fa = mid, fm
                else:
                    b = mid
            out.append((a, b))
    return out


def cubic_completion(t):
    """The recipe of the page: three roots of X^3 - A X^2 + U X - V restore
    sum q = 1/2, sum q^2 = 1/10, sum q^3 = 1/35; Newton gives sum q^4."""
    A = Fr(1, 2) - sum(t)
    C2 = Fr(1, 10) - sum(x * x for x in t)
    E = Fr(1, 35) - sum(x ** 3 for x in t)
    U = (A * A - C2) / 2
    V = (E - A * C2 + U * A) / 3
    S4 = A * E - U * C2 + V * A + sum(x ** 4 for x in t)
    return (A, U, V), S4


def cubic_value(AUV, X):
    A, U, V = AUV
    return X ** 3 - A * X ** 2 + U * X - V


def ball_cubic_check(AUV, t, D):
    """Independent recomputation in ball arithmetic: three certified real
    roots, power sums 1/2, 1/10, 1/35 and the value of D."""
    A, U, V = AUV
    old = ctx.prec
    ctx.prec = 256
    try:
        cub = fmpq_poly([fmpq(-V.numerator, V.denominator), fmpq(U.numerator, U.denominator),
                         fmpq(-A.numerator, A.denominator), 1])
        roots = [r for r, _ in fmpz_poly(cub.numer().coeffs()).complex_roots()]
        real = [r.real for r in roots if r.imag == 0]
        q = [arb(fmpq(x.numerator, x.denominator)) for x in t] + real
        s = {k: sum((x ** k for x in q), arb(0)) for k in range(1, 5)}
        return (len(real) == 3
                and s[1].contains(arb(fmpq(1, 2))) and s[2].contains(arb(fmpq(1, 10)))
                and s[3].contains(arb(fmpq(1, 35)))
                and (350 * s[4] - 3).contains(arb(fmpq(D.numerator, D.denominator))))
    finally:
        ctx.prec = old


def section_page_pair():
    """The degree-29 pair printed on the page, recomputed with the same formulas."""
    d = Fr(1, 10 ** 6)
    data = {
        'plus': ([Fr(27, 1000) + j * d for j in range(1, 5)] + [j * d for j in range(1, 8)],
                 [(28132272, 28132273), (59224196, 59224197), (304605531, 304605532)],
                 Fr(46021381267524630113, 2500000000000000000000)),
        'minus': ([Fr(1, 100) + j * d for j in range(1, 12)],
                  [(4841634, 4841635), (81354516, 81354517), (303737848, 303737849)],
                  Fr(-14190153570887981827, 2500000000000000000000)),
    }
    for name, (t, ivs, Dpage) in data.items():
        AUV, S4 = cubic_completion(t)
        D = 350 * S4 - 3
        ok = all(cubic_value(AUV, Fr(a, 10 ** 9)) * cubic_value(AUV, Fr(b, 10 ** 9)) < 0 for a, b in ivs)
        ok = ok and all(not (Fr(a, 10 ** 9) <= x <= Fr(b, 10 ** 9)) for a, b in ivs for x in t)
        check(ok and D == Dpage and ball_cubic_check(AUV, t, D),
              f'degree-29 source "{name}" of the page: the cubic changes sign on the three printed intervals, '
              f'which avoid the eleven weights, and D = 350 sum q^4 - 3 = {D}, the printed value')


def section_symmetric_certificate():
    d = Fr(1, 10 ** 6)
    data = {
        'minus': ([Fr(13129, 10 ** 6) + (j - Fr(9, 2)) * d for j in range(1, 9)],
                  [(13129178, 13129179), (77896810, 77896811), (303942011, 303942012)]),
        'plus': ([j * d for j in range(1, 5)] + [Fr(27236, 10 ** 6) + j * d for j in range(1, 5)],
                 [(27207101, 27207102), (59223176, 59223177), (304605721, 304605722)]),
    }
    expect = {'minus': Fr(-1949920165310641453, 4 * 10 ** 22),
              'plus': Fr(92073450599356421989, 5 * 10 ** 21)}
    for name, (t, ivs) in data.items():
        AUV, S4 = cubic_completion(t)
        ivq = [(Fr(a, 10 ** 9), Fr(b, 10 ** 9)) for a, b in ivs]
        ok = (all(cubic_value(AUV, a) * cubic_value(AUV, b) < 0 for a, b in ivq)
              and all(a > 0 for a, _ in ivq)
              and all(b1 < a2 for (_, b1), (a2, _) in zip(ivq, ivq[1:]))
              and all(not (a <= x <= b) for a, b in ivq for x in t)
              and len(set(t)) == len(t) and all(x > 0 for x in t))
        D = 350 * S4 - 3
        ok = ok and D == expect[name] and (D < 0 if name == 'minus' else D > 0) and ball_cubic_check(AUV, t, D)
        roots = ', '.join(f'({a}, {b})/10^9' for a, b in ivs)
        check(ok, f'symmetric degree-23 source "{name}": 8 rational weights and the three roots of '
                  f'X^3 - A X^2 + U X - V in {roots}; 11 distinct positive weights; Newton gives '
                  f'sum q^4 = {S4} and D = {D} ~ {float(D):.6e} (also contained in the ball sums '
                  f'over certified roots)')


def complete7(P, t):
    """Fixed rational coordinates t; the remaining seven coordinates are the
    roots of X^7 - e1 X^6 + ... - e7, where e comes from the power sums
    P_k - sum t^k (k = 1..7) by Newton's identities.  Returns the coefficients
    and p_8 of all coordinates (Newton's identity for k = 8, e_8 = 0)."""
    pis = {k: P[k] - sum(x ** k for x in t) for k in range(1, 8)}
    e = [Fr(1)]
    for k in range(1, 8):
        e.append(sum((-1) ** (i - 1) * e[k - i] * pis[i] for i in range(1, k + 1)) / k)
    coeffs = [(-1) ** i * e[i] for i in range(8)]
    p8 = sum(x ** 8 for x in t) + sum((-1) ** (i - 1) * e[i] * pis[8 - i] for i in range(1, 8))
    return coeffs, p8


def certify7(P, t, expect_D, sign):
    """Exact check that t (distinct, nonzero) and seven real roots give
    distinct nonzero real coordinates with power sums P_1..P_7 and the
    expected D; then an independent ball-arithmetic recomputation of the
    roots and of p_1..p_8 from the polynomial alone."""
    coeffs, p8 = complete7(P, t)

    def f(X):
        r = Fr(0)
        for cc in coeffs:
            r = r * X + cc
        return r
    ivs = isolate(f, Fr(-1), Fr(1), 20000, Fr(1, 10 ** 12))
    ok = (len(set(t)) == len(t) and all(x != 0 for x in t)
          and len(ivs) == 7 and all(not (a <= 0 <= b) for a, b in ivs)
          and all(not (a <= x <= b) for a, b in ivs for x in t)
          and all(b1 < a2 for (_, b1), (a2, _) in zip(ivs, ivs[1:])))
    D = 175 * p8 - 3
    ok = ok and D == expect_D and (D < 0 if sign < 0 else D > 0)
    # ball arithmetic: certified roots of the polynomial (real roots carry an exact zero imaginary part)
    old = ctx.prec
    ctx.prec = 256
    try:
        poly = fmpq_poly([fmpq(c.numerator, c.denominator) for c in reversed(coeffs)])
        roots = [r for r, _ in fmpz_poly(poly.numer().coeffs()).complex_roots()]
        real = [r.real for r in roots if r.imag == 0]
        coords = [arb(fmpq(x.numerator, x.denominator)) for x in t] + real
        sums = {k: sum((x ** k for x in coords), arb(0)) for k in range(1, 9)}
        ok = (ok and len(roots) == 7 and len(real) == 7
              and all(sums[k].contains(arb(fmpq(P[k].numerator, P[k].denominator))) for k in range(1, 8))
              and (175 * sums[8] - 3).contains(arb(fmpq(D.numerator, D.denominator)))
              and all(not a.overlaps(b) for i, a in enumerate(real) for b in real[i + 1:]))
    finally:
        ctx.prec = old
    return ok, ivs, D


def section_general_certificate():
    d = Fr(1, 10 ** 6)
    P = {1: Fr(117, 100), 2: Fr(1), 3: Fr(0), 4: Fr(1, 5), 5: Fr(-17, 20000), 6: Fr(2, 35),
         7: Fr(39, 100000)}
    expect = {'minus': Fr(-258507134293898924573299070377724135395463, 5 * 10 ** 45),
              'plus': Fr(1250814375329944731541763903640060173124537, 5 * 10 ** 45)}
    for name, c in (('minus', Fr(11, 80)), ('plus', Fr(7, 50))):
        t = [c + j * d for j in range(1, 12)]
        ok, ivs, D = certify7(P, t, expect[name], -1 if name == 'minus' else 1)
        roots = ', '.join(f'{float((a + b) / 2):.6f}' for a, b in ivs)
        check(ok, f'general degree-19 source "{name}": t_j = {c} + j/10^6 (j = 1..11) and the seven real '
                  f'roots {roots} of the completing degree-7 polynomial; 18 distinct nonzero coordinates; '
                  f'p_1..p_7 = 117/100, 1, 0, 1/5, -17/20000, 2/35, 39/100000 (also contained in the '
                  f'ball sums over certified roots); D = {D} ~ {float(D):.6e}')


ZERO_DRIFT_DATA = {
    'minus': [-107677297, -107289870, -106777131, -106075033, -105282213, -103835970, -101911082,
              154439482, 154643518, 154983781, 155349993, 155982177, 157275078],
    'plus': [-108189421, -106480371, -105213499, -104246367, -103614819, -102977005, -102536900,
             154507147, 156067099, 156843033, 157150828, 157375587, 157541151],
}


def section_zero_drift_certificate():
    P = {1: Fr(0), 2: Fr(1), 3: Fr(0), 4: Fr(1, 5), 5: Fr(3136101, 10 ** 9), 6: Fr(2, 35),
         7: Fr(2077682, 10 ** 9)}
    expect = {'minus': Fr(-4069929549999400657799254684587526849407784802036991222714577163, 5 * 10 ** 69),
              'plus': Fr(2068618410312011669462955486978154323227516504884743654189618921, 25 * 10 ** 68)}
    for name, nums in ZERO_DRIFT_DATA.items():
        t = [Fr(x, 10 ** 9) for x in nums]
        ok, ivs, D = certify7(P, t, expect[name], -1 if name == 'minus' else 1)
        roots = ', '.join(f'{float((a + b) / 2):.6f}' for a, b in ivs)
        check(ok, f'zero-drift degree-21 source "{name}": 13 rational coordinates (numerators over 10^9) and '
                  f'the seven real roots {roots} of the completing degree-7 polynomial; 20 distinct nonzero '
                  f'coordinates; p_1..p_7 = 0, 1, 0, 1/5, 3136101/10^9, 2/35, 2077682/10^9 (also contained '
                  f'in the ball sums over certified roots); D = {D} ~ {float(D):.6e}')


# ---------------------------------------------------------------------------
# 4. Independent cross-check (--full)
# ---------------------------------------------------------------------------

def section_cross_check(table, nmax):
    """Recompute every type with sympy: resultant, exact real-root isolation
    (CRootOf), and the degree-one subresultant for y2."""
    import mpmath as mp
    import sympy as sp
    mp.mp.dps = 40
    y1, y2 = sp.symbols('y1 y2')
    M1, M2, M3 = sp.Integer(1), sp.Rational(1, 5), sp.Rational(2, 35)
    t = time.time()
    mismatch = []
    ntypes = 0
    for k in multisets(nmax):
        a, b, c = k
        if a == b == c:
            continue
        o = (b, c, a) if b == c else (a, b, c)
        y3 = (M1 - o[0] * y1 - o[1] * y2) / o[2]
        g2 = sp.expand(o[0] * y1 ** 2 + o[1] * y2 ** 2 + o[2] * y3 ** 2 - M2)
        g3 = sp.expand(o[0] * y1 ** 3 + o[1] * y2 ** 3 + o[2] * y3 ** 3 - M3)
        chain = sp.subresultants(sp.Poly(g3, y2), sp.Poly(g2, y2))
        lin = [q for q in chain if sp.Poly(q, y2).degree() == 1][0]
        lp = sp.Poly(lin, y2)
        s1, s0 = lp.coeff_monomial(y2), lp.coeff_monomial(1)
        R = sp.Poly(sp.resultant(g2, g3, y2), y1)
        vals = []
        for r in R.real_roots():
            r1 = mp.mpf(str(sp.N(r, 45)))
            den = mp.mpf(str(sp.N(s1.subs(y1, r), 45)))
            x2 = -mp.mpf(str(sp.N(s0.subs(y1, r), 45))) / den
            x3 = (1 - o[0] * r1 - o[1] * x2) / o[2]
            if o[0] == o[1] and x2 < r1:
                continue
            if r1 > 0 and x2 > 0 and x3 > 0:
                vals.append(o[0] * r1 ** 4 + o[1] * x2 ** 4 + o[2] * x3 ** 4)
        mine = sorted(mp.mpf(Fb.mid().str(35, radius=False)) for Fb, _, _ in table[k])
        vals.sort()
        ntypes += 1
        if len(mine) != len(vals) or any(abs(x - y) > mp.mpf('1e-25') for x, y in zip(mine, vals)):
            mismatch.append((k, len(mine), len(vals)))
    check(not mismatch, f'independent recomputation with sympy (resultant, exact real-root isolation, '
                        f'degree-one subresultant for y2) of all {ntypes} types up to total multiplicity '
                        f'{nmax}: the same feasible solutions and the same values of F '
                        f'({time.time() - t:.0f} s)' + (f'; mismatches {mismatch}' if mismatch else ''))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--full', action='store_true',
                    help='also recompute every type with sympy (independent elimination)')
    ap.add_argument('--threshold-sym', default='3/350',
                    help='threshold for sum q^4 in the symmetric family (for mutation tests)')
    ap.add_argument('--threshold-gen', default='3/175',
                    help='threshold for p_8 in the general family (for mutation tests)')
    args = ap.parse_args()
    thr_sym = fmpq(*map(int, args.threshold_sym.split('/')))
    thr_gen = fmpq(*map(int, args.threshold_gen.split('/')))
    nmax = 24
    section_page_pair()
    section_hankel()
    table = section_enumeration(nmax, thr_sym, thr_gen)
    section_symmetric_certificate()
    section_general_certificate()
    section_zero_drift_certificate()
    if args.full:
        section_cross_check(table, nmax)
    print(f'{COUNT[0]} checks in {time.time() - T0:.1f} s')
    if FAILED:
        print('RESULT: FAILED')
        sys.exit(1)
    print('RESULT: as stated')


if __name__ == '__main__':
    main()
