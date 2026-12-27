#!/usr/bin/env python3
"""cloud_exact.py: exact integer model of 'slot 1, slot 2, and a cloud of m equivalent slots'.

Own derivation of the reduced beat.  rho is invariant under permutations of the cloud, so it is given by
  A = rho_11, L = rho_22, X = rho_12, Z = rho_1k, Y = rho_2k, D = rho_kk, E = rho_kl  (k != l in the cloud).
C: C_12 = p, C_1k = q, C_2k = g, C_kl = c.  sigma = C o rho, and rho -> sigma^2:
  A' = A^2 + (pX)^2 + m (qZ)^2
  L' = L^2 + (pX)^2 + m (gY)^2
  X' = pX (A + L) + m (qZ)(gY)
  Z' = qZ (A + s) + (pX)(gY)              s = D + (m-1) cE   (row sum of the cloud block of sigma)
  Y' = gY (L + s) + (pX)(qZ)
  D' = D^2 + (m-1)(cE)^2 + (qZ)^2 + (gY)^2
  E' = 2 D cE + (m-2)(cE)^2 + (qZ)^2 + (gY)^2
All numbers are integers over one common scale: rho = (integers)/scale, C = (integers)/K, so nothing is rounded.

What is checked for each ladder counterexample of section 8 of the note:
  * C >= 0 and rho >= 0 (3x3 collective blocks by exact minors, complement eigenvalues >= 0), 0 < C_ij < 1
  * G(R) = 1 exactly: slot 2 gives G >= 1; the cloud has N_0 = t < 1, so G(R) = max(1, G(cloud)) = 1
  * the rung value of R^(...) compared with a, exactly
  * the first beat where slot 2 has more than half of the trace, exactly
  * the reduced beat equals the full matrix beat for small m (random rational states)
"""
import sys
import random
from fractions import Fraction as Fr
from math import isqrt


def beat(m, C, st):
    """one unnormalised beat; C = (K, p, q, g, c) integers over K; st = (scale, A, L, X, Z, Y, D, E)"""
    K, p, q, g, c = C
    s0, A, L, X, Z, Y, D, E = st
    A1, L1, D1 = K * A, K * L, K * D
    x, z, y, e = p * X, q * Z, g * Y, c * E
    s = D1 + (m - 1) * e
    return ((K * s0) ** 2,
            A1 * A1 + x * x + m * z * z,
            L1 * L1 + x * x + m * y * y,
            x * (A1 + L1) + m * z * y,
            z * (A1 + s) + x * y,
            y * (L1 + s) + x * z,
            D1 * D1 + (m - 1) * e * e + z * z + y * y,
            2 * D1 * e + (m - 2) * e * e + z * z + y * y)


def common(*fr):
    K = 1
    for f in fr:
        f = Fr(f)
        a, b = K, f.denominator
        while b:
            a, b = b, a % b
        K = K // a * f.denominator
    return (K,) + tuple(int(Fr(f) * K) for f in fr)


def sqrt_down(x, digits):
    """largest multiple of 10^-digits whose square is <= x"""
    x = Fr(x)
    T = 10 ** digits
    r = isqrt(x.numerator * T * T // x.denominator)
    r = Fr(r, T)
    assert r * r <= x < (r + Fr(1, T)) ** 2
    return r


def psd3(M):
    """exact test: symmetric 3x3 matrix >= 0 (all principal minors >= 0)"""
    a, b, c = M[0][0], M[1][1], M[2][2]
    x, y, z = M[0][1], M[0][2], M[1][2]
    mins = [a, b, c, a * b - x * x, a * c - y * y, b * c - z * z,
            a * b * c + 2 * x * y * z - a * z * z - b * y * y - c * x * x]
    return min(mins) >= 0, mins


def C_psd(m, p, q, g, c):
    """C = (1-c) I_cloud (+) lift of [[1,p,q],[p,1,g],[q,g,c]]; also the exact criterion for this m"""
    ok_suff, mins = psd3([[1, p, q], [p, 1, g], [q, g, c]])
    ok_exact, _ = psd3([[1, p, q], [p, 1, g], [q, g, c + (1 - c) / m]])
    return ok_suff, ok_exact and c <= 1, mins[-1]


def rho_psd(m, A, L, X, Z, Y, D, E):
    """rho restricted to span(e1, e2, uniform cloud vector) uses sqrt(m); scale it away: congruent to
    [[A, X, Z],[X, L, Y],[Z, Y, (D+(m-1)E)/m]]; the complement has the eigenvalue D - E"""
    ok, mins = psd3([[A, X, Z], [X, L, Y], [Z, Y, (D + (m - 1) * E) / m]])
    return ok and D >= E, mins[-1]


def full_check(trials=60, seed=5):
    rnd = random.Random(seed)
    for _ in range(trials):
        m = rnd.randint(2, 6)
        r = lambda: Fr(rnd.randint(1, 9), rnd.randint(1, 9))
        p, q, g, c = r(), r(), r(), r()
        A, L, X, Z, Y, D, E = [r() for _ in range(7)]
        n = m + 2
        C = [[Fr(1)] * n for _ in range(n)]
        R = [[Fr(0)] * n for _ in range(n)]
        for i in range(n):
            for j in range(n):
                if i == j:
                    C[i][j] = Fr(1)
                    R[i][j] = [A, L][i] if i < 2 else D
                else:
                    a, b = min(i, j), max(i, j)
                    if b == 1:
                        C[i][j], R[i][j] = p, X
                    elif a == 0:
                        C[i][j], R[i][j] = q, Z
                    elif a == 1:
                        C[i][j], R[i][j] = g, Y
                    else:
                        C[i][j], R[i][j] = c, E
        S = [[C[i][j] * R[i][j] for j in range(n)] for i in range(n)]
        P = [[sum(S[i][k] * S[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
        cc = common(p, q, g, c)
        st = common(A, L, X, Z, Y, D, E)
        o = beat(m, cc, st)
        got = [Fr(v, o[0]) for v in o[1:]]
        want = [P[0][0], P[1][1], P[0][1], P[0][2], P[1][2], P[2][2], P[2][3]]
        assert got == want, (got, want)
        # all entries of the full matrix follow the same pattern
        for i in range(2, n):
            assert P[i][i] == P[2][2] and P[0][i] == P[0][2] and P[1][i] == P[1][2]
            for j in range(2, n):
                if i != j:
                    assert P[i][j] == P[2][3]
    return trials


def dec(x, k=6):
    """decimal string of a rational (truncated)"""
    x = Fr(x)
    s = '-' if x < 0 else ''
    x = abs(x)
    t = x.numerator * 10 ** k // x.denominator
    return '%s%d.%0*d' % (s, t // 10 ** k, k, t % 10 ** k)


def root_enclosure(x, n, digits=8):
    """rational lo <= x^(1/n) < lo + 10^-digits by bisection on integers"""
    x = Fr(x)
    T = 10 ** digits
    lo, hi = 0, 1
    while Fr(hi, T) ** n <= x:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if Fr(mid, T) ** n <= x:
            lo = mid
        else:
            hi = mid
    return Fr(lo, T)


def example(name, m, c, theta, p, qc, t, f, a, digits=25, maxbeats=12, verbose=True):
    c, theta, p, qc, t, f, a = [Fr(v) for v in (c, theta, p, qc, t, f, a)]
    g = sqrt_down(theta * theta * c, digits)
    q = qc * c
    ct2 = c * c + (1 - c * c) / m
    b = t / (m * ct2)
    # b has a huge denominator; keep it exact
    v2 = sqrt_down(f * a, digits)
    # v_k^2 <= (1-f) a b; b is about 1/m, use a relative precision of 10^-digits
    scale_digits = digits + len(str(m)) // 2 + 1
    vk = sqrt_down((1 - f) * a * b, scale_digits)
    ok_suff, ok_exact, det = C_psd(m, p, q, g, c)
    okr, detr = rho_psd(m, a, Fr(1), v2, vk, Fr(0), b, b)
    offdiag = all(0 < v < 1 for v in (p, q, g, c))
    out = {}
    print('--- %s: m = %.3g, c = %.3g, theta = %s, p = %s, C_1k/c = %s, t = %s, f = %s, a = %s' %
          (name, m, float(c), theta, p, qc, t, f, a))
    print('    C >= 0 (exact minors, valid for every m): %s; det3 = %.3g; off-diagonal entries in (0,1): %s'
          % (ok_suff and ok_exact, float(det), offdiag))
    print('    rho >= 0 (exact minors): %s; slack of a - v^T R^+ v: %.3g' % (okr, float(a - v2 * v2 - vk * vk / b)))
    # G(R) = 1: slot 2 alone has weight 1 (no coherence with the cloud), cloud: N_0 = b (1 + (m-1) c^2) = t
    N0cl = b * (1 + (m - 1) * c * c)
    print('    N_0(cloud block) = %s (< 1, so G(R) = 1 exactly): %s' % (N0cl, N0cl == t and t < 1))
    cc = common(p, q, g, c)
    # orbit of R alone
    st = common(Fr(0), Fr(1), Fr(0), Fr(0), Fr(0), b, b)
    vals = []
    for k in range(0, 7):
        s0, A, L, X, Z, Y, D, E = st
        lam = max(Fr(L, s0), Fr(D - E, s0), Fr(D + (m - 1) * E, s0))
        n0 = max(Fr(L, s0) + m * g * g * Fr(D, s0), g * g * Fr(L, s0) + Fr(D, s0) * (1 + (m - 1) * c * c))
        S_lt = lam < a ** (2 ** k)
        N_lt = n0 < a ** (2 ** k)
        Sv = root_enclosure(lam, 2 ** k)
        Nv = root_enclosure(n0, 2 ** k)
        vals.append((k, Sv, S_lt, Nv, N_lt))
        if k < 6:
            st = beat(m, cc, st)
    for k, Sv, S_lt, Nv, N_lt in vals:
        print('    rung %d: S_%d(R) in [%s, +1e-8)  S_%d < a: %-5s   N_%d(R) in [%s, +1e-8)  N_%d < a: %s'
              % (k, k, dec(Sv, 8), k, S_lt, k, dec(Nv, 8), k, N_lt))
    # the full orbit
    st = common(a, Fr(1), v2, vk, Fr(0), b, b)
    first = None
    for k in range(1, maxbeats + 1):
        st = beat(m, cc, st)
        s0, A, L, X, Z, Y, D, E = st
        T = A + L + m * D
        if verbose:
            print('    beat %d: weights slot 1 %s, slot 2 %s, cloud %s'
                  % (k, dec(Fr(A, T)), dec(Fr(L, T)), dec(Fr(m * D, T))))
        if 2 * L > T:
            first = k
            print('    slot 2 has more than half of the trace at beat %d (exact comparison)' % k)
            break
        if 2 * A > T:
            print('    slot 1 has more than half of the trace at beat %d (exact comparison)' % k)
            break
    return vals, first


if __name__ == '__main__':
    print('reduced beat = full matrix beat, exact, on %d random rational states (m = 2..6)' % full_check())
    S5 = dict(name='S_5 example', m=10 ** 22, c='5e-12', theta='0.95', p='0.31', qc='2', t='0.98', f='0.9', a='1.02')
    N4 = dict(name='N_4 example', m=10 ** 25, c='1e-12', theta='0.94', p='0.34', qc='2.5', t='0.25', f='0.85', a='1.3')
    for d in (25, 12, 9):
        print('=== square roots rounded down to %d digits' % d)
        example(digits=d, verbose=(d == 25), **S5)
        example(digits=d, verbose=(d == 25), **N4)
