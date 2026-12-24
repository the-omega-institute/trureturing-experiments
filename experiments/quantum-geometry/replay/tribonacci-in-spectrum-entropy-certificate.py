#!/usr/bin/env python3
"""Replay for the note "Interval entropy of the Tribonacci open chain with the
chemical potential inside the bulk spectrum".

Default run
  exact:  word facts, factor frequencies in Z[beta] up to length 24, the
          supertile decomposition and the palindromes around the localization
          centres, and the certification of the Fermi triplet at rho = 1/2,
          nu = 1/3 on the chains of 10608 sites with starts 0 and 20011
          (integer Sturm counts and integer residuals).
  float:  h(x) >= 4 log2 x(1-x), the angle formula and the gap labels of
          Theorem G, Proposition L, Lemma T, Theorem T, the one-site
          interlacing bound, supertile transfer-matrix norms, and the
          three-level structure of the triplet.
--full
  also factor frequencies up to length 40 and the comparison of the LAPACK
  dstevd eigenvectors with the certified vectors, including interval entropies
  at the sampled positions of the earlier replay
  (tribonacci-gap-filling-area-law-certificate.py, fill 1/3).

Every check prints one line starting with [ok] or [FAIL] and ending with its
evidence class.  Exit status 0 if all checks pass.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import argparse
import math
import sys
import time
from fractions import Fraction

import numpy as np
import mpmath as mp
from scipy.linalg import eigvalsh_tridiagonal
from scipy.linalg.lapack import dstevd

RESULTS = []


def check(name, ok, evidence, detail=""):
    RESULTS.append(bool(ok))
    tail = (": " + detail) if detail else ""
    print("[%s] %s%s (%s)" % ("ok" if ok else "FAIL", name, tail, evidence), flush=True)


def info(text):
    print("    " + text, flush=True)


# ---------------------------------------------------------------- words
# letters 0, 1, 2 = A, B, C; sigma: A -> AB, B -> AC, C -> A
WEIGHT = np.array([2, 1, 0])          # bond hopping t = rho ** WEIGHT[letter]
BETA = 1.8392867552141612


def tribonacci_word(nmin):
    w = np.zeros(1, dtype=np.int8)
    while len(w) < nmin:
        two = w != 2
        lengths = np.where(two, 2, 1)
        start = np.cumsum(lengths) - lengths
        out = np.zeros(int(lengths.sum()), dtype=np.int8)
        out[start[two] + 1] = np.where(w[two] == 0, 1, 2).astype(np.int8)
        w = out
    return w


def sigma_power(letter, n):
    w = np.array([letter], dtype=np.int8)
    for _ in range(n):
        two = w != 2
        lengths = np.where(two, 2, 1)
        start = np.cumsum(lengths) - lengths
        out = np.zeros(int(lengths.sum()), dtype=np.int8)
        out[start[two] + 1] = np.where(w[two] == 0, 1, 2).astype(np.int8)
        w = out
    return w


def word_facts(W):
    nxt = W[1:][W[:-1] != 0]
    ok1 = bool(np.all(nxt == 0))
    pc = np.flatnonzero(W == 2)
    ok2 = int(np.diff(pc).min()) >= 4
    starts = np.flatnonzero(W == 0)
    lens = np.diff(starts)                      # complete blocks only
    ok3 = bool(np.all((lens == 1) | (lens == 2)))
    second = W[starts[:-1] + 1]
    pre = np.where(lens == 1, 2, np.where(second == 1, 0, 1))
    ok4 = bool(np.all((lens == 1) | (second != 0))) and bool(np.array_equal(pre, W[:len(pre)]))
    check("W1 B and C are always followed by A; consecutive C are at distance >= 4; cutting "
          "before each A and desubstituting returns the word (prefix of %d letters)" % len(W),
          ok1 and ok2 and ok3 and ok4, "exact",
          "min C distance %d" % int(np.diff(pc).min()))


# ---------------------------------------------- exact frequencies in Z[beta]
# elements a + b beta + c beta^2 as integer or Fraction triples
def zmul(x, y):
    c = [0] * 5
    for i, xi in enumerate(x):
        for j, yj in enumerate(y):
            c[i + j] += xi * yj
    return (c[0] + c[3] + c[4], c[1] + c[3] + 2 * c[4], c[2] + c[3] + 2 * c[4])


def zadd(x, y):
    return tuple(p + q for p, q in zip(x, y))


def zsub(x, y):
    return tuple(p - q for p, q in zip(x, y))


ZERO, ONE = (0, 0, 0), (1, 0, 0)
BINV = (-1, -1, 1)                    # beta^{-1} = beta^2 - beta - 1


def zinv(x):
    cols = [zmul(x, e) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
    M = [[Fraction(cols[j][i]) for j in range(3)] + [Fraction(1 if i == 0 else 0)] for i in range(3)]
    for c in range(3):
        p = next(r for r in range(c, 3) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        M[c] = [v / M[c][c] for v in M[c]]
        for r in range(3):
            if r != c and M[r][c] != 0:
                M[r] = [a - M[r][c] * b for a, b in zip(M[r], M[c])]
    return tuple(M[i][3] for i in range(3))


SIG = {'A': 'AB', 'B': 'AC', 'C': 'A'}


def ancestors(w, facs):
    out = []
    for L in range(1, len(w) + 1):
        for v in facs[L]:
            s = ''.join(SIG[ch] for ch in v)
            first, last = len(SIG[v[0]]), len(SIG[v[-1]])
            for j in range(first):
                if s[j:j + len(w)] == w and len(s) - last < j + len(w) <= len(s):
                    out.append((v, j))
    return out


def frequencies(W, Lmax):
    Ws = ''.join('ABC'[x] for x in W)
    facs = {L: sorted(set(Ws[i:i + L] for i in range(len(Ws) - L))) for L in range(1, Lmax + 1)}
    freq = {'A': BINV, 'B': zmul(BINV, BINV), 'C': zmul(BINV, zmul(BINV, BINV))}
    ok_count, ok_shorter, ok_int = True, True, True
    same_len_lengths = []
    for L in range(2, Lmax + 1):
        ws = facs[L]
        ok_count &= len(ws) == 2 * L + 1
        idx = {w: i for i, w in enumerate(ws)}
        n = len(ws)
        A = [[ONE if i == k else ZERO for k in range(n)] for i in range(n)]
        b = [ZERO] * n
        same = False
        for i, w in enumerate(ws):
            for v, j in ancestors(w, facs):
                if len(v) == L:
                    same = True
                    A[i][idx[v]] = zsub(A[i][idx[v]], BINV)
                else:
                    b[i] = zadd(b[i], zmul(BINV, freq[v]))
        if same:
            same_len_lengths.append(L)
            if L >= 4:
                ok_shorter = False
        A = [[tuple(Fraction(c) for c in e) for e in row] for row in A]
        b = [tuple(Fraction(c) for c in e) for e in b]
        for c in range(n):
            p = next(r for r in range(c, n) if A[r][c] != (0, 0, 0))
            A[c], A[p] = A[p], A[c]
            b[c], b[p] = b[p], b[c]
            iv = zinv(A[c][c])
            A[c] = [zmul(iv, e) for e in A[c]]
            b[c] = zmul(iv, b[c])
            for r in range(n):
                if r != c and A[r][c] != (0, 0, 0):
                    f = A[r][c]
                    A[r] = [zsub(x, zmul(f, y)) for x, y in zip(A[r], A[c])]
                    b[r] = zsub(b[r], zmul(f, b[c]))
        for i, w in enumerate(ws):
            ok_int &= all(c.denominator == 1 for c in b[i])
            freq[w] = tuple(int(c) for c in b[i])
    check("W2 every factor of length <= %d has frequency in Z[beta]; 2L+1 factors of each length L; "
          "same-length ancestors only at lengths %s" % (Lmax, same_len_lengths),
          ok_count and ok_shorter and ok_int and same_len_lengths == [2, 3], "exact")
    info("freq(AA) = %s, freq(BAB) = %s  (coordinates in 1, beta, beta^2)" % (freq['AA'], freq['BAB']))
    # empirical counts with base-3 codes
    n = len(W)
    worst = 0.0
    codes = np.zeros(n, dtype=np.uint64)
    for L in range(1, Lmax + 1):
        codes = codes[:n - L + 1] * np.uint64(3) + W[L - 1:].astype(np.uint64)
        u, cnt = np.unique(codes, return_counts=True)
        lookup = dict(zip(u.tolist(), cnt.tolist()))
        for w in facs[L]:
            code = 0
            for ch in w:
                code = 3 * code + 'ABC'.index(ch)
            x = freq[w]
            worst = max(worst, abs(lookup.get(code, 0) - (n - L + 1) * (x[0] + x[1] * BETA + x[2] * BETA ** 2)))
    check("W2' empirical factor counts in the prefix of %d letters match the exact frequencies" % n,
          worst < 2.0, "float", "max |count - (n-L+1) freq| = %.3f" % worst)


# ------------------------------------------------------- small-chain tests
def hfun(x):
    x = np.clip(np.asarray(x, dtype=float), 0.0, 1.0)
    out = np.zeros_like(x)
    m = (x > 1e-300) & (x < 1 - 1e-16)
    xm = x[m]
    out[m] = -xm * np.log(xm) - (1 - xm) * np.log1p(-xm)
    return out


def Tmat(t, E):
    return np.array([[E / t, -t], [1.0 / t, 0.0]])


def entropy_of(P, a, b):
    if P.shape[1] == 0:
        return 0.0
    X = P[a:b]
    return float(hfun(np.linalg.eigvalsh(X @ X.T)).sum())


def small_chain_tests(W, trials, seed):
    x = np.linspace(0, 1, 1000001)
    ok = bool(np.all(hfun(x) >= 4 * math.log(2) * x * (1 - x) - 1e-15))
    check("I1 h(x) >= 4 log2 x(1-x) on 10^6+1 grid points", ok, "float")

    rng = np.random.default_rng(seed)
    bad_angle = 0
    worstL, worstT, worstTT, worstI = 0.0, np.inf, 0.0, 0.0
    nT = 0
    for _ in range(trials):
        rho = float(rng.choice([0.3, 0.5, 0.8]))
        N = int(rng.integers(2, 90))
        s = int(rng.integers(0, len(W) - 100))
        e = rho ** WEIGHT[W[s:s + N - 1]]
        H = np.diag(e, 1) + np.diag(e, -1)
        ev, V = np.linalg.eigh(H)
        mu = float(rng.uniform(-2.0, 2.0))
        # angle formula of Theorem G (G1)
        th = math.atan2(1.0, mu)
        for j in range(N - 1):
            k = math.floor(th / math.pi + 0.5)
            c, sn = math.cos(th), math.sin(th)
            t = e[j]
            xx, yy = mu * c / t - t * sn, c / t
            if yy < 0:
                xx, yy = -xx, -yy
            th = k * math.pi + math.atan2(yy, xx)
        if int(np.sum(ev > mu)) != math.floor(th / math.pi + 0.5):
            bad_angle += 1
        P = V[:, ev < mu]
        if N < 3:
            continue
        a = int(rng.integers(0, N - 2))
        b = int(rng.integers(a + 2, N + 1))
        S = entropy_of(P, a, b)
        HI = H[a:b, a:b]
        gam = max(np.abs(ev - mu).min(), np.abs(np.linalg.eigvalsh(HI) - mu).min())
        nb = int(a > 0) + int(b < N)
        kk = max(1, math.ceil(math.log2((2 + abs(mu)) / gam)))
        if nb:
            worstL = max(worstL, S / (12 * nb * kk))
        l = b - a
        K = 1.0
        for i in range(a, b - 1):
            M = np.eye(2)
            for j in range(i, b - 1):
                M = Tmat(e[j], mu) @ M
                K = max(K, np.linalg.norm(M, 2))
        d1 = np.abs(np.linalg.eigvalsh(HI) - mu).min()
        d2 = np.abs(np.linalg.eigvalsh(H[a:b - 1, a:b - 1]) - mu).min()
        worstT = min(worstT, max(d1, d2) / (rho ** 4 / (26 * l * K ** 3)))
        bound = 24 * math.ceil(math.log2(104 * l * K ** 3 / rho ** 4)) + math.log(2)
        worstTT = max(worstTT, S / bound)
        worstI = max(worstI, abs(S - entropy_of(P, a, b - 1)))
        nT += 1
    check("I2 angle formula N - n_N(mu) = floor(theta_{N-1}/pi + 1/2) on %d random chains" % trials,
          bad_angle == 0, "float", "%d mismatches" % bad_angle)
    check("I3 Proposition L: S(I) <= 12 b k on %d random chains and intervals" % nT, worstL <= 1.0,
          "float", "max S/(12bk) = %.4f" % worstL)
    check("I4 Lemma T: max(dist(mu, spec H_J), dist(mu, spec H_J-)) >= rho^4/(26 l K^3)", worstT >= 1.0,
          "float", "min ratio = %.3g" % worstT)
    check("I5 Theorem T bound and the one-site interlacing bound |S(J) - S(J-)| <= log 2",
          worstTT <= 1.0 and worstI <= math.log(2) + 1e-12, "float",
          "max S/bound = %.4f, max |S(J)-S(J-)| = %.4f" % (worstTT, worstI))


def gap_label_tests(W):
    fA, fB = 1 / BETA, 1 / BETA ** 2
    starts = np.array([0, 1, 7, 100, 777, 1234, 5000, 9999, 12345, 20011, 25000, 31337,
                       40000, 41234, 50001, 55555, 60606, 70707, 80000, 99999])
    Nmax = 4000
    for mu, label, name in ((-0.5456, fB, "f_B"), (0.18801, fA, "f_A")):
        e = 0.5 ** WEIGHT[W[starts[:, None] + np.arange(Nmax)[None, :]]]
        d = np.full(len(starts), -mu)
        cnt = (d < 0).astype(int)
        worst = abs(cnt - 1 * label).max()
        for i in range(1, Nmax):
            d = -mu - e[:, i - 1] ** 2 / d
            cnt += d < 0
            worst = max(worst, float(np.abs(cnt - (i + 1) * label).max()))
        check("G' rho = 1/2, mu = %.5f: |n_N(mu) - N %s| <= 3 for %d starts and every N <= %d"
              % (mu, name, len(starts), Nmax), worst <= 3.0, "float", "max deviation %.3f" % worst)


def supertile_norms():
    mp.mp.dps = 80
    rho = mp.mpf(1) / 2

    def run(E, nmax):
        T = lambda t: mp.matrix([[E / t, -t], [1 / t, 0]])
        A, B, C = T(rho ** 2), T(rho), T(mp.mpf(1))
        out = []
        for n in range(nmax + 1):
            out.append(float(mp.log10(mp.mnorm(A, 'f'))))
            A, B, C = B * A, C * A, A
        return out

    z = run(mp.mpf(0), 22)
    g = run(mp.mpf('-0.5456'), 22)
    t = run(mp.mpf('-0.49940980272500235288'), 22)
    info("log10 |M(sigma^n A)| at rho = 1/2, n = 0..22")
    info("E = 0:                 " + " ".join("%.1f" % v for v in z))
    info("E = -0.5456 (gap):     " + " ".join("%.0f" % v for v in g))
    info("E = E_1/3 (triplet):   " + " ".join("%.1f" % v for v in t))
    check("S1 supertile norms: E = 0 stays below 10^5 up to n = 22; the gap centre exceeds 10^1000 at n = 22; "
          "the triplet centre stays below 10^9 for n <= 16 and exceeds 10^100 at n = 22",
          max(z) < 5 and g[-1] > 1000 and max(t[:17]) < 9 and t[-1] > 100, "float")


# --------------------------------------------- triplet at rho = 1/2, nu = 1/3
N_SITES, N_FILL = 10608, 3536
TRIPLET = (3535, 3536, 3537)
MBITS = 64


def sturm_count(w, X, m=MBITS):
    """Exact number of eigenvalues < X / 2^m of the chain with hoppings 2^-w."""
    R0, R1 = 1, -16 * X
    if R1 == 0:
        raise ZeroDivisionError
    changes = 1 if R1 < 0 else 0
    for k in range(1, len(w) + 1):
        R2 = -16 * X * R1 - (R0 << (2 * m + 8 - 2 * int(w[k - 1])))
        if R2 == 0:
            raise ZeroDivisionError("zero minor at %d" % k)
        if (R2 < 0) != (R1 < 0):
            changes += 1
        R0, R1 = R1, R2
    return changes


def char_newton(tt2, x0, iters=6):
    x = mp.mpf(x0)
    for _ in range(iters):
        p0, p1 = mp.mpf(1), -x
        d0, d1 = mp.mpf(0), mp.mpf(-1)
        for k in range(1, len(tt2) + 1):
            p2 = -x * p1 - tt2[k - 1] * p0
            d2 = -p1 - x * d1 - tt2[k - 1] * d0
            p0, p1, d0, d1 = p1, p2, d1, d2
        x = x - p1 / d1
    return x


def gtsv(sub, diag, sup, b):
    """Tridiagonal solve with partial pivoting (LAPACK dgtsv scheme)."""
    n = len(diag)
    dl, d, du, b = list(sub[:n - 1]), list(diag), list(sup[:n - 1]), list(b)
    du2 = [mp.mpf(0)] * max(n - 2, 0)
    for i in range(n - 1):
        if abs(d[i]) >= abs(dl[i]):
            f = dl[i] / d[i]
            d[i + 1] -= f * du[i]
            b[i + 1] -= f * b[i]
        else:
            f = d[i] / dl[i]
            d[i] = dl[i]
            tmp = d[i + 1]
            d[i + 1] = du[i] - f * tmp
            if i < n - 2:
                du2[i] = du[i + 1]
                du[i + 1] = -f * du2[i]
            du[i] = tmp
            b[i], b[i + 1] = b[i + 1], b[i] - f * b[i + 1]
    x = [mp.mpf(0)] * n
    x[n - 1] = b[n - 1] / d[n - 1]
    x[n - 2] = (b[n - 2] - du[n - 2] * x[n - 1]) / d[n - 2]
    for i in range(n - 3, -1, -1):
        x[i] = (b[i] - du[i] * x[i + 1] - du2[i] * x[i + 2]) / d[i]
    return x


def certify_triplet(W, s):
    w = WEIGHT[W[s:s + N_SITES - 1]].astype(int)
    e = 0.5 ** w
    lo, hi = N_FILL - 3, N_FILL + 2
    lap = eigvalsh_tridiagonal(np.zeros(N_SITES), e, select='i', select_range=(lo, hi))
    eps = mp.mpf(2) ** -49
    ok = True
    for j, k in enumerate(range(lo, hi + 1)):
        a = int(mp.nint((mp.mpf(lap[j]) - eps) * 2 ** MBITS))
        b = int(mp.nint((mp.mpf(lap[j]) + eps) * 2 ** MBITS))
        ok &= sturm_count(w, a) == k and sturm_count(w, b) == k + 1
    check("T1 s = %d: each eigenvalue 3533..3538 lies within 2^-49 of the LAPACK value" % s, ok, "exact")
    mp.mp.dps = 60
    tt2 = [mp.mpf(4) ** (-int(x)) for x in w]
    tt = [mp.mpf(2) ** (-int(x)) for x in w]
    lam, vec = {}, {}
    for j, k in enumerate(range(lo, hi + 1)):
        if k not in TRIPLET:
            continue
        lam[k] = char_newton(tt2, lap[j])
        shift = lam[k] + mp.mpf(10) ** -45
        rng = np.random.default_rng(k)
        bv = [mp.mpf(float(v)) for v in rng.standard_normal(N_SITES)]
        for _ in range(2):
            y = gtsv(tt, [-shift] * N_SITES, tt, bv)
            nrm = mp.sqrt(mp.fsum([v * v for v in y]))
            bv = [v / nrm for v in y]
        vec[k] = bv
    K, MM, g_exp = 180, 160, 46
    worst_sin, worst_res, ok = mp.mpf(0), mp.mpf(0), True
    for k in TRIPLET:
        X = int(mp.nint(lam[k] * 2 ** MM))
        V = [int(mp.nint(v * 2 ** K)) for v in vec[k]]
        R2 = 0
        for i in range(N_SITES):
            r = -4 * X * V[i]
            if i > 0:
                r += V[i - 1] << (MM + 2 - int(w[i - 1]))
            if i < N_SITES - 1:
                r += V[i + 1] << (MM + 2 - int(w[i]))
            R2 += r * r
        ratio = mp.sqrt(mp.mpf(R2) / mp.mpf(sum(v * v for v in V))) / mp.mpf(2) ** (MM + 2)
        x64 = X >> (MM - 64)
        cm = sturm_count(w, x64 - (1 << (64 - g_exp)), 64)
        cp = sturm_count(w, x64 + (1 << (64 - g_exp)), 64)
        ok &= (cm, cp) == (k, k + 1)
        worst_res = max(worst_res, ratio)
        worst_sin = max(worst_sin, ratio / (mp.mpf(2) ** -g_exp - mp.mpf(2) ** -63))
    check("T2 s = %d: certified vectors of the triplet: |(H - x)v|/|v| <= %s, a single eigenvalue within "
          "2^-46, sin(angle to the eigenvector) <= %s" % (s, mp.nstr(worst_res, 3), mp.nstr(worst_sin, 3)),
          ok and worst_sin < mp.mpf(10) ** -30, "exact")
    d1, d2 = lam[3536] - lam[3535], lam[3537] - lam[3536]
    mid = lam[3536] - (lam[3535] + lam[3537]) / 2
    info("s = %d: lambda_3535 = %s" % (s, mp.nstr(lam[3535], 22)))
    info("s = %d: lambda_3536 = %s" % (s, mp.nstr(lam[3536], 22)))
    info("s = %d: lambda_3537 = %s" % (s, mp.nstr(lam[3537], 22)))
    info("s = %d: splittings %s, %s; middle minus mean of outer %s"
         % (s, mp.nstr(d1, 6), mp.nstr(d2, 6), mp.nstr(mid, 4)))
    check("T3 s = %d: both splittings lie in [3.6e-14, 3.8e-14]" % s,
          all(mp.mpf('3.6e-14') <= d <= mp.mpf('3.8e-14') for d in (d1, d2)), "exact")
    Phi = np.stack([np.array([float(v) for v in vec[k]]) for k in TRIPLET], axis=1)
    Phi /= np.linalg.norm(Phi, axis=0)
    return dict(w=w, lam=lam, Phi=Phi)


def level13_blocks(s):
    L13 = [len(sigma_power(a, 13)) for a in range(3)]
    out, pos = [], 0
    for a in tribonacci_word(60):
        if pos + L13[int(a)] > s and pos < s + N_SITES:
            out.append(("ABC"[int(a)], pos - s))
        pos += L13[int(a)]
        if pos >= s + N_SITES:
            break
    return out


def structure(W, s, cert):
    lam, Phi = cert["lam"], cert["Phi"]
    mid = lam[3536]
    dl = np.array([float(lam[k] - mid) for k in TRIPLET])
    bl = level13_blocks(s)
    hosts = [p for a, p in bl if a in "AB"]
    cuts = [0] + hosts[1:] + [N_SITES]
    regs = [(max(0, cuts[i]), min(N_SITES, cuts[i + 1])) for i in range(len(cuts) - 1)][:3]
    U = []
    for (a, b) in regs:
        ev, evec = np.linalg.eigh(Phi[a:b].T @ Phi[a:b])
        U.append(evec[:, -1])
    U = np.array(U).T
    gv, gw = np.linalg.eigh(U.T @ U)
    Uo = U @ gw @ np.diag(gv ** -0.5) @ gw.T
    Heff = Uo.T @ np.diag(dl) @ Uo
    orbs = Phi @ Uo
    centres = [float((np.arange(N_SITES) * orbs[:, r] ** 2).sum()) for r in range(3)]
    ipr = [float(1 / (orbs[:, r] ** 4).sum()) for r in range(3)]
    weights = [[float((Phi[a:b, j] ** 2).sum()) for (a, b) in regs] for j in range(3)]
    info("s = %d: level-13 blocks (letter, start) %s" % (s, bl))
    info("s = %d: orbital centres %s, inverse participation %s"
         % (s, ["%.1f" % c for c in centres], ["%.1f" % x for x in ipr]))
    info("s = %d: centre offsets in their hosts %s" % (s, ["%.1f" % (c - h) for c, h in zip(centres, hosts)]))
    info("s = %d: H_eff - lambda_3536 = [[%.3e, %.4e, %.1e], [., %.3e, %.6e], [., ., %.3e]]"
         % (s, Heff[0, 0], Heff[0, 1], Heff[0, 2], Heff[1, 1], Heff[1, 2], Heff[2, 2]))
    info("s = %d: region weights of states 3535, 3536, 3537: %s"
         % (s, [["%.8f" % x for x in row] for row in weights]))
    # palindromes of the bond word about the bond at offset 1867 of each host
    pal = []
    for h in hosts[:3]:
        c = s + h + 1867
        L = 0
        while c - L >= 0 and c + L < len(W) and W[c - L] == W[c + L]:
            L += 1
        pal.append(L)
    info("s = %d: the word is a palindrome about the bond at host offset 1867 for half-lengths %s" % (s, pal))
    ok_pal = min(pal) >= 1000
    ok_off = all(abs(c - h - 1867.5) < 0.5 for c, h in zip(centres, hosts))
    return dict(Heff=Heff, weights=weights, ok_pal=ok_pal, ok_off=ok_off, orbs=orbs, centres=centres)


def triplet_checks(W, full, maxpos, max_length, chains):
    data = {}
    for s in (0, 20011):
        t0 = time.time()
        cert = certify_triplet(W, s)
        st = structure(W, s, cert)
        data[s] = (cert, st)
        info("s = %d: %.1f s" % (s, time.time() - t0))
        check("T4 s = %d: the word is a palindrome of half-length >= 1000 about each of the three hosts' "
              "bond 1867, and each localized orbital is centred at host offset 1867.5" % s,
              st["ok_pal"] and st["ok_off"], "exact for the word, float for the centres")
    H0, H1 = data[0][1]["Heff"], data[20011][1]["Heff"]
    t23, t12 = abs(H0[1, 2]), abs(H0[0, 1])
    ok = (abs(t23 / 3.7162e-14 - 1) < 1e-4 and abs(t12 / 4.434e-16 - 1) < 1e-3
          and abs(abs(H1[1, 2]) / t23 - 1) < 1e-5 and abs(abs(H1[0, 1]) / t12 - 1) < 1e-2
          and abs(H0[0, 2]) < 1e-21 and abs(H1[0, 2]) < 1e-21)
    check("T5 three-level structure: |tau_23| = 3.7162e-14, |tau_12| = 4.434e-16, |tau_13| < 1e-21, "
          "equal on both chains", ok, "float",
          "s = 0: %.6e, %.4e; s = 20011: %.6e, %.4e" % (t23, t12, abs(H1[1, 2]), abs(H1[0, 1])))
    wt = data[0][1]["weights"]
    r = (H0[0, 1] / H0[1, 2]) ** 2
    ok = (abs(wt[0][1] - 0.5) < 1e-3 and abs(wt[0][2] - 0.5) < 1e-3 and abs(wt[0][0] - r / 2) < 0.1 * r
          and abs(wt[1][2] - r) < 0.1 * r and wt[1][1] < 1e-8)
    check("T6 s = 0: the lowest state of the triplet has weight 1/2 on each of the B- and A-hosted copies "
          "and (tau_12/tau_23)^2/2 on the first; the middle state has weight (tau_12/tau_23)^2 on the "
          "third copy", ok, "float")
    if full:
        for s in chains:
            compare_with_lapack(W, s, data[s][0], maxpos, max_length)


# --------------------------------------------------- --full: LAPACK comparison
MARGIN = 1500


def interval_lengths():
    a, b, c = 1, 1, 1
    trib = [1]
    for _ in range(14):
        a, b, c = a + b, a + c, a
        trib.append(a)
    ells = sorted(set([int(round(4 * 1.25 ** j)) for j in range(40)] + trib))
    return [l for l in ells if 4 <= l <= 2600]


def positions_count(l):
    return int(min(48, max(6, round(48 * (300.0 / l) ** 0.8)))) if l > 300 else 48


def compare_with_lapack(W, s, cert, maxpos, max_length):
    t0 = time.time()
    e = 0.5 ** WEIGHT[W[s:s + N_SITES - 1]]
    w, v, inf = dstevd(np.zeros(N_SITES), np.array(e, dtype=float), compute_v=1)
    phi = cert["Phi"]
    O = v[:, list(TRIPLET)].T @ phi
    sin3535 = math.sqrt(max(0.0, 1 - O[0, 0] ** 2))
    Vr = v[:, :N_FILL - 1]
    f = phi[:, 0] - Vr @ (Vr.T @ phi[:, 0])
    f /= np.linalg.norm(f)
    rng = np.random.default_rng(12345 + s)
    ells = interval_lengths()
    posd = {}
    for name in ("1/2", "1/3"):
        for l in ells:
            pos = np.sort(rng.choice(np.arange(MARGIN, N_SITES - MARGIN - l + 1), size=positions_count(l),
                                     replace=False))
            if name == "1/3":
                posd[l] = pos
    states = {"computed": v[:, N_FILL - 1], "exact": f, "swapped": v[:, N_FILL]}
    d_ec, d_sc, count = 0.0, 0.0, 0
    for l in [l for l in ells if l <= max_length]:
        for a in posd[l][:maxpos]:
            X = Vr[a:a + l, :]
            C0 = X @ X.T
            S = {}
            for k, u in states.items():
                ui = u[a:a + l]
                S[k] = float(hfun(np.linalg.eigvalsh(C0 + np.outer(ui, ui))).sum())
            d_ec = max(d_ec, abs(S["exact"] - S["computed"]))
            d_sc = max(d_sc, abs(S["swapped"] - S["computed"]))
            count += 1
    info("s = %d: dstevd column 3535 versus the certified vector: overlap %.8f, sin %.3g; %.0f s"
         % (s, abs(O[0, 0]), sin3535, time.time() - t0))
    check("C1 s = %d: the computed state of the earlier replay is the ground state: overlap of dstevd "
          "column 3535 with the certified lowest triplet vector >= 0.9999, and on %d sampled intervals "
          "|S_exact - S_computed| <= 1e-3, while the swapped state differs by more than 0.5 on some interval"
          % (s, count), abs(O[0, 0]) >= 0.9999 and inf == 0 and d_ec <= 1e-3 and d_sc > 0.5,
          "float", "max |S_exact - S_computed| = %.2e, max |S_swapped - S_computed| = %.6f" % (d_ec, d_sc))


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--positions", type=int, default=2,
                    help="sampled positions per length in the --full comparison (default 2)")
    ap.add_argument("--max-length", type=int, default=2600,
                    help="longest interval in the --full comparison (default 2600, all lengths)")
    ap.add_argument("--chains", default="0,20011",
                    help="starts compared in --full (default 0,20011)")
    args = ap.parse_args()
    chains = [int(x) for x in args.chains.split(",")]
    if any(c not in (0, 20011) for c in chains):
        ap.error("--chains takes a subset of 0,20011")
    t0 = time.time()
    W = tribonacci_word(400000)[:400000]
    word_facts(W)
    frequencies(W, 40 if args.full else 24)
    Wl = tribonacci_word(200000)
    small_chain_tests(Wl, 400, 7)
    gap_label_tests(Wl)
    supertile_norms()
    A13, B13, C13 = (sigma_power(a, 13) for a in range(3))
    s15 = sigma_power(0, 15)
    ok = (len(A13), len(B13), len(C13)) == (3136, 2632, 1705) and np.array_equal(
        s15, np.concatenate([A13, B13, A13, C13])) and np.array_equal(W[:len(s15)], s15)
    check("W3 sigma^15(A) = sigma^13(A) sigma^13(B) sigma^13(A) sigma^13(C) with lengths 3136, 2632, 3136, 1705, "
          "and it is a prefix of the fixed point", ok, "exact")
    triplet_checks(W, args.full, args.positions, args.max_length, chains)
    n_ok = sum(RESULTS)
    n_bad = len(RESULTS) - n_ok
    print("checks: %d ok, %d failed" % (n_ok, n_bad))
    print("time: %.0f s" % (time.time() - t0))
    print("RESULT: %s" % ("as stated" if n_bad == 0 else "FAILED"))
    sys.exit(0 if n_bad == 0 else 1)


if __name__ == "__main__":
    main()
