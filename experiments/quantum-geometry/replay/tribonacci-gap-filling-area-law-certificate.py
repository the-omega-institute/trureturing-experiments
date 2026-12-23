#!/usr/bin/env python3
"""Replay for the note tribonacci-gap-filling-area-law.md.

Model.  The substitution A -> AB, B -> AC, C -> A has a fixed point W that
starts with A.  The open chain with N sites and start s >= 0 has zero
diagonal and hopping t(W[s+i]) on the bond (i, i+1), 0 <= i <= N-2, with
t(A), t(B), t(C) = rho**2, rho, 1 and 0 < rho < 1.  Free fermions occupy
its lowest single-particle levels; S(I) is the entropy of a contiguous site
interval I.

Default mode (about one minute on one core): finite floating-point
checks of Lemmas 1-4, Theorem A, Corollary D and Proposition C on sample
chains, a small independent recomputation, a small Fermi-count sweep and a
reduced in-spectrum control.  These checks test the implementation and the
stated inequalities on samples; the proofs are in the note.

--full: recomputes the numerical tables of the note at their original scale
(chains of 30000 sites for the gap tables, 10608 sites for the interval
entropies, 40 or 30 starts per half-length for the midpoint entropies),
including the rows and chains with a near-degenerate pair of levels at the
Fermi level recomputed with the other member of the pair occupied, and
compares them with the values printed in the note.  It takes well over an
hour on one core and needs mpmath in addition.

Requirements: Python 3.8 or later, numpy and scipy; mpmath for --full.
Every check prints a line that starts with [ok] or [FAIL].  The last line is
"RESULT: as stated" with exit code 0 when every check passes, otherwise
"RESULT: FAILED" with exit code 1.
"""
import os

for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_name, "1")

import argparse
import itertools
import math
import sys
import time

import numpy as np
from scipy.linalg import eigh_tridiagonal, eigvalsh_tridiagonal
from scipy.linalg.lapack import dstevd

# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------

BETA = 1.8392867552141611326          # real root of x^3 = x^2 + x + 1
FA, FB, FC = BETA ** -1, BETA ** -2, BETA ** -3
WEIGHT = np.array([2, 1, 0])          # t = rho ** WEIGHT[letter], letters A, B, C
LN2 = math.log(2.0)
GOLDEN = (math.sqrt(5.0) - 1.0) / 2.0


def label_value(label):
    a, b, c = label
    return a * FA + b * FB + c * FC


def tribonacci_word(nmin):
    """Letters (0 = A, 1 = B, 2 = C) of the fixed point W, length >= nmin."""
    w = np.zeros(1, dtype=np.int8)
    while len(w) < nmin:
        two = w != 2
        lengths = np.where(two, 2, 1)
        start = np.cumsum(lengths) - lengths
        out = np.zeros(int(lengths.sum()), dtype=np.int8)
        out[start[two] + 1] = np.where(w[two] == 0, 1, 2).astype(np.int8)
        w = out
    return w


def hoppings(word, s, N, rho):
    """Hoppings of the N-site open chain starting at s."""
    return rho ** WEIGHT[word[s:s + N - 1]].astype(float)


def dense(e):
    N = len(e) + 1
    H = np.zeros((N, N))
    if N > 1:
        H[np.arange(N - 1), np.arange(1, N)] = e
        H[np.arange(1, N), np.arange(N - 1)] = e
    return H


def eigenvalues(e):
    N = len(e) + 1
    if N == 1:
        return np.zeros(1)
    return eigvalsh_tridiagonal(np.zeros(N), e)


def eigensystem(e):
    """All eigenpairs (ascending) of the zero-diagonal Jacobi matrix."""
    N = len(e) + 1
    if N == 1:
        return np.zeros(1), np.ones((1, 1))
    w, v, info = dstevd(np.zeros(N), np.array(e, dtype=float), compute_v=1)
    if info != 0:
        raise RuntimeError("tridiagonal eigensolver failed, info=%d" % info)
    return w, v


def eigenvalues_in(e, lo, hi):
    """Eigenvalues in the half-open interval (lo, hi]."""
    N = len(e) + 1
    if not lo < hi:
        return np.zeros(0)
    if N == 1:
        return np.array([0.0]) if lo < 0.0 <= hi else np.zeros(0)
    return eigvalsh_tridiagonal(np.zeros(N), e, select='v', select_range=(lo, hi))


def h(x):
    """Binary entropy h(x) = -x log x - (1-x) log(1-x), natural logarithm."""
    x = np.clip(np.asarray(x, dtype=float), 0.0, 1.0)
    out = np.zeros_like(x)
    m = (x > 1e-300) & (x < 1 - 1e-16)
    xm = x[m]
    out[m] = -xm * np.log(xm) - (1 - xm) * np.log1p(-xm)
    return out


def entropy_of(C):
    return float(h(np.linalg.eigvalsh(C)).sum())


def interval_entropy(V, a, b):
    """Entropy of sites [a, b) for the Slater state with occupied columns V."""
    X = V[a:b, :]
    if X.shape[0] <= X.shape[1]:
        C = X @ X.T
    else:
        C = X.T @ X
    return entropy_of(C)


def prefix_counts(word, starts, nmax, rho, energies):
    """counts[N-1, j, m] = number of eigenvalues below energies[m] of the
    N-site chain starting at starts[j], for every N = 1..nmax.  One LDL^T
    sweep of H - E from the left end gives the pivots of all prefixes; the
    number of negative pivots is the number of eigenvalues below E."""
    starts = np.asarray(starts)
    E = np.asarray(energies, dtype=float)
    t2 = (rho ** WEIGHT[word].astype(float)) ** 2
    q = np.broadcast_to(-E, (len(starts), len(E))).copy()
    cnt = (q < 0).astype(np.int64)
    out = np.empty((nmax, len(starts), len(E)), dtype=np.int64)
    out[0] = cnt
    for i in range(1, nmax):
        q = np.where(q == 0.0, 1e-300, q)
        q = -E[None, :] - t2[starts + i - 1][:, None] / q
        cnt = cnt + (q < 0)
        out[i] = cnt
    return out


def interval_stack(M, a, l):
    idx = a[:, None] + np.arange(l)[None, :]
    return M[idx[:, :, None], idx[:, None, :]]


def all_interval_entropies(R):
    """Maximum of S(I) over all contiguous intervals for the covariance R."""
    N = R.shape[0]
    best = 0.0
    for l in range(1, N + 1):
        a = np.arange(0, N - l + 1)
        lam = np.linalg.eigvalsh(interval_stack(R, a, l))
        best = max(best, float(h(lam).sum(axis=1).max()))
    return best


def projector(V, n):
    X = V[:, :n]
    return X @ X.T


# ---------------------------------------------------------------------------
# Bookkeeping
# ---------------------------------------------------------------------------

_COUNT = {"ok": 0, "fail": 0}


def report(cond, msg):
    cond = bool(cond)
    _COUNT["ok" if cond else "fail"] += 1
    print(("[ok] " if cond else "[FAIL] ") + msg, flush=True)
    return cond


def note(msg):
    print("     " + msg, flush=True)


# ---------------------------------------------------------------------------
# Default mode
# ---------------------------------------------------------------------------

def check_word(W):
    r = BETA ** 3 - BETA ** 2 - BETA - 1.0
    report(abs(r) < 1e-12,
           "word: beta = %.15f solves beta^3 = beta^2 + beta + 1 (residual %.1e); "
           "fA, fB, fC = %.6f, %.6f, %.6f [float]" % (BETA, r, FA, FB, FC))
    v = [1, 0, 0]
    L = 1
    ok = True
    k = 0
    while L <= len(W):
        pre = W[:L]
        ok &= [int(np.sum(pre == 0)), int(np.sum(pre == 1)), int(np.sum(pre == 2))] == v
        v = [v[0] + v[1] + v[2], v[0], v[1]]
        L = sum(v)
        k += 1
    report(ok, "word: the prefix of length L_k is sigma^k(A): letter counts follow "
               "(a, b, c) -> (a + b + c, a, b) for k <= %d [exact]" % (k - 1))
    C = np.where(W[1:-2] == 2)[0] + 1
    B = np.where(W[:-1] == 1)[0]
    ok = (np.all(W[C - 1] == 0) and np.all(W[C + 1] == 0) and np.all(W[C + 2] == 1)
          and np.all(W[B + 1] == 0))
    report(ok, "word: in the first %d letters every C is preceded by A and followed by AB, "
               "and every B is followed by A; so C bonds never share a site and no factor "
               "CAC, CBC, CCC or BB occurs there [exact, finite prefix]" % len(W))


def check_entropy_function():
    t = np.concatenate([np.logspace(-15, -1, 400001), np.linspace(1e-6, 0.5, 600001)])
    x = np.concatenate([t, 1.0 - t])
    x = x[(x > 0) & (x < 1)]
    hx = h(x)
    g = 2.0 * np.sqrt(x * (1.0 - x))
    ratio = float(np.max(hx / g))
    report(np.all(hx <= g * (1 + 1e-12)),
           "Lemma 3(a): h(x) <= 2 sqrt(x(1-x)) at %d grid points of (0,1); "
           "max of h/(2 sqrt(x(1-x))) = %.6f, attained at x = 1/2 [float]" % (x.size, ratio))
    u = np.linspace(1e-9, 2 ** -0.5, 1000001)
    f = u * (2.0 * np.log(1.0 / u) + 1.0)
    report(f.max() <= 2 * math.exp(-0.5) + 1e-12 and 2 * math.exp(-0.5) < math.sqrt(2.0),
           "Lemma 3(a) step: max of u(2 log(1/u) + 1) on (0, 2^-1/2] is %.6f <= 2 e^-1/2 = %.6f "
           "< sqrt 2 [float]" % (f.max(), 2 * math.exp(-0.5)))
    report(np.all(hx <= 2 * LN2 * np.sqrt(x * (1.0 - x)) * (1 + 1e-12)),
           "remark only: the sharper h(x) <= 2 log 2 sqrt(x(1-x)) holds on the same grid "
           "(recalled inequality, not used by Theorem A) [float]")


def bulk_gap_estimate(W, rho, label, refs=((0, 6000), (10007, 6000), (777, 5999)),
                      half=12, tol=1e-6):
    """Floating-point estimate of a bulk gap: in each reference chain take the
    eigenpairs with indices near nu*N, drop end states (weight below tol on
    the middle half of the chain), take the widest spacing between consecutive
    remaining (bulk) levels, and intersect over the reference chains."""
    nu = label_value(label)
    los, his = [], []
    for s, N in refs:
        e = hoppings(W, s, N, rho)
        i = int(round(nu * N))
        i0, i1 = max(i - half, 0), min(i + half, N - 1)
        w, v = eigh_tridiagonal(np.zeros(N), e, select='i', select_range=(i0, i1))
        mid = np.sum(v[N // 4:N - N // 4, :] ** 2, axis=0)
        wb = w[mid > tol]
        j = int(np.argmax(np.diff(wb)))
        los.append(wb[j])
        his.append(wb[j + 1])
    return max(los), min(his)


def gap_window(W, rho, label, shrink=0.8):
    lo, hi = bulk_gap_estimate(W, rho, label)
    mu = 0.5 * (lo + hi)
    delta = shrink * 0.5 * (hi - lo)
    return mu, delta, lo, hi


LEMMA1_STARTS = list(range(10)) + [j * 6007 + 11 for j in range(1, 31)]
LEMMA1_NMAX = 3000


def check_lemma1_and_2(W):
    starts = LEMMA1_STARTS
    nmax = LEMMA1_NMAX
    # proven strong-C windows
    worst = 0
    exact_k = True
    ccum = np.concatenate([np.zeros((1, len(starts)), dtype=np.int64),
                           np.cumsum(np.stack([W[s:s + nmax - 1] == 2 for s in starts], axis=1),
                                     axis=0)])
    for rho in (0.2, 0.35, 0.5, 0.6):
        b = rho + rho * rho
        E = [-1 + 1e-9, -b - 1e-9, -(1 + b) / 2, b + 1e-9, 1 - 1e-9]
        c = prefix_counts(W, starts, nmax, rho, E)
        worst = max(worst, int((c[:, :, 1] - c[:, :, 0]).max()), int((c[:, :, 4] - c[:, :, 3]).max()))
        exact_k &= bool(np.all(c[:, :, 2] == ccum))
    report(worst == 0,
           "Lemma 1, strong-C windows (-1,-b) and (b,1), b = rho + rho^2 (proven bulk gaps), "
           "rho in {0.2, 0.35, 0.5, 0.6}, %d starts, every N <= %d: no eigenvalue inside up to "
           "1e-9 (Lemma 1 allows two) [float]" % (len(starts), nmax))
    report(exact_k,
           "Corollary D count on the same chains: exactly #C levels below -(1+b)/2 for every "
           "N <= %d [float]" % nmax)

    windows = []
    for rho in (0.2, 0.5, 0.8, 0.95):
        mu, delta, lo, hi = gap_window(W, rho, (0, 1, 1))
        windows.append((rho, (0, 1, 1), mu, delta, lo, hi))
        windows.append((rho, (1, 0, 0), -mu, delta, -hi, -lo))
    for lab in ((0, 1, 0), (1, 0, 1)):
        mu, delta, lo, hi = gap_window(W, 0.5, lab)
        windows.append((0.5, lab, mu, delta, lo, hi))
    note("bulk-gap estimates (float; three reference chains of about 6000 sites, end states "
         "removed); test windows are the central 80%:")
    for rho, lab, mu, delta, lo, hi in windows:
        note("  rho=%.2f label %-10s nu=%.5f bulk gap ~ [%.5f, %.5f]  window mu=%+.5f delta=%.5f"
             % (rho, str(lab), label_value(lab), lo, hi, mu, delta))
    worst, seen1, seen2, total = 0, 0, 0, 0
    for rho, lab, mu, delta, lo, hi in windows:
        c = prefix_counts(W, starts, nmax, rho, [mu - delta, mu + delta])
        k = c[:, :, 1] - c[:, :, 0]
        worst = max(worst, int(k.max()))
        seen1 += int(np.sum(k >= 1))
        seen2 += int(np.sum(k == 2))
        total += k.size
    report(worst <= 2,
           "Lemma 1, %d estimated gap windows (dimer labels (0,1,1), (1,0,0) at rho in "
           "{0.2, 0.5, 0.8, 0.95}; (0,1,0), (1,0,1) at rho = 1/2), %d starts, every N <= %d: at "
           "most 2 eigenvalues inside (max %d; %d of %d pairs of chain and window have one or more, "
           "%d have two) "
           "[float; windows are floating-point estimates]"
           % (len(windows), len(starts), nmax, worst, seen1, total, seen2))

    # Lemma 2 on explicit eigenvalues
    ok, cnt, mingap = True, 0, np.inf
    sc = [(0.5, None, -(1 + 0.75) / 2, (1 - 0.75) / 2)]
    sample = sc + [(rho, lab, mu, delta) for rho, lab, mu, delta, _, _ in windows]
    for rho, lab, mu, delta in sample:
        for s in starts[:10]:
            for N in list(range(1, 61)) + [233, 234, 1001]:
                e = hoppings(W, s, N, rho)
                inside = np.sort(eigenvalues_in(e, mu - delta, mu + delta))
                inside = inside[inside < mu + delta]
                pts = np.concatenate([[mu - delta], inside, [mu + delta]])
                j = int(np.argmax(np.diff(pts)))
                muF = 0.5 * (pts[j] + pts[j + 1])
                r = delta / 3 * (1 - 1e-12)
                near = eigenvalues_in(e, muF - r, muF + r)
                between = eigenvalues_in(e, min(mu, muF), max(mu, muF))
                ok &= len(inside) <= 2 and len(near) == 0 and len(between) <= 2
                mingap = min(mingap, (pts[j + 1] - pts[j]) / 2 / delta)
                cnt += 1
    report(ok, "Lemma 2 on %d pairs of chain and window (10 starts, N = 1..60, 233, 234, 1001; one proven and %d "
               "estimated windows): the midpoint mu_F of the longest piece has no eigenvalue "
               "within delta/3, and at most 2 levels lie between mu and mu_F (smallest half-length "
               "of the longest piece seen: %.3f delta >= delta/3) [float]" % (cnt, len(windows), mingap))
    return windows


def commutator_trace_norms(H, l):
    """Trace norms of [H, Q] for all intervals of length l, by singular values."""
    N = H.shape[0]
    a = np.arange(0, N - l + 1)
    q = np.zeros((len(a), N))
    for r, a0 in enumerate(a):
        q[r, a0:a0 + l] = 1.0
    M = H[None, :, :] * (q[:, None, :] - q[:, :, None])
    return np.linalg.svd(M, compute_uv=False).sum(axis=1)


def crossing_hoppings(e, N, a, l, power=1):
    """Sum of (hopping ** power) over the bonds that cross the boundary of [a, a+l)."""
    out = np.zeros(len(a))
    left = a > 0
    out[left] += e[a[left] - 1] ** power
    right = a + l < N
    out[right] += e[(a + l)[right] - 1] ** power
    return out


def lemma3_on(e, w, V, muF, cns):
    N = len(w)
    n = int(np.sum(w < muF))
    gamma = float(np.min(np.abs(w - muF)))
    R = projector(V, n)
    dev_id, worst_i, worst_ii, worst_iii, dev_comm, cmax = 0.0, -np.inf, -np.inf, -np.inf, 0.0, 0.0
    for l in range(1, N):
        a = np.arange(0, N - l + 1)
        lam = np.linalg.eigvalsh(interval_stack(R, a, l))
        S = h(lam).sum(axis=1)
        T1 = np.sqrt(np.clip(lam * (1 - lam), 0.0, None)).sum(axis=1)
        idx = a[:, None] + np.arange(l)[None, :]
        comp = np.array([np.r_[0:a0, a0 + l:N] for a0 in a])
        Y = R[idx[:, :, None], comp[:, None, :]]
        T1s = np.linalg.svd(Y, compute_uv=False).sum(axis=1)
        cn = cns[l]
        if l >= 2:
            exact = 2 * crossing_hoppings(e, N, a, l)
        else:
            exact = 2 * np.sqrt(crossing_hoppings(e, N, a, l, power=2))
        dev_id = max(dev_id, float(np.abs(T1 - T1s).max()))
        dev_comm = max(dev_comm, float(np.abs(cn - exact).max()))
        worst_iii = max(worst_iii, float((cn - 2 * crossing_hoppings(e, N, a, l)).max()))
        worst_i = max(worst_i, float((S - 2 * T1s).max()))
        worst_ii = max(worst_ii, float((2 * T1s - cn / gamma).max()))
        cmax = max(cmax, float(cn.max()))
    return dev_id, worst_i, worst_ii, worst_iii, dev_comm, cmax, gamma


def check_lemma3(W, windows):
    cases = []
    dim = {(rho, lab): (mu, delta) for rho, lab, mu, delta, _, _ in windows}
    for rho, s, N in ((0.5, 0, 48), (0.5, 20011, 49), (0.3, 777, 40), (0.8, 5, 45)):
        e = hoppings(W, s, N, rho)
        w, V = eigensystem(e)
        H = dense(e)
        cns = {l: commutator_trace_norms(H, l) for l in range(1, N)}
        mus = []
        if rho < GOLDEN:
            b = rho + rho * rho
            mus.append(("strong-C", -(1 + b) / 2))
        if (rho, (0, 1, 1)) in dim:
            mu, delta = dim[(rho, (0, 1, 1))]
            mus.append(("dimer", mu))
        for name, n in (("1/2", N // 2), ("1/3", int(round(N / 3)))):
            mus.append((name, 0.5 * (w[n - 1] + w[n])))
        for name, muF in mus:
            cases.append((rho, s, N, name) + lemma3_on(e, w, V, muF, cns))
    dev_id = max(c[4] for c in cases)
    wi = max(c[5] for c in cases)
    wii = max(c[6] for c in cases)
    wiii = max(c[7] for c in cases)
    dcomm = max(c[8] for c in cases)
    cmax = max(c[9] for c in cases)
    report(dev_id < 2e-6,
           "Lemma 3 identity: sum_j sqrt(lam_j(1-lam_j)) equals ||Q R (1-Q)||_1 computed from "
           "singular values, %d cases (4 chains, N = 40..49; gap and in-spectrum Fermi levels), "
           "all proper intervals; max deviation %.1e (eigenvalues near 0 and 1 carry square-root "
           "rounding of order sqrt(eps) each) [float]" % (len(cases), dev_id))
    report(wi <= 1e-12,
           "Lemma 3 (i): S(I) <= 2 ||Q R (1-Q)||_1 on the same intervals; largest value of the "
           "difference %.1e [float]" % wi)
    report(wii <= 1e-9,
           "Lemma 3 (ii): 2 ||Q R (1-Q)||_1 <= ||[H,Q]||_1 / gamma on the same intervals; largest "
           "value of the difference %.3f [float]" % wii)
    report(dcomm < 1e-12 and wiii <= 1e-12 and cmax <= 4 + 1e-12,
           "Lemma 3 (iii): ||[H,Q]||_1 equals 2(t + t') for the two crossing hoppings when |I| >= 2 "
           "and 2 sqrt(t^2 + t'^2) when |I| = 1 (deviation %.1e); it never exceeds 2(t + t') <= 4 "
           "(max %.4f) [float]" % (dcomm, cmax))


def check_lemma4(W):
    worst = 0.0
    cases = 0
    for rho, s, N in ((0.5, 20011, 40), (0.8, 0, 41), (0.3, 777, 40), (0.95, 3, 39)):
        w, V = eigensystem(hoppings(W, s, N, rho))
        prev = None
        for n in range(0, N + 1):
            R = projector(V, n)
            cur = []
            for l in range(1, N + 1):
                a = np.arange(0, N - l + 1)
                cur.append(h(np.linalg.eigvalsh(interval_stack(R, a, l))).sum(axis=1))
            if prev is not None:
                worst = max(worst, max(float(np.abs(x - y).max()) for x, y in zip(cur, prev)))
            prev = cur
        cases += 1
    report(worst <= 2 * LN2 + 1e-12,
           "Lemma 4: |S_{n+1}(I) - S_n(I)| <= 2 log 2 = %.4f for every particle number and every "
           "interval of %d chains (N = 39..41, rho in {0.3, 0.5, 0.8, 0.95}); max seen %.4f [float]"
           % (2 * LN2, cases, worst))


def check_theorem_A(W, windows):
    dim = {(rho, lab): (mu, delta) for rho, lab, mu, delta, _, _ in windows}
    rows = []
    for rho in (0.3, 0.5, 0.8):
        wins = []
        if rho < GOLDEN:
            b = rho + rho * rho
            wins.append(("strong-C, proven delta' = (1-b)/2", -(1 + b) / 2, (1 - b) / 2))
        if (rho, (0, 1, 1)) in dim:
            mu, delta = dim[(rho, (0, 1, 1))]
            wins.append(("dimer, float delta", mu, delta))
        for s in (0, 20011):
            for N in (60, 61):
                e = hoppings(W, s, N, rho)
                w, V = eigensystem(e)
                for name, mu, delta in wins:
                    nF = int(np.sum(w < mu))
                    inside = np.sort(w[(w > mu - delta) & (w < mu + delta)])
                    pts = np.concatenate([[mu - delta], inside, [mu + delta]])
                    j = int(np.argmax(np.diff(pts)))
                    muF = 0.5 * (pts[j] + pts[j + 1])
                    gamma = float(np.min(np.abs(w - muF)))
                    nstar = int(np.sum(w < muF))
                    margin, sstar = np.inf, None
                    for n in range(max(0, nF - 5), min(N, nF + 5) + 1):
                        Smax = all_interval_entropies(projector(V, n))
                        bound = 12 / delta + 2 * LN2 * (abs(n - nF) + 2)
                        margin = min(margin, bound - Smax)
                        if n == nstar:
                            sstar = Smax
                    rows.append((rho, s, N, name, len(inside), gamma / delta, nstar - nF,
                                 margin, sstar, 4 / gamma))
    okA = all(r[7] >= 0 for r in rows)
    okL = all(r[4] <= 2 and r[5] >= 1 / 3 - 1e-12 and abs(r[6]) <= 2 for r in rows)
    okS = all(r[8] is not None and r[8] <= r[9] for r in rows)
    report(okL, "Theorem A setup on %d cases (rho in {0.3, 0.5, 0.8}, starts 0 and 20011, N = 60, "
                "61): at most 2 levels in the window, gamma >= delta/3, |n_F(mu_F) - n_F(mu)| <= 2 "
                "[float]" % len(rows))
    report(okS, "Theorem A proof step: S(I) <= 4/gamma for all intervals at the auxiliary Fermi "
                "level mu_F (largest S %.3f, smallest 4/gamma %.1f) [float]"
           % (max(r[8] for r in rows), min(r[9] for r in rows)))
    report(okA, "Theorem A: S_n(I) <= 12/delta + 2 log 2 (|n - n_F(mu)| + 2) for all intervals and "
                "|n - n_F(mu)| <= 5 on the same cases (smallest margin %.2f) [float; delta is proven "
                "for the strong-C window and estimated for the dimer window]"
           % min(r[7] for r in rows))


def check_corollary_D(W):
    ok_count, ok_sv, ok_S, ok_gap = True, True, True, True
    worst_ratio, ncase = 0.0, 0
    starts = (0, 1, 2, 5, 20011, 123457)
    lengths = list(range(1, 13)) + [33, 34, 101]
    for rho in (0.2, 0.4, 0.5, 0.6):
        b = rho + rho * rho
        bound = 8.0 / (1.0 - rho - rho * rho)
        for s in starts:
            for N in lengths:
                e = hoppings(W, s, N, rho)
                k = int(np.sum(W[s:s + N - 1] == 2))
                w, V = eigensystem(e)
                mu = -(1 + b) / 2
                ok_count &= int(np.sum(w < mu)) == k
                ok_gap &= not np.any(((w > -1 + 1e-12) & (w < -b - 1e-12)) |
                                     ((w > b + 1e-12) & (w < 1 - 1e-12)))
                if N > 1:
                    sig = np.linalg.svd(dense(e)[0::2, 1::2], compute_uv=False)
                    if k > 0:
                        ok_sv &= sig[k - 1] >= 1 - 1e-12
                    if k < len(sig):
                        ok_sv &= sig[k] <= b + 1e-12
                Smax = all_interval_entropies(projector(V, k))
                gamma = float(np.min(np.abs(w - mu)))
                ok_S &= Smax <= bound and Smax <= 4 / gamma + 1e-12 and gamma >= (1 - b) / 2 - 1e-12
                worst_ratio = max(worst_ratio, Smax / bound)
                ncase += 1
    report(ok_sv, "Corollary D, facts from the book: on %d chains (rho in {0.2, 0.4, 0.5, 0.6}, 6 "
                  "starts, N = 1..12, 33, 34, 101) the odd-even block T has sigma_k >= 1 and "
                  "sigma_{k+1} <= b, k = #C [float]" % ncase)
    report(ok_count and ok_gap, "Corollary D: exactly k levels below mu = -(1+b)/2 and none in "
                                "(-1,-b) or (b,1) on the same chains [float]")
    report(ok_S, "Corollary D: S(I) <= 8/(1 - rho - rho^2) and S(I) <= 4/gamma with gamma >= (1-b)/2 "
                 "for every interval of the same chains (largest S/bound %.4f) [float]" % worst_ratio)


def check_proposition_C(W, windows):
    dim = {(rho, lab): (mu, delta) for rho, lab, mu, delta, _, _ in windows}
    worst, worst_res, npts, ncase = 0.0, 0.0, 0, 0
    for rho, s, N in ((0.5, 0, 100), (0.5, 20011, 101), (0.8, 7, 100)):
        e = hoppings(W, s, N, rho)
        H = dense(e)
        w, V = eigensystem(e)
        mus = [0.5 * (w[N // 2 - 1] + w[N // 2])]
        if rho < GOLDEN:
            b = rho + rho * rho
            mus.append(-(1 + b) / 2)
        if (rho, (0, 1, 1)) in dim:
            mu, delta = dim[(rho, (0, 1, 1))]
            inside = np.sort(w[(w > mu - delta) & (w < mu + delta)])
            pts = np.concatenate([[mu - delta], inside, [mu + delta]])
            j = int(np.argmax(np.diff(pts)))
            mus.append(0.5 * (pts[j] + pts[j + 1]))
        dist = np.abs(np.arange(N)[:, None] - np.arange(N)[None, :])
        for muF in mus:
            gamma = float(np.min(np.abs(w - muF)))
            kappa = math.asinh(min(gamma, 1.0) / 4)
            K = (2 * math.asinh(1.0 / gamma) + 12) / math.pi
            R = projector(V, int(np.sum(w < muF)))
            worst = max(worst, float(np.max(np.abs(R) / (K * np.exp(-kappa * dist)))))
            ncase += 1
            # Neumann-series step on the contour
            zs = ([complex(muF, y) for y in np.linspace(-1, 1, 21)] +
                  [complex(x, sgn) for x in np.linspace(-3, muF, 21) for sgn in (-1.0, 1.0)] +
                  [complex(-3.0, y) for y in np.linspace(-1, 1, 11)])
            for sign in (1.0, -1.0):
                D = np.exp(sign * kappa * np.arange(N))
                Hk = (D[:, None] * H) / D[None, :]
                for z in zs:
                    eta = float(np.min(np.abs(w - z)))
                    nrm = 1.0 / np.linalg.svd(Hk - z * np.eye(N), compute_uv=False).min()
                    worst_res = max(worst_res, nrm * eta / 2)
                    npts += 1
    report(worst <= 1.0,
           "Proposition C: |R_ij| <= K_gamma exp(-kappa_gamma |i-j|) for all i, j in %d cases "
           "(3 chains, N = 100, 101; gap and half-filling Fermi levels); largest ratio %.4f [float]"
           % (ncase, worst))
    report(worst_res <= 1.0 + 1e-9,
           "Proposition C step: ||(H_kappa - z)^-1|| <= 2/dist(z, spec H) at %d contour points "
           "for kappa = +-kappa_gamma; largest ratio %.4f [float]" % (npts, worst_res))


def kth_eigenvalue(e, k, lo=-2.5, hi=2.5):
    """k-th smallest eigenvalue (0-based) by Sturm bisection, no eigensolver."""
    def below(E):
        E = float(E)
        cnt, q = 0, -E
        if q < 0:
            cnt += 1
        for t in e.tolist():
            if q == 0.0:
                q = 1e-300
            q = -E - t * t / q          # an overflowing pivot becomes -inf: still negative
            if q < 0:
                cnt += 1
        return cnt
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if below(mid) > k:
            hi = mid
        else:
            lo = mid
        if hi - lo < 1e-15 * max(1.0, abs(mid)):
            break
    return 0.5 * (lo + hi)


def sign_newton(A, tol=1e-14, maxit=100):
    """sign(A) for symmetric invertible A by the scaled Newton iteration."""
    X = A.copy()
    it = 0
    for it in range(maxit):
        Xi = np.linalg.inv(X)
        c = np.sqrt(np.linalg.norm(Xi, 1) / np.linalg.norm(X, 1))
        Xn = 0.5 * (c * X + Xi / c)
        d = np.linalg.norm(Xn - X, 1) / np.linalg.norm(Xn, 1)
        X = Xn
        if d < tol:
            break
    return X, it + 1


def phi(z):
    z = np.clip(z, 0.0, 1.0)
    return h((1 - np.sqrt(1 - z * z)) / 2)


def entropies_method_B(e, n, intervals, gap_out=None):
    """Independent route: Fermi level by Sturm bisection, P = (1 - sign(H - mu_F))/2
    by Newton iteration, S = sum phi(z) over the singular values z of Q(1-2P)(1-Q)."""
    N = len(e) + 1
    lam_n, lam_n1 = kth_eigenvalue(e, n - 1), kth_eigenvalue(e, n)
    if gap_out is not None:
        gap_out.append(lam_n1 - lam_n)
    muF = 0.5 * (lam_n + lam_n1)
    Sg, its = sign_newton(dense(e) - muF * np.eye(N))
    P = 0.5 * (np.eye(N) - Sg)
    P = 0.5 * (P + P.T)
    out = []
    for a, b in intervals:
        Y = P[np.ix_(np.arange(a, b), np.r_[0:a, b:N])]
        z = 2 * np.linalg.svd(Y, compute_uv=False) if Y.size else np.zeros(0)
        out.append(float(phi(z).sum()))
    return out, its, float(np.abs(P @ P - P).max())


def check_independent(W):
    rho, s, N = 0.5, 20011, 300
    e = hoppings(W, s, N, rho)
    w, V = eigensystem(e)
    ints = [(0, 150), (100, 177), (120, 147), (50, 250), (150, 163)]
    worst, idem = 0.0, 0.0
    for n in (150, 100, 75, 60):
        SA = [interval_entropy(V[:, :n], a, b) for a, b in ints]
        SB, its, err = entropies_method_B(e, n, ints)
        worst = max(worst, max(abs(x - y) for x, y in zip(SA, SB)))
        idem = max(idem, err)
    report(worst < 1e-9,
           "independent recomputation (rho = 1/2, s = 20011, N = 300; fillings 1/2, 1/3, 1/4, 1/5; "
           "five intervals): eigenvector route and Sturm-bisection / Newton-sign / singular-value "
           "route agree to %.1e (idempotency error of P %.1e) [float]" % (worst, idem))


def check_discrepancy(W, windows):
    starts = np.array([j * 1009 + (j * j) % 97 for j in range(30)])
    nmax = 5000
    wins = [("strong-C (0,0,1)", -(1 + 0.75) / 2, FC)]
    for rho, lab, mu, delta, _, _ in windows:
        if rho == 0.5:
            wins.append((str(lab), mu, label_value(lab)))
    c = prefix_counts(W, starts, nmax, 0.5, [m for _, m, _ in wins])
    Ns = np.arange(1, nmax + 1)[:, None]
    devs = [float(np.abs(c[:, :, j] - nu * Ns).max()) for j, (_, _, nu) in enumerate(wins)]
    report(max(devs) <= 3.0,
           "Fermi count at gap centres (rho = 1/2; 30 starts, every N <= %d; %d gaps): "
           "max |n_F(mu) - nu N| = %.2f <= 3 [float; Proposition B is only sketched]"
           % (nmax, len(wins), max(devs)))


def check_in_spectrum(W, windows):
    rho, N = 0.5, 2000
    mu_gap = [mu for r, lab, mu, _, _, _ in windows if r == 0.5 and lab == (1, 0, 0)][0]
    ells = [16, 23, 32, 45, 64, 91, 128, 181, 256, 362, 512]
    rng = np.random.default_rng(2024)
    res = {}
    for s in (0, 20011):
        w, V = eigensystem(hoppings(W, s, N, rho))
        fills = {"1/2": N // 2, "1/4": N // 4, "gap (1,0,0)": int(np.sum(w < mu_gap))}
        note("reduced control, chain s = %d: Fermi gaps %s" % (s, ", ".join(
            "%s %.1e" % (k, w[n] - w[n - 1]) for k, n in fills.items())))
        for name, n in fills.items():
            C = projector(V, n)
            means = []
            for l in ells:
                pos = rng.integers(300, N - 300 - l + 1, size=16)
                means.append(np.mean([entropy_of(C[a:a + l, a:a + l]) for a in pos]))
            res.setdefault(name, []).append(np.array(means))
    x = np.log(np.array(ells, float))
    m = np.array(ells) >= 32
    slope = {k: float(np.polyfit(x[m], np.mean(v, axis=0)[m], 1)[0]) for k, v in res.items()}
    report(slope["1/2"] >= 0.12 and slope["1/4"] >= 0.12 and abs(slope["gap (1,0,0)"]) <= 0.06,
           "reduced in-spectrum control (rho = 1/2, N = 2000, starts 0 and 20011, 16 positions per "
           "length, 32 <= l <= 512): slope of the mean S against log l is %.3f at nu = 1/2 and "
           "%.3f at nu = 1/4 (required >= 0.12), %.3f at the gap filling (1,0,0) (required "
           "|slope| <= 0.06) [float]" % (slope["1/2"], slope["1/4"], slope["gap (1,0,0)"]))


def run_default():
    t0 = time.time()
    import scipy
    print("Tribonacci open chain: uniform interval-entropy bound at gap fillings (default replay)")
    note("python %s, numpy %s, scipy %s" % (sys.version.split()[0], np.__version__, scipy.__version__))
    W = tribonacci_word(400000)
    check_word(W)
    check_entropy_function()
    windows = check_lemma1_and_2(W)
    check_lemma3(W, windows)
    check_lemma4(W)
    check_theorem_A(W, windows)
    check_corollary_D(W)
    check_proposition_C(W, windows)
    check_independent(W)
    check_discrepancy(W, windows)
    check_in_spectrum(W, windows)
    note("elapsed %.1f s" % (time.time() - t0))
    return W


# ---------------------------------------------------------------------------
# --full: the numerical tables of the note at their original scale
# ---------------------------------------------------------------------------

EXPECTED = {
    # F1: rho = 1/2, five chains, N0 = 30000; grouping thresholds 1e-3 and 2e-4
    "gaps_found": {1e-3: 58, 2e-4: 120},
    # label, nu, lower edge, upper edge, width (chain s = 0), max |n_F - nu N| (300 starts, N <= 30000)
    "gap_table": [
        ((1, 1, 0), 0.83929, 0.64025, 1.05888, 0.4186, 1.57),
        ((0, 0, 1), 0.16071, -1.05888, -0.64025, 0.4186, 1.57),
        ((1, 0, 0), 0.54369, 0.01020, 0.36583, 0.3556, 1.50),
        ((0, 1, 1), 0.45631, -0.36583, -0.01020, 0.3556, 1.50),
        ((0, 2, 0), 0.59120, 0.37054, 0.43590, 0.0654, 1.99),
        ((1, -1, 1), 0.40880, -0.43590, -0.37054, 0.0654, 1.99),
        ((1, 0, 1), 0.70440, 0.51313, 0.57809, 0.0650, 1.59),
        ((0, 1, 0), 0.29560, -0.57809, -0.51313, 0.0650, 1.59),
        ((0, 1, 2), 0.61702, 0.43753, 0.46421, 0.0267, 1.87),
        ((1, 0, -1), 0.38298, -0.46421, -0.43753, 0.0267, 1.87),
        ((2, -1, 0), 0.79178, 0.61165, 0.63416, 0.0225, 1.86),
        ((-1, 2, 1), 0.20822, -0.63416, -0.61165, 0.0225, 1.86),
        ((-1, 2, 2), 0.36893, -0.47976, -0.46512, 0.0146, 1.85),
        ((2, -1, -1), 0.63107, 0.46512, 0.47976, 0.0146, 1.85),
        ((1, 0, 2), 0.86512, 1.05888, 1.07287, 0.0140, 2.02),
        ((0, 1, -1), 0.13488, -1.07287, -1.05888, 0.0140, 2.02),
    ],
    "disc_max": (2.79, 10),
    # F2: key labels; per rho: chain-0 widths, open flags (with chiral partner), open count of 43
    "label_keys": [(0, 0, 1), (0, 1, 1), (0, 1, 0), (1, -1, 1), (1, 0, -1), (-1, 2, 1), (0, 1, -1)],
    "labels_k2": {
        0.2: ((0.7806, 0.1807, 0.0035, 0.0181, 0.0003, 0.0128, 0.0002), (1, 1, 1, 1, 1, 1, 1), 43),
        0.3: ((0.6599, 0.2560, 0.0108, 0.0365, 0.0021, 0.0208, 0.0013), (1, 1, 1, 1, 1, 1, 1), 43),
        0.4: ((0.5377, 0.3169, 0.0222, 0.0546, 0.0075, 0.0242, 0.0052), (1, 1, 1, 1, 1, 1, 1), 41),
        0.5: ((0.4186, 0.3546, 0.0338, 0.0654, 0.0187, 0.0225, 0.0140), (1, 1, 1, 1, 1, 1, 1), 40),
        0.6: ((0.3081, 0.3586, 0.0391, 0.0653, 0.0325, 0.0196, 0.0267), (1, 1, 1, 1, 1, 1, 1), 41),
        0.7: ((0.2122, 0.3222, 0.0394, 0.0588, 0.0372, 0.0176, 0.0358), (1, 1, 1, 1, 1, 1, 1), 42),
        0.8: ((0.1321, 0.2459, 0.0319, 0.0497, 0.0444, 0.0141, 0.0326), (1, 1, 1, 1, 1, 1, 1), 43),
        0.9: ((0.0632, 0.1355, 0.0176, 0.0316, 0.0400, 0.0076, 0.0158), (1, 1, 1, 1, 1, 1, 1), 37),
        0.95: ((0.0311, 0.0697, 0.0091, 0.0173, 0.0225, 0.0037, 0.0086), (1, 1, 1, 1, 1, 0, 1), 30),
    },
    # max(|a|,|b|,|c|) <= 3 at rho = 1/2 and 4/5: open count, number of labels, three nearby gaps (lo, hi, width)
    "labels_k3": {
        0.5: (79, 87, {(2, -3, 0): (-0.63675, -0.63417, 0.00257), (2, -2, -1): (-0.49924, -0.49014, 0.0091), (1, -1, 0): (-0.59757, -0.59723, 0.000332)}),
        0.8: (81, 87, {(2, -3, 0): (-1.18891, -1.18745, 0.00146), (2, -2, -1): (-0.76518, -0.75735, 0.00783), (1, -1, 0): (-1.06721, -1.05924, 0.00797)}),
    },
    # F3: (rho, s, filling): n, E_F, slope l>=32, err, slope l>=300, err, power p 16/50/84,
    #     residual amplitudes at periods log(beta^1, beta^2, beta^4), noise reference,
    #     slope of the maximum over positions, max S/log l (l >= 32), Fermi gap
    "intervals": {
        (0.5, 0, '1/2'): (5304, 0.0000, 0.239, 0.023, 0.330, 0.081, (0.01, 0.08, 0.31), (0.032, 0.070, 0.066), 0.117, 0.272, 0.856, 4.19e-12),
        (0.5, 0, '1/3'): (3536, -0.4994, 0.136, 0.015, 0.226, 0.050, (0.30, 0.58, 0.92), (0.031, 0.048, 0.028), 0.077, 0.108, 0.739, 3.71e-14),
        (0.5, 0, '1/4'): (2652, -0.5967, 0.296, 0.011, 0.278, 0.038, (0.01, 0.01, 0.04), (0.010, 0.008, 0.007), 0.059, 0.251, 0.761, 6.89e-05),
        (0.5, 0, '1/5'): (2122, -0.6368, 0.218, 0.016, 0.215, 0.053, (0.01, 0.12, 0.24), (0.026, 0.057, 0.039), 0.093, 0.170, 0.604, 2.22e-16),
        (0.5, 0, 'gap[0,1,0]'): (3135, -0.5612, 0.017, 0.011, 0.066, 0.033, (1.00, 1.00, 1.00), (0.015, 0.011, 0.014), 0.057, -0.006, 0.448, 0.0338),
        (0.5, 0, 'gap[1,0,0]'): (5768, 0.1885, -0.013, 0.013, -0.013, 0.037, (0.01, 0.43, 1.00), (0.022, 0.033, 0.006), 0.069, -0.009, 0.389, 0.355),
        (0.5, 20011, '1/2'): (5304, 0.0000, 0.238, 0.020, 0.298, 0.073, (0.01, 0.10, 0.29), (0.078, 0.033, 0.014), 0.107, 0.260, 0.855, 4.19e-12),
        (0.5, 20011, '1/3'): (3536, -0.4994, 0.146, 0.014, 0.285, 0.045, (0.33, 0.54, 0.78), (0.052, 0.008, 0.047), 0.079, 0.165, 0.721, 3.69e-14),
        (0.5, 20011, '1/4'): (2652, -0.5967, 0.272, 0.009, 0.133, 0.031, (0.01, 0.01, 0.01), (0.047, 0.009, 0.042), 0.054, 0.211, 0.759, 7.54e-05),
        (0.5, 20011, '1/5'): (2122, -0.6368, 0.172, 0.020, 0.255, 0.062, (0.22, 0.40, 0.59), (0.039, 0.048, 0.043), 0.101, 0.143, 0.655, 5.33e-15),
        (0.5, 20011, 'gap[0,1,0]'): (3135, -0.5596, -0.011, 0.010, -0.020, 0.029, (0.01, 1.00, 1.00), (0.030, 0.024, 0.025), 0.056, -0.023, 0.448, 0.0371),
        (0.5, 20011, 'gap[1,0,0]'): (5768, 0.1880, 0.005, 0.013, -0.014, 0.038, (0.01, 0.41, 1.00), (0.029, 0.026, 0.008), 0.070, -0.015, 0.389, 0.356),
        (0.8, 0, '1/2'): (5304, 0.0000, 0.285, 0.011, 0.321, 0.039, (0.01, 0.01, 0.07), (0.015, 0.032, 0.032), 0.056, 0.324, 0.676, 2.08e-05),
        (0.8, 0, '1/3'): (3536, -0.7698, 0.309, 0.003, 0.293, 0.012, (0.01, 0.01, 0.01), (0.002, 0.005, 0.007), 0.019, 0.306, 0.588, 0.000143),
        (0.8, 0, '1/4'): (2652, -1.0534, 0.334, 0.004, 0.329, 0.013, (0.01, 0.02, 0.04), (0.003, 0.004, 0.010), 0.020, 0.328, 0.572, 0.000191),
        (0.8, 0, '1/5'): (2122, -1.1917, 0.216, 0.010, 0.194, 0.040, (0.01, 0.01, 0.01), (0.005, 0.019, 0.017), 0.049, 0.246, 0.552, 1.17e-05),
    },
    # F4: (rho, filling): mean midpoint entropy per half length, slope n>=50, err, slope n>=400, err
    "midpoints": {
        (0.5, '1/2'): ((0.88, 1.07, 0.92, 1.08, 1.14, 1.27, 1.36, 1.46), 0.115, 0.023, 0.152, 0.055),
        (0.5, '1/3'): ((0.78, 0.81, 0.75, 0.83, 0.82, 0.86, 0.84, 0.92), 0.028, 0.013, 0.042, 0.034),
        (0.5, '1/4'): ((0.84, 0.97, 1.04, 1.17, 1.30, 1.40, 1.47, 1.53), 0.144, 0.010, 0.109, 0.019),
        (0.5, '1/5'): ((0.53, 0.46, 0.49, 0.47, 0.48, 0.61, 0.56, 0.74), 0.057, 0.015, 0.108, 0.037),
        (0.5, 'gap[0,1,0]'): ((0.52, 0.53, 0.52, 0.52, 0.52, 0.52, 0.51, 0.50), -0.006, 0.009, -0.012, 0.021),
        (0.5, 'gap[1,0,0]'): ((0.41, 0.40, 0.38, 0.35, 0.41, 0.39, 0.38, 0.32), -0.011, 0.012, -0.041, 0.026),
        (0.8, '1/2'): ((1.07, 1.15, 1.28, 1.51, 1.57, 1.41, 1.62), 0.128, 0.014, 0.027, 0.031),
        (0.8, '1/3'): ((1.04, 1.13, 1.27, 1.37, 1.48, 1.56, 1.55), 0.134, 0.005, 0.091, 0.017),
        (0.8, '1/4'): ((1.01, 1.06, 1.19, 1.36, 1.46, 1.53, 1.66), 0.162, 0.005, 0.143, 0.013),
        (0.8, '1/5'): ((0.95, 1.04, 0.99, 0.97, 1.04, 1.36, 1.30), 0.089, 0.009, 0.187, 0.024),
    },
    "mid_halves": {0.5: (25, 50, 100, 200, 400, 800, 1600, 3200), 0.8: (50, 100, 200, 400, 800, 1600, 3200)},
    "mid_starts": {0.5: 40, 0.8: 30},
    # F3: (rho, s, filling) with Fermi gap < PAIR_GAP, other member of the pair occupied:
    #     slope l>=32, slope l>=300, largest change of one entropy, largest change of a position mean
    "swap": {
        (0.5, 0, '1/2'): (0.2598, 0.0239, 0.4108, 0.0862, 1.3853, 0.3077),
        (0.5, 0, '1/3'): (0.0414, 0.0139, -0.0171, 0.0499, 0.6931, 0.5481),
        (0.5, 0, '1/5'): (0.1731, 0.0194, 0.1471, 0.0682, 0.6929, 0.3030),
        (0.5, 20011, '1/2'): (0.2476, 0.0188, 0.3357, 0.0662, 1.2145, 0.1349),
        (0.5, 20011, '1/3'): (0.0314, 0.0134, 0.0304, 0.0406, 0.6931, 0.5855),
        (0.5, 20011, '1/5'): (0.1764, 0.0179, 0.2125, 0.0570, 0.6777, 0.2575),
    },
    # F4: (rho, filling) with chains of Fermi gap < PAIR_GAP: count per half length, mean S with the
    #     other member occupied, slope n>=50, slope n>=400 (fillings not listed have no such chain)
    "mid_swap": {
        (0.5, '1/2'): ((0, 0, 0, 0, 13, 24, 40, 40), (0.88, 1.07, 0.92, 1.08, 1.15, 1.27, 1.44, 1.72), 0.162, 0.272),
        (0.5, '1/3'): ((0, 0, 0, 0, 0, 0, 3, 14), (0.78, 0.81, 0.75, 0.83, 0.82, 0.86, 0.84, 0.92), 0.028, 0.042),
        (0.5, '1/5'): ((0, 0, 0, 0, 1, 7, 13, 29), (0.53, 0.46, 0.49, 0.47, 0.48, 0.61, 0.54, 0.64), 0.040, 0.061),
    },
    # F2: number of grouping gaps (threshold 1e-3) at rho = 0.95
    "grouping_095": 118,
    # chains with |round(nu N) - n_g| <= 2 per half length, n_g = count below the nearby gap centre
    "nearby": {
        (0.5, '1/5'): (40, 40, 40, 40, 40, 40, 40, 1),
        (0.5, '1/3'): (40, 40, 40, 40, 40, 0, 0, 0),
        (0.5, '1/4'): (40, 40, 40, 40, 38, 3, 0, 0),
        (0.8, '1/5'): (30, 30, 30, 30, 30, 30, 0),
        (0.8, '1/3'): (30, 30, 30, 30, 0, 0, 0),
        (0.8, '1/4'): (30, 30, 30, 30, 0, 0, 0),
    },
}

GAP_N0 = 30000
MARGIN = 1500                 # bulk margin of the interval runs
SMAX = 300000                 # starts of the midpoint runs are drawn from [0, SMAX)
FULL_RHOS = (0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)
GAP_FILLS_HALF = (("gap[0,1,0]", -0.5456), ("gap[1,0,0]", 0.18801))   # gap centres at rho = 1/2


def gap_chains(N0=GAP_N0):
    return [(0, N0), (10007, N0), (3 * N0 // 2, N0 - 1), (777, (2 * N0) // 3), (55555, N0 // 2 + 3)]


def chain_spectra(W, rho, chains):
    return [np.sort(eigenvalues(hoppings(W, s, N, rho))) for s, N in chains]


def grouping_gaps(W, chains, specs, wmin, K=12):
    """Bulk-gap candidates between consecutive eigenvalue groups (spacing > wmin,
    groups of at least 3 levels) of chain 0, kept if every chain has at most two
    eigenvalues inside; each is given the integer label (a, b, c) that minimises
    max over chains |n_F(centre) - (a #A + b #B + c #C)|."""
    letters = []
    for s, N in chains:
        bw = W[s:s + N - 1]
        letters.append(np.array([np.sum(bw == 0), np.sum(bw == 1), np.sum(bw == 2)]))
    Ns = np.array([N for _, N in chains])
    ev0 = specs[0]
    cut = np.where(np.diff(ev0) > wmin)[0]
    groups = np.split(np.arange(len(ev0)), cut + 1)
    big = [g for g in groups if len(g) >= 3]
    r = np.arange(-K, K + 1)
    A_, B_, C_ = np.meshgrid(r, r, r, indexing='ij')
    LAB = np.stack([A_.ravel(), B_.ravel(), C_.ravel()], 1)
    VAL = LAB @ np.array([FA, FB, FC])
    out = []
    for g1, g2 in zip(big[:-1], big[1:]):
        lo, hi = ev0[g1[-1]], ev0[g2[0]]
        if any(np.sum((ev > lo + 1e-12) & (ev < hi - 1e-12)) > 2 for ev in specs):
            continue
        mu = 0.5 * (lo + hi)
        nF = np.array([int(np.searchsorted(ev, mu)) for ev in specs])
        nu_est = float(np.mean(nF / Ns))
        best = None
        for i in np.where(np.abs(VAL - nu_est) < 5.0 / min(Ns))[0]:
            lab = LAB[i]
            dev = [int(nF[j] - lab @ letters[j]) for j in range(len(specs))]
            key = (max(abs(d) for d in dev), int(np.abs(lab).sum()))
            if best is None or key < best[0]:
                best = (key, lab)
        rec = dict(lo=float(lo), hi=float(hi), width=float(hi - lo), centre=float(mu))
        if best is not None:
            rec["label"] = tuple(int(x) for x in best[1])
        out.append(rec)
    return out


def fermi_discrepancy(W, rho, gaps, nstarts=300, nmax=30000):
    """max over starts j*1009 + j^2 mod 97 (j < nstarts) and all N <= nmax of
    |n_F(centre) - nu N| and |n_F(centre) - (a #A + b #B + c #C)|, per gap, by one
    LDL^T sweep from the left end of every start."""
    mu = np.array([g["centre"] for g in gaps])
    lab = np.array([g["label"] for g in gaps], float)
    nu = lab @ np.array([FA, FB, FC])
    starts = np.array([j * 1009 + (j * j) % 97 for j in range(nstarts)])
    T2 = (rho ** WEIGHT[W].astype(float)) ** 2
    S, M = len(starts), len(gaps)
    cnt = np.zeros((S, M))
    let = np.zeros((S, 3))
    dnu, dlab = np.zeros(M), np.zeros(M)
    q = np.broadcast_to(-mu, (S, M)).copy()
    for i in range(nmax):
        if i > 0:
            with np.errstate(divide="ignore", over="ignore"):
                q = -mu[None, :] - T2[starts + i - 1][:, None] / q
            let[np.arange(S), W[starts + i - 1]] += 1
        cnt += (q < 0)
        dnu = np.maximum(dnu, np.abs(cnt - nu[None, :] * (i + 1)).max(0))
        dlab = np.maximum(dlab, np.abs(cnt - let @ lab.T).max(0))
    return dnu, dlab


def gap_labels(kmax):
    labels = []
    for a, b, c in itertools.product(range(-kmax, kmax + 1), repeat=3):
        v = a * FA + b * FB + c * FC
        if 1e-9 < v < 1 - 1e-9:
            labels.append(((a, b, c), v))
    labels.sort(key=lambda x: x[1])
    return labels


def label_window(ev, sp, v, N):
    i = int(round(v * N))
    lo, hi = max(i - 12, 0), min(i + 12, N - 2)
    j = lo + int(np.argmax(sp[lo:hi + 1]))
    return ev[j], ev[j + 1], float(np.median(sp[lo:hi + 1]))


def label_scan(chains, specs, labels, intersect):
    """For each label, the widest spacing among the levels with index within 12
    of nu N: of chain 0 only (intersect=False) or intersected over all chains.
    Open if non-empty, every chain has at most two eigenvalues inside, and the
    width is at least 6 times the (largest) median spacing."""
    sps = [np.diff(ev) for ev in specs]
    res = {}
    for lab, v in labels:
        if intersect:
            Js = [label_window(ev, sp, v, N) for ev, sp, (_, N) in zip(specs, sps, chains)]
            E1, E2, med = max(J[0] for J in Js), min(J[1] for J in Js), max(J[2] for J in Js)
        else:
            E1, E2, med = label_window(specs[0], sps[0], v, chains[0][1])
        ok = E2 > E1
        if ok:
            inside = [int(np.sum((ev > E1 + 1e-13) & (ev < E2 - 1e-13))) for ev in specs]
            ok = max(inside) <= 2 and (E2 - E1) >= 6 * med
        res[lab] = dict(nu=v, open=bool(ok), width=float(max(E2 - E1, 0.0)), lo=float(E1), hi=float(E2))
    return res


def with_partner(res):
    seen = {l for l, r in res.items() if r["open"]}
    return {l for l in res if l in seen or (1 - l[0], 1 - l[1], 1 - l[2]) in seen}


def sub_lengths(kmax):
    a, b, c = 1, 1, 1
    out = [1]
    for _ in range(kmax):
        a, b, c = a + b, a + c, a
        out.append(a)
    return out


def interval_lengths():
    ells = sorted(set([int(round(4 * 1.25 ** j)) for j in range(0, 40)] + sub_lengths(14)))
    return [l for l in ells if 4 <= l <= 2600]


def positions_count(l):
    return int(min(48, max(6, round(48 * (300.0 / l) ** 0.8)))) if l > 300 else 48


def chain_fills(w, rho, N):
    fills = {"%d/%d" % (p, q): int(round(p * N / q)) for p, q in ((1, 2), (1, 3), (1, 4), (1, 5))}
    if abs(rho - 0.5) < 1e-12:
        for name, E in GAP_FILLS_HALF:
            fills[name] = int(np.searchsorted(w, E))
    return fills


PAIR_GAP = 1e-8               # Fermi gaps below this are near-degenerate pairs (sensitivity test)


def swapped_entropies(v, n, positions):
    """Entropies at the given left ends when the lowest empty level n is occupied
    instead of the highest occupied level n - 1 (columns of v are eigenvectors)."""
    V = np.concatenate([v[:, :n - 1], v[:, n:n + 1]], axis=1)
    return {l: [(int(a), float(interval_entropy(V, int(a), int(a) + l))) for a in pos]
            for l, pos in positions.items()}


def interval_run(W, rho, s, N):
    """Bulk interval entropies of one chain: for every filling and length l,
    random left ends in [MARGIN, N - MARGIN - l] (generator seed 12345 + s).
    Where the two levels at the Fermi level are closer than PAIR_GAP, the
    entropies with the other member of the pair occupied are added."""
    rng = np.random.default_rng(12345 + s)
    w, v = eigensystem(hoppings(W, s, N, rho))
    recs = []
    for name, n in chain_fills(w, rho, N).items():
        V = v[:, :n]
        res, posd = {}, {}
        for l in interval_lengths():
            pos = np.sort(rng.choice(np.arange(MARGIN, N - MARGIN - l + 1), size=positions_count(l),
                                     replace=False))
            posd[l] = pos
            res[l] = [(int(a), float(interval_entropy(V, a, a + l))) for a in pos]
        rec = dict(fill=name, n=n, e_occ=float(w[n - 1]), e_emp=float(w[n]), S=res)
        if w[n] - w[n - 1] < PAIR_GAP:
            rec["S_swap"] = swapped_entropies(v, n, posd)
        recs.append(rec)
    return recs


def boot_slope(xs, samples, lo, B=400, seed=1):
    """Slope of the mean against log x for x >= lo, and its bootstrap standard
    deviation (the samples at every x resampled with replacement)."""
    rng = np.random.default_rng(seed)
    m = [i for i, x in enumerate(xs) if x >= lo]
    X = np.log(np.array([xs[i] for i in m], float))
    Y = np.array([np.mean(samples[i]) for i in m])
    a0 = np.polyfit(X, Y, 1)[0]
    bs = []
    for _ in range(B):
        Yb = np.array([np.mean(rng.choice(samples[i], size=len(samples[i]), replace=True)) for i in m])
        bs.append(np.polyfit(X, Yb, 1)[0])
    return float(a0), float(np.std(bs))


def best_power(x, y):
    best = None
    for p in np.linspace(0.005, 1.0, 200):
        Ap = np.vstack([x ** p, np.ones_like(x)]).T
        cp = np.linalg.lstsq(Ap, y, rcond=None)[0]
        q = float(np.sum((y - Ap @ cp) ** 2))
        if best is None or q < best[0]:
            best = (q, p)
    return best[1]


def boot_power(xs, samples, lo, B=200, seed=2):
    """Bootstrap 16/50/84 percentiles of the best p in S = A x^p + B."""
    rng = np.random.default_rng(seed)
    m = [i for i, x in enumerate(xs) if x >= lo]
    X = np.array([xs[i] for i in m], float)
    ps = []
    for _ in range(B):
        Yb = np.array([np.mean(rng.choice(samples[i], size=len(samples[i]), replace=True)) for i in m])
        ps.append(best_power(X, Yb))
    return [float(q) for q in np.percentile(ps, [16, 50, 84])]


def cosine_amplitude(lx, r, P):
    A = np.vstack([np.cos(2 * np.pi * lx / P), np.sin(2 * np.pi * lx / P)]).T
    co = np.linalg.lstsq(A, r, rcond=None)[0]
    return float(np.hypot(*co))


def periodogram(lx, r, sem):
    """Residual cosine amplitudes at the periods log(beta^j), j = 1, 2, 4, and a
    noise reference: the 95th percentile of the largest amplitude over periods
    0.5..3 when the residuals are replaced by Gaussian noise of the observed
    standard errors."""
    Ps = np.linspace(0.5, 3.0, 251)
    at = [cosine_amplitude(lx, r, j * math.log(BETA)) for j in (1, 2, 4)]
    rng = np.random.default_rng(3)
    peaks = []
    for _ in range(200):
        z = rng.normal(0, 1, size=len(r)) * sem
        peaks.append(max(cosine_amplitude(lx, z, P) for P in Ps[::5]))
    return at, float(np.percentile(peaks, 95))


def log_fit(x, y):
    lx = np.log(x)
    A = np.vstack([lx, np.ones_like(lx)]).T
    a, b = np.linalg.lstsq(A, y, rcond=None)[0]
    return a, b, y - A @ [a, b]


def analyse_intervals(recs, lmin=32):
    out = {}
    for r in recs:
        ells = np.array(sorted(r["S"]))
        vals = [np.array([v for _, v in r["S"][l]]) for l in ells]
        mean = np.array([v.mean() for v in vals])
        sem = np.array([v.std(ddof=1) / np.sqrt(len(v)) for v in vals])
        m = ells >= lmin
        _, _, r1 = log_fit(ells[m].astype(float), mean[m])
        a32, e32 = boot_slope(list(ells), vals, 32)
        a300, e300 = boot_slope(list(ells), vals, 300)
        at, noise = periodogram(np.log(ells[m]), r1, sem[m])
        mx = np.array([v.max() for v in vals])
        amax, _, _ = log_fit(ells[m].astype(float), mx[m])
        out[r["fill"]] = dict(n=r["n"], EF=0.5 * (r["e_occ"] + r["e_emp"]), a32=a32, e32=e32,
                              a300=a300, e300=e300, p=boot_power(list(ells), vals, 32), at=at,
                              noise=noise, amax=float(amax),
                              ratio=float((mx[m] / np.log(ells[m])).max()),
                              fermi_gap=r["e_emp"] - r["e_occ"])
        if "S_swap" in r:
            sw = [np.array([v for _, v in r["S_swap"][l]]) for l in ells]
            b32, f32 = boot_slope(list(ells), sw, 32)
            b300, f300 = boot_slope(list(ells), sw, 300)
            out[r["fill"]]["swap"] = dict(
                a32=b32, e32=f32, a300=b300, e300=f300,
                dmax=float(max(np.abs(x - y).max() for x, y in zip(sw, vals))),
                dmean=float(max(abs(x.mean() - y.mean()) for x, y in zip(sw, vals))))
    return out


def midpoint_run(W, rho, nstarts, halves):
    """Left-half entropies of N = 2n chains with starts drawn from [0, SMAX)
    (generator seed 777), for every filling."""
    rng = np.random.default_rng(777)
    rows = []
    for n in halves:
        N = 2 * n
        for s in rng.integers(0, SMAX, size=nstarts):
            w, v = eigensystem(hoppings(W, int(s), N, rho))
            fills = chain_fills(w, rho, N)
            row = dict(n=n, s=int(s), S={name: float(interval_entropy(v[:, :k], 0, n))
                                         for name, k in fills.items()},
                       G={name: float(w[k] - w[k - 1]) for name, k in fills.items()}, S_swap={})
            for name, k in fills.items():
                if w[k] - w[k - 1] < PAIR_GAP:
                    V = np.concatenate([v[:, :k - 1], v[:, k:k + 1]], axis=1)
                    row["S_swap"][name] = float(interval_entropy(V, 0, n))
            rows.append(row)
    return rows


def analyse_midpoints(rows, nmin=50):
    ns = sorted(set(r["n"] for r in rows))
    out = {}
    for fl in rows[0]["S"]:
        samp = [np.array([r["S"][fl] for r in rows if r["n"] == n]) for n in ns]
        a50, e50 = boot_slope(ns, samp, nmin)
        a400, e400 = boot_slope(ns, samp, 400)
        out[fl] = dict(mean=[float(v.mean()) for v in samp], a50=a50, e50=e50, a400=a400, e400=e400)
        if "S_swap" in rows[0]:
            cnt = [sum(1 for r in rows if r["n"] == n and fl in r["S_swap"]) for n in ns]
            sw = [np.array([r["S_swap"].get(fl, r["S"][fl]) for r in rows if r["n"] == n]) for n in ns]
            out[fl]["swap"] = dict(count=cnt, mean=[float(v.mean()) for v in sw],
                                   a50=boot_slope(ns, sw, nmin)[0], a400=boot_slope(ns, sw, 400)[0])
    return out


def sturm_count(e, E):
    E = float(E)
    cnt, q = 0, -E
    if q < 0:
        cnt += 1
    for t in e.tolist():
        if q == 0.0:
            q = 1e-300
        q = -E - t * t / q
        if q < 0:
            cnt += 1
    return cnt


NEARBY = {"1/5": (0.2, (2, -3, 0)), "1/3": (1 / 3, (2, -2, -1)), "1/4": (0.25, (1, -1, 0))}


def nearby_gap_counts(W, rho, nstarts, halves, k3):
    """Per filling and half length: number of the midpoint chains (same starts)
    with |round(nu N) - n_g| <= 2, n_g = number of levels below the centre of the
    nearby gap."""
    rng = np.random.default_rng(777)
    starts_of = {n: [int(x) for x in rng.integers(0, SMAX, size=nstarts)] for n in halves}
    out = {}
    for f, (nu, lab) in NEARBY.items():
        Ec = 0.5 * (k3[lab]["lo"] + k3[lab]["hi"])
        row = []
        for n in halves:
            N = 2 * n
            d = [int(round(nu * N)) - sturm_count(hoppings(W, s0, N, rho), Ec) for s0 in starts_of[n]]
            row.append(sum(abs(x) <= 2 for x in d))
        out[f] = row
    return out


def entropies_method_C(word_slice, n, intervals, dps=40):
    """Entropies at rho = 1/2 with the mpmath symmetric eigensolver at dps digits."""
    import mpmath as mp
    mp.mp.dps = dps
    rho = mp.mpf("0.5")
    N = len(word_slice) + 1
    H = mp.zeros(N, N)
    for i, x in enumerate(word_slice):
        t = rho ** int(WEIGHT[x])
        H[i, i + 1] = t
        H[i + 1, i] = t
    E, Q = mp.eigsy(H)
    occ = sorted(range(N), key=lambda k: E[k])[:n]
    out = []
    for a, b in intervals:
        l = b - a
        C = mp.zeros(l, l)
        for i in range(l):
            for j in range(i, l):
                v = mp.fsum(Q[a + i, k] * Q[a + j, k] for k in occ)
                C[i, j] = v
                C[j, i] = v
        S = mp.mpf(0)
        for x in mp.eigsy(C, eigvals_only=True):
            if 0 < x < 1:
                S += -x * mp.log(x) - (1 - x) * mp.log(1 - x)
        out.append(S)
    return out


def close(x, y, tol):
    return abs(float(x) - float(y)) <= tol


def fmt_label(lab):
    return "(%d,%d,%d)" % lab


def stage_F1(W, spec_cache):
    t0 = time.time()
    chains = gap_chains()
    if 0.5 not in spec_cache:
        spec_cache[0.5] = chain_spectra(W, 0.5, chains)
    specs = spec_cache[0.5]
    found = {wmin: grouping_gaps(W, chains, specs, wmin) for wmin in (1e-3, 2e-4)}
    ok = all(len(found[w]) == EXPECTED["gaps_found"][w] and all("label" in g for g in found[w])
             for w in found)
    report(ok, "F1 grouping scan, rho = 1/2, five chains, N0 = %d: %d gaps of width >= 1e-3 and %d of "
               "width >= 2e-4, every one with an integer label (expected %d and %d) [float]"
           % (GAP_N0, len(found[1e-3]), len(found[2e-4]), EXPECTED["gaps_found"][1e-3],
              EXPECTED["gaps_found"][2e-4]))
    gaps = [g for g in found[1e-3] if "label" in g]
    dnu, dlab = fermi_discrepancy(W, 0.5, gaps)
    for g, a, b in zip(gaps, dnu, dlab):
        g["dnu"], g["dlab"] = float(a), float(b)
    top = sorted(gaps, key=lambda g: -g["width"])[:16]
    note("F1 table: label, nu, gap on chain s = 0, width, max |n_F - nu N| (300 starts, N <= 30000)")
    ok = len(top) == 16
    for g, ex in zip(top, EXPECTED["gap_table"]):
        nu = label_value(g["label"])
        note("  %-10s nu=%.5f  [%+.5f, %+.5f]  width %.4f  max dev %.2f"
             % (fmt_label(g["label"]), nu, g["lo"], g["hi"], g["width"], g["dnu"]))
        ok &= (g["label"] == ex[0] and close(nu, ex[1], 6e-6) and close(g["lo"], ex[2], 2e-5)
               and close(g["hi"], ex[3], 2e-5) and close(g["width"], ex[4], 1e-4)
               and close(g["dnu"], ex[5], 0.006))
    report(ok, "F1 the 16 widest gaps at rho = 1/2 have the labels, edges, widths and Fermi-count "
               "deviations of the note's gap table [float]")
    md, ml = float(dnu.max()), int(round(dlab.max()))
    report(close(md, EXPECTED["disc_max"][0], 0.006) and ml == EXPECTED["disc_max"][1],
           "F1 over all %d gaps, 300 starts and every N <= 30000: max |n_F - nu N| = %.2f, max |n_F - "
           "(a #A + b #B + c #C)| = %d (expected %.2f and %d) [float]"
           % (len(gaps), md, ml, EXPECTED["disc_max"][0], EXPECTED["disc_max"][1]))
    note("F1 elapsed %.0f s" % (time.time() - t0))


def stage_F2(W, spec_cache):
    t0 = time.time()
    chains = gap_chains()
    keys = EXPECTED["label_keys"]
    labels2 = gap_labels(2)
    labels3 = gap_labels(3)
    k3 = {}
    ok_all = True
    note("F2 table: rho, chain-0 widths at the labels %s, open labels among %d"
         % (" ".join(fmt_label(k) for k in keys), len(labels2)))
    for rho in FULL_RHOS:
        if rho not in spec_cache:
            spec_cache[rho] = chain_spectra(W, rho, chains)
        specs = spec_cache[rho]
        r1 = label_scan(chains, specs, labels2, intersect=False)
        r2 = label_scan(chains, specs, labels2, intersect=True)
        paired = with_partner(r2)
        widths = [r1[k]["width"] for k in keys]
        flags = [int(k in paired) for k in keys]
        exw, exf, exn = EXPECTED["labels_k2"][rho]
        ok = (len(paired) == exn and flags == list(exf)
              and all(close(a, b, 1e-4) for a, b in zip(widths, exw)))
        ok_all &= ok
        note("  rho=%-4s %s  open %d" % (rho, " ".join(("%.4f" % x) if f else ("(%.1e)" % x)
                                                     for x, f in zip(widths, flags)), len(paired)))
        if rho in (0.5, 0.8):
            r3 = label_scan(chains, specs, labels3, intersect=True)
            k3[rho] = r3
            nopen = sum(r["open"] for r in r3.values())
            exn3, extot, exg = EXPECTED["labels_k3"][rho]
            ok3 = nopen == exn3 and len(r3) == extot
            for lab, (lo, hi, wd) in exg.items():
                g = r3[lab]
                ok3 &= g["open"] and close(g["lo"], lo, 2e-5) and close(g["hi"], hi, 2e-5) \
                    and abs(g["width"] - wd) <= 0.01 * wd + 2e-6
                note("  rho=%s label %-9s nu=%.5f gap >= [%+.5f, %+.5f] width %.3g"
                     % (rho, fmt_label(lab), g["nu"], g["lo"], g["hi"], g["width"]))
            report(ok3, "F2 labels with max(|a|,|b|,|c|) <= 3 at rho = %s: %d of %d seen open (expected "
                        "%d); the nearby gaps (2,-3,0), (2,-2,-1), (1,-1,0) are open with the edges "
                        "of the note [float]" % (rho, nopen, len(r3), exn3))
    report(ok_all, "F2 label-directed scan at rho in {%s}: chain-0 widths of the seven key labels, "
                   "their open flags and the open counts among the %d labels with max(|a|,|b|,|c|) "
                   "<= 2 agree with the note's table [float]"
           % (", ".join(str(r) for r in FULL_RHOS), len(labels2)))
    g95 = grouping_gaps(W, chains, spec_cache[0.95], 1e-3)
    labs95 = {g.get("label") for g in g95}
    dimer95 = (0, 1, 1) in labs95 or (1, 0, 0) in labs95
    report(len(g95) == EXPECTED["grouping_095"] and not dimer95,
           "F2 the grouping scan of stage F1 applied at rho = 0.95 finds %d gaps of width >= 1e-3 "
           "(expected %d) and none of them has the dimer label (0,1,1) or (1,0,0) [float]"
           % (len(g95), EXPECTED["grouping_095"]))
    note("F2 elapsed %.0f s" % (time.time() - t0))
    return k3


def check_interval_stats(key, st):
    ex = EXPECTED["intervals"][key]
    n, EF, a32, e32, a300, e300, p, at, noise, amax, ratio, fgap = ex
    ok = (st["n"] == n and close(st["EF"], EF, 1e-4) and close(st["a32"], a32, 2e-3)
          and close(st["e32"], e32, 2e-3) and close(st["a300"], a300, 2e-3)
          and close(st["e300"], e300, 2e-3) and all(close(x, y, 0.015) for x, y in zip(st["p"], p))
          and all(close(x, y, 2e-3) for x, y in zip(st["at"], at)) and close(st["noise"], noise, 2e-3)
          and close(st["amax"], amax, 2e-3) and close(st["ratio"], ratio, 2e-3))
    if fgap < 1e-9:
        ok &= st["fermi_gap"] < 1e-9
    else:
        ok &= abs(st["fermi_gap"] - fgap) <= 0.01 * fgap
    return ok


def stage_F3(W, runs=((0.5, 0), (0.5, 20011), (0.8, 0)), N=10608):
    t0 = time.time()
    allst = {}
    for rho, s in runs:
        t1 = time.time()
        st = analyse_intervals(interval_run(W, rho, s, N))
        ok = True
        note("F3 chain rho=%s s=%d N=%d: filling, n, E_F, slope l>=32, slope l>=300, per cut, power p "
             "16/50/84, Fermi gap" % (rho, s, N))
        for fill, v in st.items():
            ok &= check_interval_stats((rho, s, fill), v)
            allst[(rho, s, fill)] = v
            note("  %-11s n=%5d E_F=%+.6f  %.3f +- %.3f  %.3f +- %.3f  %.3f  %s  gap %.2e"
                 % (fill, v["n"], v["EF"], v["a32"], v["e32"], v["a300"], v["e300"], v["a32"] / 2,
                    "/".join("%.2f" % x for x in v["p"]), v["fermi_gap"]))
            if "swap" in v:
                sw = v["swap"]
                note("  %-11s other member of the Fermi pair occupied: slope l>=32 %.3f +- %.3f, "
                     "l>=300 %.3f +- %.3f; largest change of one entropy %.3f, of a mean %.3f"
                     % ("", sw["a32"], sw["e32"], sw["a300"], sw["e300"], sw["dmax"], sw["dmean"]))
                ex = EXPECTED["swap"].get((rho, s, fill))
                ok &= (ex is not None and all(close(sw[k], x, 2e-3) for k, x in
                                              zip(("a32", "e32", "a300", "e300", "dmax", "dmean"), ex)))
        report(ok, "F3 interval entropies, rho = %s, s = %d, N = %d: slopes, bootstrap errors, power "
                   "percentiles, periodogram, maxima and the swapped-pair slopes agree with the note "
                   "(%.0f s) [float]" % (rho, s, N, time.time() - t1))
    if (0.5, 0, "1/2") in allst and (0.5, 20011, "1/2") in allst:
        note("F3 rho = 1/2, per-cut coefficient averaged over the chains s = 0 and 20011: %s"
             % ", ".join("%s %.3f" % (f, (allst[(0.5, 0, f)]["a32"] + allst[(0.5, 20011, f)]["a32"]) / 4)
                         for f in ("1/2", "1/3", "1/4", "1/5")))
        both = [f for f in ("1/2", "1/3", "1/4", "1/5")
                if "swap" in allst[(0.5, 0, f)] and "swap" in allst[(0.5, 20011, f)]]
        if both:
            note("F3 the same with the other member of the Fermi pair occupied: %s" % ", ".join(
                "%s %.3f" % (f, (allst[(0.5, 0, f)]["swap"]["a32"] + allst[(0.5, 20011, f)]["swap"]["a32"]) / 4)
                for f in both))
    ins = [v for (rho, s, f), v in allst.items() if not f.startswith("gap")]
    gaps = [v for (rho, s, f), v in allst.items() if f.startswith("gap")]
    if ins:
        report(min(v["a32"] / v["e32"] for v in ins) >= 8 and all(abs(v["a32"]) <= 0.02 for v in gaps),
               "F3 every in-spectrum slope (l >= 32) exceeds 8 bootstrap errors (smallest ratio %.1f); "
               "every gap-control slope has |a| <= 0.02 [float]"
               % min(v["a32"] / v["e32"] for v in ins))
        ok = all(max(v["at"]) < v["noise"] for v in allst.values())
        report(ok, "F3 the residual amplitudes at the periods log(beta), log(beta^2), log(beta^4) are below "
                   "the noise reference in all %d cases [float]" % len(allst))
        report(max(v["ratio"] for v in ins) <= 0.86,
               "F3 the maximum over sampled positions grows like log l: slopes %.3f to %.3f, "
               "max S/log l = %.3f for l >= 32 [float]"
               % (min(v["amax"] for v in ins), max(v["amax"] for v in ins), max(v["ratio"] for v in ins)))
    note("F3 elapsed %.0f s" % (time.time() - t0))
    return allst


def stage_F4(W, k3, rhos=(0.5, 0.8)):
    t0 = time.time()
    for rho in rhos:
        t1 = time.time()
        halves = EXPECTED["mid_halves"][rho]
        ns = EXPECTED["mid_starts"][rho]
        st = analyse_midpoints(midpoint_run(W, rho, ns, halves))
        ok = True
        note("F4 midpoints rho=%s (%d starts per half length n = %s): mean S, slope n>=50, slope n>=400"
             % (rho, ns, ",".join(str(n) for n in halves)))
        for fill, v in st.items():
            mean, a50, e50, a400, e400 = EXPECTED["midpoints"][(rho, fill)]
            ok &= (all(close(x, y, 0.006) for x, y in zip(v["mean"], mean)) and close(v["a50"], a50, 2e-3)
                   and close(v["e50"], e50, 2e-3) and close(v["a400"], a400, 2e-3)
                   and close(v["e400"], e400, 2e-3))
            note("  %-11s %s  %.3f +- %.3f  %.3f +- %.3f" % (fill, " ".join("%.2f" % x for x in v["mean"]),
                                                          v["a50"], v["e50"], v["a400"], v["e400"]))
        okp = True
        for fill, v in st.items():
            sw = v["swap"]
            ex = EXPECTED["mid_swap"].get((rho, fill))
            if ex is None:
                okp &= not any(sw["count"])
                continue
            note("  %-11s chains with Fermi gap < %.0e per half length: %s; with the other member "
                 "occupied: mean S %s, slope n>=50 %.3f, n>=400 %.3f"
                 % (fill, PAIR_GAP, " ".join(str(c) for c in sw["count"]),
                    " ".join("%.2f" % x for x in sw["mean"]), sw["a50"], sw["a400"]))
            okp &= (tuple(sw["count"]) == ex[0] and all(close(x, y, 0.006) for x, y in zip(sw["mean"], ex[1]))
                    and close(sw["a50"], ex[2], 2e-3) and close(sw["a400"], ex[3], 2e-3))
        report(ok, "F4 start-averaged midpoint entropies at rho = %s agree with the note (%.0f s) [float]"
               % (rho, time.time() - t1))
        report(okp, "F4 rho = %s: the chains with a Fermi gap below %.0e and their midpoint entropies with "
                    "the other member of the pair occupied agree with the note [float]" % (rho, PAIR_GAP))
        cnt = nearby_gap_counts(W, rho, ns, halves, k3[rho])
        ok = all(tuple(cnt[f]) == EXPECTED["nearby"][(rho, f)] for f in cnt)
        for f, row in cnt.items():
            note("  nearby gap %-9s for %s: chains with |d| <= 2 per half length: %s"
                 % (fmt_label(NEARBY[f][1]), f, " ".join(str(c) for c in row)))
        report(ok, "F4 nearby-gap counts at rho = %s agree with the note [float]" % rho)
    note("F4 elapsed %.0f s" % (time.time() - t0))


def stage_F5(W):
    t0 = time.time()
    rho, N, s = 0.5, 2000, 20011
    e = hoppings(W, s, N, rho)
    w, V = eigensystem(e)
    ints = [(0, N // 2), (700, 700 + 233), (950, 950 + 81), (400, 1400), (1000, 1013)]
    diffs = []
    for name, n in (("1/3", round(N / 3)), ("1/5", round(N / 5)), ("1/2", N // 2)):
        SA = [interval_entropy(V[:, :n], a, b) for a, b in ints]
        fg = []
        SB, its, err = entropies_method_B(e, n, ints, gap_out=fg)
        diffs.append(max(abs(x - y) for x, y in zip(SA, SB)))
        note("F5 %s (n=%d): max |A - B| = %.1e, Fermi gap %.1e, Newton iterations %d (limit 100), "
             "idempotency error %.1e" % (name, n, diffs[-1], fg[0], its, err))
    report(max(diffs) < 1e-9,
           "F5 rho = 1/2, s = 20011, N = 2000, fillings 1/3, 1/5, 1/2, five intervals: eigenvector route "
           "and Sturm / Newton-sign / singular-value route agree to %.1e (note: below 4e-11) [float]"
           % max(diffs))
    try:
        import mpmath  # noqa: F401
    except ImportError:
        report(False, "F5 mpmath is required for the 40-digit comparison")
        return
    N, s, n = 120, 47777, 40
    e = hoppings(W, s, N, rho)
    w, V = eigensystem(e)
    ints = [(0, 60), (30, 54), (50, 63)]
    SA = [interval_entropy(V[:, :n], a, b) for a, b in ints]
    SC = entropies_method_C(W[s:s + N - 1], n, ints)
    d = max(abs(x - float(y)) for x, y in zip(SA, SC))
    report(d < 1e-11, "F5 rho = 1/2, s = 47777, N = 120, n = 40, three intervals: double precision and "
                      "40-digit mpmath agree to %.1e (note: 1.7e-13) [float]" % d)
    note("F5 elapsed %.0f s" % (time.time() - t0))


def run_full():
    t0 = time.time()
    W = run_default()
    print("Full-scale stages (the numerical tables of the note)", flush=True)
    cache = {}
    stage_F1(W, cache)
    k3 = stage_F2(W, cache)
    cache.clear()
    stage_F3(W)
    stage_F4(W, k3)
    stage_F5(W)
    note("total elapsed %.0f s" % (time.time() - t0))


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--full", action="store_true",
                   help="recompute the numerical tables of the note at the original scale")
    args = p.parse_args(argv)
    if args.full:
        run_full()
    else:
        run_default()
    print("checks: %d ok, %d failed" % (_COUNT["ok"], _COUNT["fail"]))
    if _COUNT["fail"] == 0:
        print("RESULT: as stated")
        return 0
    print("RESULT: FAILED")
    return 1


if __name__ == "__main__":
    sys.exit(main())
