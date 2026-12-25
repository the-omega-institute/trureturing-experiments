"""Spectral bounds for the spatial-truncation preconditioner M_N of the Nyman-Beurling Gram matrix.

Objects (a, b = 1..N, {x} the fractional part, u = 1/x):
    G_ab      = int_0^inf {u/a}{u/b} u^-2 du                     Nyman-Beurling Gram matrix
    (M_N)_ab  = int_0^N   {u/a}{u/b} u^-2 du                     spatial truncation
    M_N^+     = M_N + u u^T,  u_a = (floor(N/a) - N(N+1) ln(1+1/N)/a) / sqrt(N(N+1))
    Lambda_N  = lambda_max(M_N^-1 G)
    m(x)      = sum_{n <= x} mu(n)/n                             (written with a check accent in the note)

(a) Theorem A: identities of the zero-slope Mobius vector, in exact integer and rational arithmetic,
    for every N <= 200 and for every m in [N, 2N) at N = 256, ..., 4096; Lemma 1 (|m(x)| <= 1) for
    x <= 100000 in floating point.
(b) Spectra for N = 64, 128, 256, 512 by the main route (G from the Vasyunin closed form, M_N-orthonormal
    head coordinates W, symmetric eigensolver), compared with the table of the note; N = 512 again by a
    second route: G from the trigamma integral G_pq = (1/(pq)) int_0^1 {qt}{pt} psi_1(t) dt evaluated
    in closed form through digamma and log-gamma values (no cotangent sums), dense M_N, and the generalized
    eigensolver scipy.linalg.eigh(G, M) (no head coordinates).  At N = 256 and 512 also the largest
    eigenvalue of the pencil restricted to span{k e_k - (k-1) e_(k-1) : N/2 < k <= N}.
(c) Theorem A lower bound <= Lambda_N <= Theorem U upper bound at the same N, the trace bound, the
    per-column bounds of the proof of Theorem U, and the arithmetic of its ledger: the sum of the ledger
    rows of the note against the constants of Theorem U, which are defined once (U_COEF) and also used
    for the bound at each N.
(d) Lemmas 3 and 4 of Theorem U on boundary and random instances (piecewise integrals in closed form,
    evaluated in floating point, plus a bound for the remainder beyond the last breakpoint).
(e) Theorem S: Lemma S3 for y <= 19; Lemmas S1, S2 and the assembled bound on the constructed instance
    y = 7, N = 200000; Lemma S1 with two periods k' = 2k, whose large values overlap; Lemma S2 with k just
    above N/3 and X up to N^2/9, with the full tail c^T (G - M_N) c from the matrices of (b) at N = 256 and
    512; Lemmas S1, S2 on random instances (piecewise integrals in closed form, floating point).

Every check prints one line.  Floating-point checks print the two numbers compared and the tolerance;
checks in integer or rational arithmetic say "exact".  Lines marked [info] state a case in which there is
nothing to compare (a lower bound that is not positive, or no pair of windows); they are not counted as
checks.  Nothing is read or written.

Run from the repository root:
    python3 -B experiments/quantum-geometry/replay/nb-truncation-preconditioner-bounds-certificate.py
Optional: --rows N [N ...] runs only (b) main route and (c) for the listed N (N = 3072 and 4096 together
take a few minutes on one core).
The last line is `RESULT: as stated` and the exit status is 0 when every check passes.
"""
import os

for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
             "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "1"

import math
import sys
import time
from fractions import Fraction

import mpmath as mp
import numpy as np
from scipy import sparse
from scipy.linalg import eigh
from scipy.special import digamma, gammaln

T0 = time.time()
CHECKS = []
INFOS = []
mp.mp.dps = 40
EULER = float(mp.euler)
CNB = float(mp.log(2 * mp.pi) - mp.euler)            # G_11 = ln(2 pi) - gamma
ZETA2 = float(mp.zeta(2))
ZETA3 = float(mp.zeta(3))

# Table of the note:
# N: (lambda_min(G, M_N), Lambda_N, lambda_max(G, M_N^+), tr/(N ln N), RQ Mobius vector, RQ adjacent difference)
TABLE = {
    64: (1.000969598, 6.511390681, 6.506344530, 0.4285, 1.053292, 3.968049),
    128: (1.000429766, 8.158922717, 8.156884202, 0.4693, 1.046760, 4.631462),
    256: (1.000151780, 10.892851730, 10.890039091, 0.5023, 1.042013, 5.307201),
    512: (1.000045261, 13.212444070, 13.196676362, 0.5281, 1.035618, 5.990340),
    1024: (1.000012700, 16.733535092, 16.730645347, 0.5493, 1.033689, 6.677820),
    2048: (1.000003554, 21.181705692, 21.179933106, 0.5672, 1.040310, 7.367799),
    3072: (1.000001699, 23.928024787, 23.923858168, 0.5762, 1.035125, 7.772115),
    4096: (1.000001013, 26.468334257, 26.468150427, 0.5820, 1.039192, 8.059194),
}
# lambda_max of the pencil restricted to span{v_k = k e_k - (k-1) e_(k-1) : N/2 < k <= N} (Section 5 of the note)
ADJ = {256: 9.273939506, 512: 11.448598781, 1024: 14.099169426, 2048: 18.592118054}


def report(ok, text):
    CHECKS.append(bool(ok))
    print(("  [ok] " if ok else "  [FAIL] ") + text)
    sys.stdout.flush()


def info(text):
    INFOS.append(text)
    print("  [info] " + text)
    sys.stdout.flush()


def lower_bound(name, bound, value, tol):
    """bound <= value; a bound that is not positive has nothing to check and is reported as [info]"""
    if bound > 0:
        leq(name, bound, value, tol)
    else:
        info(f"{name}: the bound {bound:.10g} is not positive, nothing to check (value {value:.10g})")


def close(name, got, want, tol):
    d = abs(got - want)
    report(d <= tol, f"{name}: {got:.12g} vs {want:.12g}, |diff| {d:.1e} <= {tol:.0e}")


def leq(name, lo, hi, tol):
    report(lo <= hi + tol, f"{name}: {lo:.10g} <= {hi:.10g}" + (f" (tolerance {tol:.0e})" if tol else " (no tolerance)"))


def small(name, value, tol):
    report(value <= tol, f"{name}: {value:.2e} <= {tol:.0e}")


# ---------------------------------------------------------------------------------------------- arithmetic
def mobius(n):
    mu = np.ones(n + 1, dtype=np.int64)
    mu[0] = 0
    is_p = np.ones(n + 1, dtype=bool)
    is_p[:2] = False
    for p in range(2, n + 1):
        if is_p[p]:
            is_p[2 * p::p] = False
            mu[p::p] *= -1
            mu[p * p::p * p] = 0
    return mu


def primes_upto(y):
    return [p for p in range(2, y + 1) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


def floor_sums(mu, N, ms):
    """S(m) = sum_{a<N} mu(a) floor(m/a) for the integers ms, in int64 (chunked)."""
    a = np.arange(1, N, dtype=np.int64)
    mua = mu[1:N]
    out = np.empty(len(ms), dtype=np.int64)
    step = max(1, 2_000_000 // max(1, N))
    for i in range(0, len(ms), step):
        mm = np.asarray(ms[i:i + step], dtype=np.int64)
        out[i:i + step] = (mm[:, None] // a[None, :]) @ mua
    return out


# ---------------------------------------------------------------------------------------------- matrices
def gram_vasyunin(N):
    """G_ab = [C(a+b) + (a-b) ln(b/a) - pi d (V(p,q) + V(q,p))] / (2ab), d = gcd(a,b), p = a/d, q = b/d,
    V(p,q) = sum_{k<q} {kp/q} cot(pi k/q), C = ln(2 pi) - gamma; G_{dp,dq} = G_pq / d."""
    V = np.zeros((N + 1, N + 1))
    for q in range(2, N + 1):
        k = np.arange(1, q, dtype=np.int64)
        cot = 1.0 / np.tan(np.pi * k / q)
        ps = np.arange(1, q, dtype=np.int64)
        ps = ps[np.gcd(ps, q) == 1]
        step = max(1, 4_000_000 // q)
        for i in range(0, len(ps), step):
            pp = ps[i:i + step]
            V[pp, q] = ((np.outer(pp, k) % q).astype(np.float64) @ cot) / q
    G = np.zeros((N, N))
    for q in range(1, N + 1):
        if q == 1:
            ps = np.array([1], dtype=np.int64)
            Vs = np.zeros(1)
        else:
            ps = np.arange(1, q, dtype=np.int64)
            ps = ps[np.gcd(ps, q) == 1]
            Vs = V[ps, q] + V[q % ps, ps]                # V(q,p) = V(q mod p, p), V(0,1) = 0
        p = ps.astype(np.float64)
        Gpq = (CNB * (p + q) + (p - q) * np.log(q / p) - np.pi * Vs) / (2.0 * p * q)
        for d in range(1, N // q + 1):
            G[d * ps - 1, d * q - 1] = Gpq / d
    iu = np.triu_indices(N, 1)
    G[(iu[1], iu[0])] = G[iu]
    return G


def gram_trigamma(N, K2):
    """G_pq = I(p,q)/(pq) for coprime p <= q with I = int_0^1 {qt}{pt} psi_1(t) dt, expanded with
    {x} = x - floor(x) and Abel summation against psi = (log Gamma)':
      I = pq K2 - p S(q) - q S(p) + (p-1)(q-1) psi(1) - sum_{l<q} floor(pl/q) psi(l/q) - sum_{k<p} floor(qk/p) psi(k/p),
      K2 = int_0^1 t^2 psi_1(t) dt,  S(q) = sum_{l<q} int_{l/q}^1 t psi_1(t) dt = (q-1) Phi(1) - sum_{l<q} Phi(l/q),
      Phi(t) = t psi(t) - log Gamma(t), Phi(1) = -gamma."""
    PSI = [None, None]
    S = np.zeros(N + 1)
    for q in range(2, N + 1):
        t = np.arange(1, q, dtype=np.float64) / q
        ps = digamma(t)
        PSI.append(ps)
        S[q] = (q - 1) * (-EULER) - float(np.sum(t * ps - gammaln(t)))
    A = np.zeros((N + 1, N + 1))
    B = np.zeros((N + 1, N + 1))
    for q in range(2, N + 1):
        ps = np.arange(1, q, dtype=np.int64)
        ps = ps[np.gcd(ps, q) == 1]
        ell = np.arange(1, q, dtype=np.int64)
        A[ps, q] = (np.outer(ps, ell) // q).astype(np.float64) @ PSI[q]
    for p in range(2, N + 1):
        qs = np.arange(p + 1, N + 1, dtype=np.int64)
        qs = qs[np.gcd(qs, p) == 1]
        if len(qs):
            k = np.arange(1, p, dtype=np.int64)
            B[p, qs] = (np.outer(qs, k) // p).astype(np.float64) @ PSI[p]
    G = np.zeros((N, N))
    for q in range(1, N + 1):
        for p in ([1] if q == 1 else [p for p in range(1, q) if math.gcd(p, q) == 1]):
            if q == 1:
                I = K2
            else:
                I = p * q * K2 - p * S[q] - q * S[p] + (p - 1) * (q - 1) * (-EULER) - A[p, q] - B[p, q]
            g = I / (p * q)
            for d in range(1, N // q + 1):
                G[d * p - 1, d * q - 1] = g / d
                G[d * q - 1, d * p - 1] = g / d
    return G


def m_trunc(N):
    """M_N by unit intervals: on (m, m+1) both floor(u/a) and floor(u/b) are constant."""
    a = np.arange(1, N + 1, dtype=np.float64)
    m = np.arange(1, N, dtype=np.float64)
    F = np.floor(m[:, None] / a[None, :])
    s = np.log1p(1.0 / m) @ F
    M = N / np.outer(a, a) - s[None, :] / a[:, None] - s[:, None] / a[None, :]
    return M + F.T @ ((1.0 / (m * (m + 1.0)))[:, None] * F)


def m_dense_loop(N):
    """Same matrix, accumulated interval by interval (second code path)."""
    a = np.arange(1, N + 1, dtype=np.float64)
    inv = 1.0 / a
    M = N * np.outer(inv, inv)
    for m in range(1, N):
        f = np.floor(m / a[:m])
        ell = math.log1p(1.0 / m)
        M[:, :m] -= ell * np.outer(inv, f)
        M[:m, :] -= ell * np.outer(f, inv)
        M[:m, :m] += np.outer(f, f) / (m * (m + 1.0))
    return M


def v_plus(N):
    a = np.arange(1, N + 1, dtype=np.float64)
    return (np.floor(N / a) - N * (N + 1.0) * math.log1p(1.0 / N) / a) / math.sqrt(N * (N + 1.0))


def delta_N(N):
    m = np.arange(1, N, dtype=np.float64)
    return 1.0 + float(np.sum(1.0 - m * (m + 1.0) * np.log1p(1.0 / m) ** 2))


def head_coordinates(N, mu):
    """W with W^T M_N W = I by the head identity.  Column 0: alpha = Delta_N^-1/2, S_m = alpha kappa_m.
    Column m >= 1: alpha = 0, S_m = sqrt(m(m+1)), other S_j = 0.  c is recovered from (J, alpha) by
    c_a = sum_{d|a} mu(a/d) J_d (a < N) and c_N = N (alpha - sum_{a<N} c_a/a)."""
    m = np.arange(1, N, dtype=np.float64)
    kap = m * (m + 1.0) * np.log1p(1.0 / m)
    Z = np.zeros((N, N))
    Z[0, 0] = 1.0 / math.sqrt(delta_N(N))
    Z[np.arange(1, N), np.arange(1, N)] = np.sqrt(m * (m + 1.0))
    S = Z[1:, :] + kap[:, None] * Z[0:1, :]
    J = S.copy()
    J[1:, :] -= S[:-1, :]
    rows, cols, vals = [], [], []
    for d in range(1, N):
        for k in range(1, (N - 1) // d + 1):
            if mu[k]:
                rows.append(d * k - 1)
                cols.append(d - 1)
                vals.append(float(mu[k]))
    C = sparse.csr_matrix((vals, (rows, cols)), shape=(N - 1, N - 1)) @ J
    W = np.zeros((N, N))
    W[:N - 1, :] = C
    W[N - 1, :] = N * (Z[0, :] - (1.0 / np.arange(1, N, dtype=np.float64)) @ C)
    return W


# ---------------------------------------------------------------------------------------------- Theorem A
def theorem_A_values(N, mu, Mert):
    """Exact Theorem A bounds for M_N and M_N^+, and E_N = N m(N) - 1."""
    mN = sum((Fraction(int(mu[n]), n) for n in range(1, N + 1) if mu[n]), Fraction(0))
    beta = int(Mert[N]) - N * mN + 1
    s = sum((Fraction((int(Mert[m]) - beta) ** 2, m * (m + 1)) for m in range(N, 2 * N)), Fraction(0))
    s_plus = sum(((int(Mert[m]) - beta) ** 2 for m in range(N + 1, 2 * N)), Fraction(0))
    return 1 + Fraction(N, N - 1) * s, 1 + s_plus / (8 * N * N), N * mN - 1


# ---------------------------------------------------------------------------------------------- Theorem U
U_COEF = (24, 118, 350)                                  # Theorem U: Lambda_N <= 1 + 24 N L^2 + 118 N L + 350 N
U_TEXT = "{}N(lnN)^2+{}N lnN+{}N".format(*U_COEF)


def theorem_U(N):
    """right side of Theorem U (N a number or an array)"""
    L = np.log(N)
    return 1.0 + U_COEF[0] * N * L * L + U_COEF[1] * N * L + U_COEF[2] * N


def ledger_rows(N):
    """the rows of the ledger in Section 3.4 of the note, each summed over its columns (N a number or an array)"""
    L = np.log(N)
    return (12 * (5 + 2 * L) * N * L                    # E-terms, 1 <= m <= N-2
            + 24 * ZETA3 * (10 + 2 * L) * N             # U-terms, m <= sqrt(N): 24(10+2L)N/m^3 summed over m
            + 3 * (10 + 2 * L) * (1 + L / 2)            # U-terms, m > sqrt(N)
            + 3 * N                                     # {u/N}-terms
            + 10 * N                                    # w_0
            + (10 + 2 * L))                             # w_(N-1)


def column_bounds(N, mcum):
    """Per-column bounds of the proof of Theorem U: b_0 = 10N, b_{N-1} = 10 + 2 ln(N-1) and, for 1 <= m <= N-2,
    b_m = 3 m(m+1) (xi_m^2 + upsilon_m^2 + rho_m^2) with xi_m = sum_{e in E_m} (Lemma 3 bound)^1/2,
    upsilon_m = sum_{e in U_m} (Lemma 4 bound)^1/2 and rho_m = N |m_{N/(m+1)}| / (m(m+1)) * N^-1/2
    (the variables x, y, z below)."""
    b = np.zeros(N)
    b[0] = 10.0 * N
    b[N - 1] = 10.0 + 2.0 * math.log(N - 1)
    for m in range(1, N - 1):
        e_hi = (N - 1) // (m + 1)
        e = np.arange(1, e_hi + 1, dtype=np.float64)
        X = m * (m + 1.0) * e
        x = float(np.sum(np.sqrt((5.0 + 2.0 * np.maximum(0.0, np.log(X / N))) / X)))
        e = np.arange(e_hi + 1, (N - 1) // m + 1, dtype=np.float64)
        A = m * e
        r = N - A
        y = float(np.sum(np.sqrt(r / (N * A) * (10.0 + 2.0 * np.maximum(0.0, np.log(A / r))))))
        z = N * abs(mcum[e_hi]) / (m * (m + 1.0)) / math.sqrt(N)
        b[m] = 3.0 * m * (m + 1.0) * (x * x + y * y + z * z)
    return b


# ---------------------------------------------------------------------------------------------- spectra
def main_route(N, mu):
    G = gram_vasyunin(N)
    M = m_trunc(N)
    W = head_coordinates(N, mu)
    out = dict(head_err=float(np.abs(W.T @ M @ W - np.eye(N)).max()), G=G, M=M,
               w0_l1=float(np.abs(W[:, 0]).sum()))
    Tt = W.T @ ((G - M) @ W)
    Tt = 0.5 * (Tt + Tt.T)
    out["col"] = np.diag(Tt).copy()                      # T(w_i) = int_N^inf g_{w_i}^2 u^-2 du
    Gt = Tt + np.eye(N)
    ev = np.linalg.eigvalsh(Gt)
    vt = W.T @ v_plus(N)                                 # M_N^+ is I + vt vt^T in head coordinates
    nu2 = float(vt @ vt)
    vh = vt / math.sqrt(nu2)
    beta = 1.0 - 1.0 / math.sqrt(1.0 + nu2)              # (I + vt vt^T)^-1/2 = I - beta vh vh^T
    Gv = Gt @ vh
    Gp = Gt - beta * (np.outer(Gv, vh) + np.outer(vh, Gv)) + beta * beta * float(vh @ Gv) * np.outer(vh, vh)
    evp = np.linalg.eigvalsh(0.5 * (Gp + Gp.T))
    out.update(lmin=float(ev[0]), lmax=float(ev[-1]), lmin_p=float(evp[0]), lmax_p=float(evp[-1]),
               trace=float(np.trace(Tt)))
    return out


def test_vectors(N, mu, G, M):
    a = np.arange(1, N + 1, dtype=np.float64)
    cmo = mu[1:N + 1].astype(np.float64)
    cmo[N - 1] = -N * float(np.sum(mu[1:N] / a[:N - 1]))   # zero-slope Mobius vector
    cad = np.zeros(N)
    cad[N - 1], cad[N - 2] = N, -(N - 1.0)                 # adjacent difference N e_N - (N-1) e_{N-1}
    head = float(cmo @ M @ cmo)
    head_p = head + float(v_plus(N) @ cmo) ** 2
    g = float(cmo @ G @ cmo)
    return dict(head=head, head_p=head_p, rq_mo=g / head, rq_mo_p=g / head_p,
                rq_ad=float(cad @ G @ cad) / float(cad @ M @ cad))


def adjacent_sector(N, G, M):
    V = np.zeros((N, N - N // 2))
    for j, k in enumerate(range(N // 2 + 1, N + 1)):
        V[k - 1, j], V[k - 2, j] = k, -(k - 1.0)
    return float(eigh(V.T @ G @ V, V.T @ M @ V, eigvals_only=True)[-1])


def part_b_c(N, mu, Mert, mcum, second_route=False):
    t = time.time()
    r = main_route(N, mu)
    tv = test_vectors(N, mu, r["G"], r["M"])
    L = math.log(N)
    print(f" N = {N}: main route {time.time() - t:.1f} s")
    small(f"N={N} head identity, max |W^T M_N W - I|", r["head_err"], 1e-9)
    if N in TABLE:
        row = TABLE[N]
        close(f"N={N} lambda_min(G,M_N) vs table", r["lmin"], row[0], 1e-6)
        close(f"N={N} Lambda_N vs table", r["lmax"], row[1], 1e-6)
        close(f"N={N} lambda_max(G,M_N^+) vs table", r["lmax_p"], row[2], 1e-6)
        close(f"N={N} tr(M_N^-1(G-M_N))/(N ln N) vs table", r["trace"] / (N * L), row[3], 1e-4)
        close(f"N={N} Rayleigh quotient of the Mobius vector vs table", tv["rq_mo"], row[4], 1e-6)
        close(f"N={N} Rayleigh quotient of N e_N-(N-1)e_(N-1) vs table", tv["rq_ad"], row[5], 1e-6)
    if N in ADJ:
        lam = adjacent_sector(N, r["G"], r["M"])
        close(f"N={N} lambda_max on span(v_k: N/2<k<=N), {lam / r['lmax']:.1%} of Lambda_N, vs the note", lam,
              ADJ[N], 1e-6)
    report(r["lmin_p"] - 1.0 > 1e-9 and r["lmin"] >= r["lmin_p"] - 1e-12,
           f"N={N} lambda_min(G,M_N) = {r['lmin']:.12f} >= lambda_min(G,M_N^+) = {r['lmin_p']:.12f} > 1 "
           f"(margin {r['lmin_p'] - 1:.2e} > 1e-9)")
    # (c) Theorem A
    A1, Ap, E = theorem_A_values(N, mu, Mert)
    report(abs(E) <= N - 1, f"N={N} |E_N| = |N m(N) - 1| = {float(abs(E)):.6f} <= N-1 (exact)")
    close(f"N={N} Mobius vector: c^T M_N c vs 1-1/N", tv["head"], 1 - 1 / N, 1e-9)
    close(f"N={N} Mobius vector: c^T M_N^+ c vs 1-1/N+E_N^2/(N(N+1))", tv["head_p"],
          float(1 - Fraction(1, N) + E * E / (N * (N + 1))), 1e-9)
    report(float(A1) <= tv["rq_mo"] + 1e-9 and tv["rq_mo"] <= r["lmax"] + 1e-9,
           f"N={N} Theorem A (M_N): bound {float(A1):.10f} <= Rayleigh quotient {tv['rq_mo']:.10f} "
           f"<= Lambda_N {r['lmax']:.10f} (tolerance 1e-9)")
    report(float(Ap) <= tv["rq_mo_p"] + 1e-9 and tv["rq_mo_p"] <= r["lmax_p"] + 1e-9,
           f"N={N} Theorem A (M_N^+): bound {float(Ap):.10f} <= Rayleigh quotient {tv['rq_mo_p']:.10f} "
           f"<= lambda_max(G,M_N^+) {r['lmax_p']:.10f} (tolerance 1e-9)")
    # (c) Theorem U
    U = float(theorem_U(N))
    report(r["lmax"] <= 1 + r["trace"] + 1e-9 and 1 + r["trace"] <= U,
           f"N={N} Theorem U: Lambda_N {r['lmax']:.6f} <= 1 + tr {1 + r['trace']:.4f} "
           f"<= 1+{U_TEXT} = {U:.6e} (tolerance 1e-9)")
    b = column_bounds(N, mcum)
    col = r["col"]
    leq(f"N={N} Theorem U, w_0: sum_a |c_a| <= 1 + 1.5N", r["w0_l1"], 1 + 1.5 * N, 0.0)
    leq(f"N={N} Theorem U, w_0: T(w_0) <= 10N", col[0], b[0], 1e-9)
    leq(f"N={N} Theorem U, w_(N-1): T(w_(N-1)) <= 10+2ln(N-1)", col[N - 1], b[N - 1], 1e-9)
    ratio = col[1:N - 1] / b[1:N - 1]
    k = int(np.argmax(ratio))
    leq(f"N={N} Theorem U, 1<=m<=N-2: max_m T(w_m)/b_m (at m={k + 1}: {col[k + 1]:.4e} vs {b[k + 1]:.4e})",
        float(ratio[k]), 1.0, 1e-9)
    leq(f"N={N} Theorem U: sum of the per-column bounds <= {U_TEXT}", float(b.sum()), U - 1, 0.0)
    if second_route:
        t = time.time()
        K2 = 1 + mp.quad(lambda s: s ** 2 * mp.psi(1, 1 + s), [0, 1])
        close("K2 = int_0^1 t^2 psi_1(t) dt vs ln(2 pi) - gamma (mpmath, 40 digits)", float(K2), CNB, 1e-15)
        report(abs(K2 - (mp.log(2 * mp.pi) - mp.euler)) < mp.mpf(10) ** -30,
               f"K2 - (ln(2 pi) - gamma) = {mp.nstr(K2 - (mp.log(2 * mp.pi) - mp.euler), 3)}, |.| < 1e-30")
        Gt = gram_trigamma(N, float(K2))
        dG = float(np.abs(Gt - r["G"]).max())
        small(f"N={N} second route: max |G_trigamma - G_Vasyunin| over all entries", dG, 1e-12)
        M2 = m_dense_loop(N)
        small(f"N={N} second route: max |M_N (interval loop) - M_N (main)|", float(np.abs(M2 - r["M"]).max()),
              1e-11)
        ev = eigh(Gt, M2, eigvals_only=True)
        vp = v_plus(N)
        evp = eigh(Gt, M2 + np.outer(vp, vp), eigvals_only=True)
        close(f"N={N} second route lambda_min(G,M_N) vs main route", float(ev[0]), r["lmin"], 1e-8)
        close(f"N={N} second route Lambda_N vs main route", float(ev[-1]), r["lmax"], 1e-8)
        close(f"N={N} second route lambda_min(G,M_N^+) vs main route", float(evp[0]), r["lmin_p"], 1e-8)
        close(f"N={N} second route lambda_max(G,M_N^+) vs main route", float(evp[-1]), r["lmax_p"], 1e-8)
        close(f"N={N} kappa_2(G,M_N^+) = lambda_max/lambda_min vs the book's 13.20", float(evp[-1] / evp[0]),
              13.20, 5e-3)
        print(f" N = {N}: second route {time.time() - t:.1f} s")
    return r["G"], r["M"]


# ---------------------------------------------------------------------------------------------- Lemmas 3, 4
def lemma3_instance(N, m, e):
    """||D||^2 = int_N^inf D^2 u^-2, D = {u/P} - {u/Q} = u/X - (floor(u/P) - floor(u/Q)), P = me, Q = (m+1)e < N."""
    P, Q = m * e, (m + 1) * e
    X = m * Q
    T = 40 * max(X, N)
    b = np.unique(np.concatenate([np.array([N, T], dtype=np.int64),
                                  np.arange(-(-N // P), T // P + 1, dtype=np.int64) * P,
                                  np.arange(-(-N // Q), T // Q + 1, dtype=np.int64) * Q]))
    b = b[(b >= N) & (b <= T)]
    li = b[:-1]
    lo, hi = li.astype(np.float64), b[1:].astype(np.float64)
    gam = (li // P - li // Q).astype(np.float64)
    d = hi - lo
    val = d / X ** 2 - 2.0 * gam / X * np.log1p(d / lo) + gam * gam * d / (lo * hi)
    upper = float(val.sum()) + 1.0 / T                    # |D| < 1 beyond T
    bound = (5.0 + 2.0 * max(0.0, math.log(X / N))) / X
    leq(f"Lemma 3 N={N} m={m} e={e} (X={X}): closed-form pieces on [N,{T}] + 1/T, ratio {upper / bound:.3f}", upper, bound, 0.0)


def lemma4_instance(N, A):
    """||B_A||^2, B_A = {u/A} - (N/A){u/N} = (N floor(u/N) - A floor(u/A))/A, N/2 <= A < N, r = N - A."""
    r = N - A
    T = 40 * N * max(1, A // r)
    b = np.unique(np.concatenate([np.array([N, T], dtype=np.int64),
                                  np.arange(-(-N // A), T // A + 1, dtype=np.int64) * A,
                                  np.arange(1, T // N + 1, dtype=np.int64) * N]))
    b = b[(b >= N) & (b <= T)]
    li = b[:-1]
    lo, hi = li.astype(np.float64), b[1:].astype(np.float64)
    B = (N * (li // N) - A * (li // A)).astype(np.float64) / A
    upper = float(np.sum(B * B * (hi - lo) / (lo * hi))) + 4.0 / T   # |B| < 2 beyond T
    bound = r / (N * A) * (10.0 + 2.0 * max(0.0, math.log(A / r)))
    leq(f"Lemma 4 N={N} A={A} (r={r}): closed-form pieces on [N,{T}] + 4/T, ratio {upper / bound:.3f}", upper, bound, 0.0)


# ---------------------------------------------------------------------------------------------- Theorem S
R_NUM, R_DEN = 29, 10                                    # R = 2.9
R = R_NUM / R_DEN
C_R = 1 + 2 * R / (math.sqrt(R) - 1)


def window(m):
    """the i with R^i <= m < R^(i+1), in integer arithmetic"""
    i = 0
    while R_NUM ** (i + 1) <= m * R_DEN ** (i + 1):
        i += 1
    return i


def divisors_of_primorial(y):
    P = primes_upto(y)
    D = [1]
    for p in P:
        D = D + [d * p for d in D]
    return P, sorted(D)


def lemma_S3(y):
    P, D = divisors_of_primorial(y)
    Da = np.array(D, dtype=np.int64)
    K = np.gcd.outer(Da, Da) / np.maximum.outer(Da, Da)
    avg = float(K.sum()) / len(D)
    Z = float(np.prod([1 + p ** -0.5 for p in P]))
    Vy = sum(p ** -0.5 * math.log(p) ** 2 for p in P)
    jensen = Z * math.exp(-0.5 * math.sqrt(Vy))
    leq(f"Lemma S3(a) y={y} (|D|={len(D)}): Z exp(-sqrt(V)/2) <= average of K", jensen, avg, 1e-12)
    win = np.array([window(int(m)) for m in D])
    ids = sorted(set(win.tolist()))
    q = {(i, j): float(K[np.ix_(win == i, win == j)].sum()) for i in ids for j in ids}
    worst, pair = 0.0, None
    for i in ids:
        for j in ids:
            if i < j:
                rhs = R ** (1 - (j - i) / 2) * math.sqrt(q[i, i] * q[j, j])
                if q[i, j] / rhs > worst:
                    worst, pair = q[i, j] / rhs, (i, j)
    best = max(ids, key=lambda i: q[i, i] / int((win == i).sum()))
    if pair is None:
        info(f"Lemma S3(b) y={y}: all of D = {D} lies in one window, so (b) has no pair of windows and its last "
             f"inequality reduces to C_R >= 1; nothing to compare")
        return best
    report(worst <= 1 + 1e-12, f"Lemma S3(b) y={y}: max over window pairs (i,j) of q_ij/(R^(1-|i-j|/2) "
                               f"sqrt(q_ii q_jj)) = {worst:.4f} at {pair} <= 1 (tolerance 1e-12)")
    tb = int((win == best).sum())
    leq(f"Lemma S3(b) y={y}: average/C_R <= q_ii/t_i of the best window i={best} (t={tb})", avg / C_R,
        q[best, best] / tb, 1e-12)
    return best


def s_parts(N, ks, om, X):
    """head int_0^N g^2 u^-2 and tail int_N^X g^2 u^-2 for c = sum_k omega_k v_k, v_k = k e_k - (k-1) e_(k-1),
    integrated piece by piece in closed form (g is piecewise constant between multiples of k and k-1)"""
    u = np.arange(1, N, dtype=np.int64)
    S = np.zeros(N - 1)
    for k, wk in zip(ks, om):
        S += wk * (k * (u // k) - (k - 1) * (u // (k - 1)))
    head = float(np.sum(S ** 2 / (u.astype(np.float64) * (u + 1))))
    bps = [np.array([N, X], dtype=np.int64)]
    for k in ks:
        for a in (k, k - 1):
            bps.append(np.arange(-(-N // a), X // a + 1, dtype=np.int64) * a)
    b = np.unique(np.concatenate(bps))
    b = b[(b >= N) & (b <= X)]
    left = b[:-1]
    du = (b[1:] - left) / (left.astype(np.float64) * b[1:])     # int of u^-2 over each piece
    g = np.zeros(len(left))
    for k, wk in zip(ks, om):
        g += wk * ((k - 1) * (left // (k - 1)) - k * (left // k))
    return head, float(np.sum(g * g * du))


S1_COEF = (4.5, 24)                                      # Lemma S1: head <= (4.5(1+3/N) + 24t/N) ||omega||^2


def s1_factor(N, t):
    return S1_COEF[0] * (1 + 3 / N) + S1_COEF[1] * t / N


def s1_bound(N, om):
    return s1_factor(N, len(om)) * sum(wk * wk for wk in om)


def s2_bound(N, ks, om, X):
    s = 0.0
    for k, wk in zip(ks, om):
        for k2, wk2 in zip(ks, om):
            gg = math.gcd(k, k2)
            s += wk * wk2 * gg / max(k, k2) * max(0.0, math.log(X / (4 * (k * k2 // gg))))
    return (1 - 3 / N) ** 2 * s - 18 * X * sum(om) ** 2 / N ** 2


def s_constructed(y, N, best):
    P, D = divisors_of_primorial(y)
    L1 = math.prod(P)
    Mw = Fraction(R_NUM ** best, R_DEN ** best)          # R^i
    Tp = [m for m in D if Mw <= m < Mw * R_NUM / R_DEN]
    Lc = math.floor(N * Mw / L1) * L1
    ks = [Lc // m for m in Tp]
    t = len(ks)
    X = N * N // (9 * t)
    report(L1 * L1 <= N < (L1 * primes_upto(4 * y)[len(P)]) ** 2 and all(Lc % m == 0 for m in Tp),
           f"constructed instance y={y} N={N}: P_y={L1} is the largest primorial <= sqrt(N), window i={best}, "
           f"t={t}, Pi={Lc}, k_m = Pi/m integers (exact)")
    report(all(N / 3 + 1 <= k <= N for k in ks), f"constructed instance: k_m in [N/3+1, N]: "
                                                 f"{min(ks)}..{max(ks)} (exact)")
    report(all(Fraction(math.gcd(k, k2), max(k, k2)) == Fraction(math.gcd(m, m2), max(m, m2))
               for k, m in zip(ks, Tp) for k2, m2 in zip(ks, Tp)),
           "constructed instance: gcd(k_m,k_m')/max(k_m,k_m') = gcd(m,m')/max(m,m') for all pairs (exact)")
    ones = [1.0] * t
    head, tail = s_parts(N, ks, ones, X)
    leq(f"constructed instance: Lemma S1, head", head, s1_bound(N, ones), 1e-9)
    leq(f"constructed instance: Lemma S2, bound <= tail on [N, X={X}] (closed-form pieces)", s2_bound(N, ks, ones, X), tail,
        1e-9)
    Q = sum(math.gcd(m, m2) / max(m, m2) for m in Tp for m2 in Tp) / t
    lb = ((1 - 3 / N) ** 2 * math.log(N / (36 * t * float(Mw))) * Q - 2) / s1_factor(N, t)
    leq(f"constructed instance: assembled bound [(1-3/N)^2 ln(N/(36 t R^i)) qbar - 2]/"
        f"({S1_COEF[0]}(1+3/N)+{S1_COEF[1]}t/N) <= tail/head (qbar={Q:.4f})", lb, tail / head, 1e-9)


def s_vector(N, ks, om):
    c = np.zeros(N)
    for k, wk in zip(ks, om):
        c[k - 1] += wk * k
        c[k - 2] -= wk * (k - 1)
    return c


def s_edges(mats):
    """Lemma S1 with two periods k' = 2k, where the values k-2 on [2k-2, 2k) and k'-1 on [k'-1, k') add up, so that
    the step (x+y+z)^2 <= 3(x^2+y^2+z^2) of the proof is needed; Lemma S2 with k just above N/3 and X up to N^2/9,
    where the cross term matters.  At N = 256 and 512 the head and the full tail int_N^inf g^2 u^-2 du = c^T(G-M_N)c
    also come from the matrices of (b)."""
    for (N, ks) in ((3000, [1001, 2002]), (512, [172, 344])):
        ones = [1.0] * len(ks)
        head, _ = s_parts(N, ks, ones, N)
        tag = f"edge instance N={N}, k={ks}, omega=1"
        if N in mats:
            M = mats[N][1]
            c = s_vector(N, ks, ones)
            close(f"{tag}: head, closed-form pieces vs c^T M_N c (matrix)", head, float(c @ M @ c), 1e-9)
        leq(f"{tag}: Lemma S1, head", head, s1_bound(N, ones), 1e-9)
    for (N, ks, X) in ((256, [87], 256 * 256 // 9), (512, [172], 512 * 512 // 9), (512, [172, 173], 512 * 512 // 18),
                       (512, [174, 175, 176], 512 * 512 // 27)):
        ones = [1.0] * len(ks)
        G, M = mats[N]
        c = s_vector(N, ks, ones)
        head, tail = s_parts(N, ks, ones, X)
        full = float(c @ (G - M) @ c)
        tag = f"edge instance N={N}, k={ks}, omega=1, X={X}"
        close(f"{tag}: head, closed-form pieces vs c^T M_N c (matrix)", head, float(c @ M @ c), 1e-9)
        lower_bound(f"{tag}: Lemma S2, bound <= tail on [N, X] (closed-form pieces)", s2_bound(N, ks, ones, X), tail,
                    1e-9)
        leq(f"{tag}: tail on [N, X] <= full tail c^T(G-M_N)c (matrices)", tail, full, 1e-9)


def s_random(rng, trials):
    for trial in range(trials):
        N = int(rng.choice([3000, 20000, 100000]))
        t = int(rng.choice([1, 2, 5, 10, 20]))
        lo = (N + 5) // 3                                # smallest integer >= N/3 + 1
        mode = trial % 3
        if mode == 0:                                    # uniform random k
            ks = sorted(set(int(x) for x in rng.integers(lo, N + 1, size=t)))
        elif mode == 1:                                  # multiples of a common d
            d = int(rng.integers(2, max(3, N // (10 * t))))
            cand = np.arange(-(-lo // d), N // d + 1) * d
            ks = sorted(set(int(x) for x in rng.choice(cand, size=min(t, len(cand)), replace=False)))
        else:                                            # k = L/m with L a multiple of 2520
            m0 = int(rng.integers(1, 6))
            Lc = N * m0 - (N * m0) % 2520
            ks = sorted(set(Lc // m for m in range(m0, 3 * m0) if Lc % m == 0 and lo <= Lc // m <= N)) or [N]
        om = [float(x) for x in rng.uniform(0.0, 1.0, size=len(ks))]
        X = int(N * N / 9 * float(rng.uniform(0.05, 1.0)))
        head, tail = s_parts(N, ks, om, X)
        tag = f"random instance {trial + 1} (N={N}, t={len(ks)}, X={X})"
        leq(f"{tag}: Lemma S1, head", head, s1_bound(N, om), 1e-9)
        lower_bound(f"{tag}: Lemma S2, bound <= tail on [N, X] (closed-form pieces)", s2_bound(N, ks, om, X), tail,
                    1e-9)


# ---------------------------------------------------------------------------------------------- main
def part_a(mu, Mert):
    print("(a) Theorem A: exact identities of the zero-slope Mobius vector; Lemma 1")
    okA = okR = okH = okW = True
    for N in range(2, 201):
        h = sum((Fraction(int(mu[a]), a) for a in range(1, N) if mu[a]), Fraction(0))
        cN = -N * h
        mN = h + Fraction(int(mu[N]), N)
        okA &= (h + cN / N == 0)                                     # alpha = 0
        okR &= (int(Mert[N]) - N * mN + 1 - cN == 1 + int(Mert[N - 1]))   # beta_N - c_N = 1 + M(N-1)
        S = floor_sums(mu, N, list(range(1, 2 * N)))
        okH &= bool(np.all(S[:N - 1] == 1))
        okW &= bool(np.all(S[N - 1:] == 1 + Mert[N - 1] - Mert[N:2 * N]))
    report(okA, "slope alpha = sum_a c_a/a = 0 for every 2 <= N <= 200 (exact)")
    report(okH, "S_m = sum_a c_a floor(m/a) = 1 for 1 <= m < N, every 2 <= N <= 200 (exact)")
    report(okW and okR, "S_m = beta_N - M(m) for N <= m < 2N with beta_N = M(N) - N m(N) + 1, every 2 <= N <= 200 "
                        "(exact: integer part and rational part)")
    for N in (256, 512, 1024, 2048, 4096):
        S = floor_sums(mu, N, list(range(1, 2 * N)))
        ok = bool(np.all(S[:N - 1] == 1)) and bool(np.all(S[N - 1:] == 1 + Mert[N - 1] - Mert[N:2 * N]))
        report(ok, f"N={N}: sum_(a<N) mu(a) floor(m/a) = 1 for m < N and = 1 + M(N-1) - M(m) for every "
                   f"m in [N, 2N) (exact)")
    n = np.arange(1, 100001, dtype=np.float64)
    mx = np.cumsum(mu[1:100001] / n)
    leq("Lemma 1: max_(2<=x<=100000) |m(x)| (m(1) = 1)", float(np.abs(mx[1:]).max()), 1.0, 1e-12)


def ledger_arithmetic():
    Ns = np.arange(3, 1_000_001, dtype=np.float64)
    lhs = ledger_rows(Ns)
    rhs = theorem_U(Ns) - 1.0
    k = int(np.argmin(rhs - lhs))
    report(bool(np.all(lhs <= rhs)),
           f"Theorem U ledger: sum of the six ledger rows <= {U_TEXT} for 3 <= N <= 10^6 "
           f"(smallest slack {float(rhs[k] - lhs[k]):.2f} at N={int(Ns[k])})")


def eps_sum():
    J = 2000
    prev, s = mp.mpf(0), mp.mpf(0)
    for j in range(1, J + 1):
        kap = j * (j + 1) * mp.log1p(mp.mpf(1) / j)
        s += abs(kap - prev - 1)
        prev = kap
    total = float(s) + 1 / (6 * J) + 1 / (12 * J) + 1 / (12 * (J - 1))
    bound = 2 * math.log(2) - 1 + 1 / 6 + (ZETA2 - 1) / 12 + ZETA2 / 12
    report(total <= bound < 0.7438 < 0.75,
           f"Theorem U, w_0: sum_j |kappa_j - kappa_(j-1) - 1| <= {total:.6f} (j <= {J} in mpmath plus tail bound) "
           f"<= (2ln2-1)+1/6+(zeta(2)-1)/12+zeta(2)/12 = {bound:.6f} < 0.75")


def main():
    rows = None
    if "--rows" in sys.argv:
        rows = [int(x) for x in sys.argv[sys.argv.index("--rows") + 1:]]
    nmax = max([4096] + (rows or [])) * 2 + 2
    mu = mobius(max(nmax, 100001))
    Mert = np.cumsum(mu)                                 # Mert[m] = M(m)
    nn = np.arange(1, len(mu), dtype=np.float64)
    mcum = np.concatenate([[0.0], np.cumsum(mu[1:] / nn)])  # mcum[x] = sum_{e<=x} mu(e)/e
    print("Spatial-truncation preconditioner M_N of the Nyman-Beurling Gram matrix: replay")
    if rows:
        print("(b, c) main route and bounds for N =", rows)
        for N in rows:
            part_b_c(N, mu, Mert, mcum)
    else:
        part_a(mu, Mert)
        print("(b, c) spectra (main route; second route at N = 512), Theorem A <= Lambda_N <= Theorem U")
        mats = {}
        for N in (64, 128, 256, 512):
            mats[N] = part_b_c(N, mu, Mert, mcum, second_route=(N == 512))
        ledger_arithmetic()
        eps_sum()
        print("(d) Lemmas 3 and 4 of Theorem U")
        rng = np.random.default_rng(20261223)
        for (N, m, e) in ((992, 31, 1), (1000, 998, 1), (1000, 31, 31)):   # X = N, X close to N^2, e > 1
            lemma3_instance(N, m, e)
        for _ in range(8):
            N = int(rng.integers(20, 3001))
            m = int(rng.integers(1, N - 1))
            e_hi = (N - 1) // (m + 1)
            if e_hi >= 1:
                lemma3_instance(N, m, int(rng.integers(1, e_hi + 1)))
        for (N, A) in ((1000, 999), (1000, 500), (1001, 667)):
            lemma4_instance(N, A)
        for _ in range(8):
            N = int(rng.integers(20, 3001))
            lemma4_instance(N, int(rng.integers((N + 1) // 2, N)))
        print("(e) Theorem S: Lemma S3 (y <= 19), Lemmas S1 and S2")
        best = {}
        for y in (2, 3, 5, 7, 11, 13, 17, 19):
            best[y] = lemma_S3(y)
        s_constructed(7, 200000, best[7])
        s_edges(mats)
        s_random(np.random.default_rng(11), 12)
    n_ok = sum(CHECKS)
    extra = f", {len(INFOS)} [info] line{'' if len(INFOS) == 1 else 's'} not counted" if INFOS else ""
    print(f"{n_ok} of {len(CHECKS)} checks passed{extra}, time {time.time() - T0:.0f} s "
          f"(one BLAS thread; machine load {os.getloadavg()[0]:.1f})")
    if CHECKS and all(CHECKS):
        print("RESULT: as stated")
        return 0
    print("RESULT: MISMATCH")
    return 1


if __name__ == "__main__":
    sys.exit(main())
