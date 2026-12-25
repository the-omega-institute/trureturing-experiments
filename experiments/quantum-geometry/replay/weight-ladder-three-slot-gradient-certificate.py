#!/usr/bin/env python3
"""Exact check: on three slots the squaring lemma's hypothesis fails at rung 2.

Setting (see weight-ladder-subadditivity.md): 0 < c < 1, D multiplies the
off-diagonal entries of a symmetric matrix by c, Q(M) = D(M)^2,
l_k(M) = c^2 Tr M + (1 - c^2) M_kk, p_n = l_k o Q^n.  The squaring lemma gives
convexity of (l_k o Q^3)^(1/8) if the gradient of p_2 is positive semidefinite
at every point of the image Q(PSD).

Checks, all in exact rational arithmetic (standard library only):
  1. X0 below is positive definite and Y = Q(X0) lies in the image of Q.
  2. The gradient Gamma of p_2 (slot k = 0) at Y, computed by a closed formula,
     equals the exact first-order Taylor coefficients of p_2 at Y.
  3. det Gamma < 0, and v^T Gamma v < 0 for the rational v below, so Gamma is
     not positive semidefinite; the piece k = 0 is the active (largest) piece.
  4. At X0 the Hessian of (l_0 o Q^3)^(1/8) is positive semidefinite with kernel
     spanned by X0 (exact pivots), so X0 is not a convexity counterexample.
  5. Changing one coupling by 7 in the sixth decimal place gives Gamma > 0:
     the failure region is thin.
  6. Break test: a corrupted gradient formula is caught by check 2.
  7. Exact sampling of the failure region: random rational points X0 > 0 with
     det Gamma(Q(X0)) < 0; at each, the Hessian test of check 4 is repeated.
     `--samples N` sets the number of failure points (default 100).
"""
import random
import sys
from fractions import Fraction as F

d = 3
c = F(1, 20)
k = 0


def deph(M):
    return [[M[i][j] if i == j else c * M[i][j] for j in range(d)] for i in range(d)]


def mul(P, R):
    return [[sum(P[i][l] * R[l][j] for l in range(d)) for j in range(d)] for i in range(d)]


def add(*Ms):
    return [[sum(M[i][j] for M in Ms) for j in range(d)] for i in range(d)]


def Q(M):
    A = deph(M)
    return mul(A, A)


def ell(M):
    return c * c * sum(M[i][i] for i in range(d)) + (1 - c * c) * M[k][k]


def gamma_formula(Y, corrupt=False):
    """Gradient of l_k(Q^2(.)) at Y: D(Om A + A Om), A = D(Y), Om = K o A^2."""
    A = deph(Y)
    dv = [c * c] * d
    dv[k] = F(1)
    K = [[(2 * dv[i] if not corrupt else 2 * c * c * dv[i]) if i == j
          else c * c * (dv[i] + dv[j]) for j in range(d)] for i in range(d)]
    A2 = mul(A, A)
    Om = [[K[i][j] * A2[i][j] for j in range(d)] for i in range(d)]
    S = mul(Om, A)
    return deph([[S[i][j] + S[j][i] for j in range(d)] for i in range(d)])


def basis():
    out = []
    for i in range(d):
        for j in range(i, d):
            E = [[F(0)] * d for _ in range(d)]
            E[i][j] = E[j][i] = F(1)
            out.append(((i, j), E))
    return out


def taylor(X, H, n, order):
    """Coefficients of t^0..t^order of l_k(Q^n(X + tH)) (order <= 2)."""
    M = [X, H, [[F(0)] * d for _ in range(d)]]
    for _ in range(n):
        A = [deph(m) for m in M]
        M = [mul(A[0], A[0]),
             add(mul(A[0], A[1]), mul(A[1], A[0])),
             add(mul(A[0], A[2]), mul(A[1], A[1]), mul(A[2], A[0]))]
    return [ell(M[r]) for r in range(order + 1)]


def gamma_taylor(Y):
    G = [[F(0)] * d for _ in range(d)]
    for (i, j), E in basis():
        g = taylor(Y, E, 2, 1)[1]          # = Tr(Gamma E)
        if i == j:
            G[i][i] = g
        else:
            G[i][j] = G[j][i] = g / 2
    return G


def det3(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


def pivots(M):
    """Pivots of Gaussian elimination without row exchanges; all > 0 iff M > 0."""
    n = len(M)
    A = [row[:] for row in M]
    piv = []
    for i in range(n):
        if A[i][i] == 0:
            return piv + [F(0)]
        piv.append(A[i][i])
        for r in range(i + 1, n):
            f = A[r][i] / A[i][i]
            for s in range(i, n):
                A[r][s] -= f * A[i][s]
    return piv


def hessian_psd(X0):
    """Exact test: Hessian of (l_k o Q^3)^(1/8) at X0 is PSD with kernel span X0."""
    B = basis()
    t = [taylor(X0, E, 3, 2) for _, E in B]
    p0, g, q2 = t[0][0], [tt[1] for tt in t], [tt[2] for tt in t]
    n6 = len(B)
    Hq = [[F(0)] * n6 for _ in range(n6)]
    for a in range(n6):
        Hq[a][a] = q2[a]
        for b in range(a + 1, n6):
            Hq[a][b] = Hq[b][a] = (taylor(X0, add(B[a][1], B[b][1]), 3, 2)[2] - q2[a] - q2[b]) / 2
    # K = 8 p Hess p - 7 g g^T is a positive multiple of Hess (p^(1/8)); Hess p = 2 Hq
    K = [[16 * p0 * Hq[a][b] - 7 * g[a] * g[b] for b in range(n6)] for a in range(n6)]
    xv = [X0[i][j] for (i, j), _ in B]
    assert all(sum(K[a][b] * xv[b] for b in range(n6)) == 0 for a in range(n6))
    return all(p > 0 for p in pivots([row[1:] for row in K[1:]]))


def family(cv, G13, G33, x, y, G22, h):
    global c
    c = cv
    G = [[F(1), x, G13], [x, G22, y], [G13, y, G33]]
    M0 = [[G[i][j] if i == j else G[i][j] / c for j in range(d)] for i in range(d)]
    s = [F(1), h, F(1)]
    return [[M0[i][j] * s[i] * s[j] for j in range(d)] for i in range(d)]


def sample(nwant, seed=1):
    """Random rational points of the failure region; returns (tried, found, convex, cmin, cmax)."""
    global c
    rng = random.Random(seed)
    tried = found = convex = 0
    cs = []
    kappas = [sg * m * F(1, 10**j) for j in range(0, 9) for m in (1, 2, 3, 5, 7) for sg in (1, -1)]
    while found < nwant:
        tried += 1
        cv = F(rng.randint(10, 110), 1000)
        sig = cv / rng.choice([5, 10, 20, 50, 100, 300])
        G33 = sig * sig
        G13 = (1 - F(1, rng.choice([20, 50, 100, 1000, 10000]))) * cv * sig
        x0, y = -G13, F(1)
        Bt = [[cv, G13], [G13, cv * G33]]
        dB = Bt[0][0] * Bt[1][1] - Bt[0][1] ** 2
        quad = (x0 * x0 * Bt[1][1] - 2 * x0 * y * Bt[0][1] + y * y * Bt[0][0]) / dB
        G22 = (quad / cv) * (2 + F(rng.randint(1, 100), 10))
        h = F(1, 10 ** rng.randint(8, 11))
        for kap in kappas:
            X0 = family(cv, G13, G33, x0 + kap * G33, y, G22, h)
            if not all(p > 0 for p in pivots(X0)):
                continue
            if det3(gamma_formula(Q(X0))) < 0:
                found += 1
                cs.append(cv)
                convex += hessian_psd(X0)
                break
    c = F(1, 20)
    return tried, found, convex, min(cs), max(cs)


def witness(x):
    """X0 = S M0 S, M0 = D^{-1}(G), S = diag(1, 1e-9, 1)."""
    G = [[F(1), x, F(99, 400000)],
         [x, F(2 * 10**9), F(1)],
         [F(99, 400000), F(1), F(1, 40000)]]
    M0 = [[G[i][j] if i == j else G[i][j] / c for j in range(d)] for i in range(d)]
    s = [F(1), F(1, 10**9), F(1)]
    return [[M0[i][j] * s[i] * s[j] for j in range(d)] for i in range(d)]


def main():
    x = F(-247502, 10**9)
    X0 = witness(x)
    expect = [[F(1), F(-123751, 25 * 10**15), F(99, 20000)],
              [F(-123751, 25 * 10**15), F(1, 500000000), F(1, 50000000)],
              [F(99, 20000), F(1, 50000000), F(1, 40000)]]
    assert X0 == expect
    # 1
    assert all(p > 0 for p in pivots(X0)), "X0 not positive definite"
    Y = Q(X0)
    print("1. X0 > 0 (exact pivots); Y = Q(X0) is in the image of Q")
    # 2
    G = gamma_formula(Y)
    assert G == gamma_taylor(Y), "closed formula disagrees with Taylor coefficients"
    print("2. closed-form gradient of p_2 at Y equals the exact Taylor gradient")
    # 3
    dG = det3(G)
    assert dG < 0
    v = [F(4813, 10**24), F(1), F(-3729, 5 * 10**17)]
    q = sum(v[i] * G[i][j] * v[j] for i in range(d) for j in range(d))
    assert q < 0
    Y3 = Q(Q(Y))                      # = Q^3(X0)
    pieces = [c * c * sum(Y3[i][i] for i in range(d)) + (1 - c * c) * Y3[j][j] for j in range(d)]
    assert pieces[0] > pieces[1] and pieces[0] > pieces[2]
    print(f"3. det Gamma = {float(dG):.4e} < 0, v^T Gamma v = {float(q):.4e} < 0; "
          "piece k=0 is the largest at Q^3(X0)")
    # 4
    assert hessian_psd(X0)
    print("4. Hessian of (l_0 o Q^3)^(1/8) at X0: K X0 = 0 and the other 5 pivots > 0 "
          "(positive semidefinite, kernel = span X0)")
    # 5
    X1 = witness(F(-247495, 10**9))
    G1 = gamma_formula(Q(X1))
    assert all(p > 0 for p in pivots(X1)) and all(p > 0 for p in pivots(G1))
    print("5. coupling -0.000247495 instead of -0.000247502: Gamma > 0 (exact pivots)")
    # 6
    Gbad = gamma_formula(Y, corrupt=True)
    caught = Gbad != gamma_taylor(Y)
    assert caught
    print("6. break test: corrupted K diagonal is detected by the Taylor cross-check")
    # 7
    nwant = int(sys.argv[sys.argv.index("--samples") + 1]) if "--samples" in sys.argv else 100
    tried, found, convex, cmin, cmax = sample(nwant)
    assert found == nwant and convex == found
    print(f"7. sampling: {tried} random parameter sets, {found} exact failure points "
          f"(c from {cmin} to {cmax}); Hessian of the N_3 piece PSD at all {convex}")
    print("all checks passed")


if __name__ == "__main__":
    main()
