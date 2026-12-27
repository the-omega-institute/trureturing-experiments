"""Replay of the well-conditioned benchmark rows of gram-quadrature-benchmark.md.

A_N is the exact scaled Nyman-Beurling Gram matrix (Vasyunin's closed form),
A_N^(T) its truncation to |t| <= T, computed with 26 Gauss nodes per panel, and
Q the quadrature with 8 nodes per panel of width 1/8.  The program recomputes
d_N^2, the tail norm, the least eigenvalue of Q, the excess of the exact
quadrature solve and the squared certificate, and compares them with the
values printed in the book.
"""

import sys
from math import gcd, log, pi, sqrt

import numpy as np
from flint import acb, arb, ctx

checks = 0


def check(name, ok):
    global checks
    if not ok:
        print("FAIL", name)
        sys.exit(1)
    checks += 1


EULER = 0.57721566490153286061
C = log(2 * pi) - EULER


def V(a, b):
    return sum((a * k % b) / np.tan(pi * k / b) for k in range(1, b)) / b


def exact_gram(N):
    A = np.empty((N, N))
    for a in range(1, N + 1):
        for b in range(a, N + 1):
            g = gcd(a, b)
            p, q = a // g, b // g
            v = (C * (p + q) + (p - q) * log(q / p) - pi * (V(p, q) + V(q, p))) / (2 * sqrt(p * q))
            A[a - 1, b - 1] = A[b - 1, a - 1] = v
    return A


def weights(T, nodes):
    """Nodes t >= 0 and weights including the reflection t -> -t."""
    v, g = np.polynomial.legendre.leggauss(nodes)
    H = 1 / 8
    t = (H * (np.arange(8 * T)[:, None] + (1 + v[None, :]) / 2)).ravel()
    ctx.prec = 64
    z = np.array([float(abs(acb(arb(1) / 2, arb(x)).zeta())) ** 2 for x in t])
    w = (H * np.tile(g, 8 * T)) * z / (2 * pi * (0.25 + t * t))
    return t, w


def quadrature(N, t, w):
    y = np.outer(t, np.log(np.arange(1, N + 1)))
    c, s = np.cos(y), np.sin(y)
    return (c * w[:, None]).T @ c + (s * w[:, None]).T @ s


def close(x, y, digits):
    return abs(x - y) <= 0.5 * 10 ** (np.floor(np.log10(abs(y))) - digits + 1) * 1.0001


# (N, T, tail norm, lambda_min(Q), squared excess, norm excess, certificate)
ROWS = [
    (16, 50, 0.08888, 3.405e-2, 5.130e-4, 1.904e-3, 0.3458),
    (32, 100, 0.07073, 1.710e-2, 1.553e-4, 6.533e-4, 0.4612),
    (64, 200, 0.04753, 9.661e-3, 4.100e-5, 1.920e-4, 0.4023),
    (128, 400, 0.03400, 4.814e-3, 1.511e-5, 7.682e-5, 0.4077),
]
D_ROUNDED = {16: 0.017894, 32: 0.014052, 64: 0.011376, 128: 0.009659}

for N, T, tail, lam, sq, nrm, cert in ROWS:
    A = exact_gram(N)
    b = np.array([(log(a) + 1 - EULER) / sqrt(a) for a in range(1, N + 1)])
    xs = np.linalg.solve(A, b)
    d2 = 1 - b @ xs
    check(f"d_{N}^2", round(d2, 6) == D_ROUNDED[N])
    tq, wq = weights(T, 8)
    Q = quadrature(N, tq, wq)
    tr, wr = weights(T, 26)
    AT = quadrature(N, tr, wr)
    check(f"quadrature error at N={N}, T={T}", np.linalg.norm(AT - Q, 2) < 1e-12)
    E = np.linalg.norm(A - AT, 2)
    lq = np.linalg.eigvalsh(Q)[0]
    x = np.linalg.solve(Q, b)
    excess = (x - xs) @ A @ (x - xs)
    nexcess = sqrt(d2 + excess) - sqrt(d2)
    lA = np.linalg.eigvalsh(A)[0]
    certificate = np.linalg.norm(A - Q, 2) ** 2 * (x @ x) / lA
    print(f"N={N} T={T}: d2={d2:.6f} tail={E:.5f} lmin(Q)={lq:.4e} excess={excess:.4e} "
          f"norm excess={nexcess:.4e} certificate={certificate:.6f}")
    check(f"tail norm N={N}", close(E, tail, 4))
    check(f"lambda_min N={N}", close(lq, lam, 4))
    check(f"squared excess N={N}", close(excess, sq, 4))
    check(f"norm excess N={N}", close(nexcess, nrm, 4))
    check(f"certificate N={N}", cert - 1e-4 <= certificate <= cert)
# The row N = 16, T = 25 below the Nyquist scale.
A = exact_gram(16)
b = np.array([(log(a) + 1 - EULER) / sqrt(a) for a in range(1, 17)])
xs = np.linalg.solve(A, b)
d2 = 1 - b @ xs
tq, wq = weights(25, 8)
Q = quadrature(16, tq, wq)
tr, wr = weights(25, 26)
AT = quadrature(16, tr, wr)
x = np.linalg.solve(Q, b)
excess = (x - xs) @ A @ (x - xs)
certificate = np.linalg.norm(A - Q, 2) ** 2 * (x @ x) / np.linalg.eigvalsh(A)[0]
print(f"N=16 T=25: tail={np.linalg.norm(A - AT, 2):.5f} lmin(Q)={np.linalg.eigvalsh(Q)[0]:.4e} "
      f"excess={excess:.4e} norm excess={sqrt(d2 + excess) - sqrt(d2):.4e} certificate={certificate:.6f}")
check("tail norm N=16, T=25", close(np.linalg.norm(A - AT, 2), 0.15009, 5))
check("lambda_min N=16, T=25", close(np.linalg.eigvalsh(Q)[0], 1.400e-5, 4))
check("squared excess N=16, T=25", close(excess, 8.167e-1, 4))
check("norm excess N=16, T=25", close(sqrt(d2 + excess) - sqrt(d2), 7.798e-1, 4))
check("certificate N=16, T=25", 7.530 <= certificate <= 7.531)

# Far above the Nyquist scale at N = 128: relative spectral error in the
# original coordinates G = D^(-1/2) A D^(-1/2), least eigenvalue, excesses and certificate.
N = 128
A = exact_gram(N)
b = np.array([(log(a) + 1 - EULER) / sqrt(a) for a in range(1, N + 1)])
xs = np.linalg.solve(A, b)
d2 = 1 - b @ xs
s = 1 / np.sqrt(np.arange(1, N + 1))
G = A * np.outer(s, s)
lA = np.linalg.eigvalsh(A)[0]
for T, rel, lam, sq, nrm, cert in [(1600, 0.053419, 0.006411, 7.112e-7, 3.618e-6, 0.04604),
                                   (2000, 0.044300, None, 4.607e-7, None, 0.03275)]:
    tq, wq = weights(T, 8)
    Q = quadrature(N, tq, wq)
    rerr = 100 * np.linalg.norm(G - Q * np.outer(s, s), 2) / np.linalg.norm(G, 2)
    x = np.linalg.solve(Q, b)
    excess = (x - xs) @ A @ (x - xs)
    certificate = np.linalg.norm(A - Q, 2) ** 2 * (x @ x) / lA
    lq = np.linalg.eigvalsh(Q)[0]
    print(f"N=128 T={T}: relative error={rerr:.6f}% lmin(Q)={lq:.6f} excess={excess:.4e} "
          f"norm excess={sqrt(d2 + excess) - sqrt(d2):.4e} certificate={certificate:.6f}")
    check(f"relative error T={T}", round(rerr, 6) == rel)
    check(f"squared excess T={T}", close(excess, sq, 4))
    check(f"certificate T={T}", cert - 1e-5 <= certificate <= cert)
    check(f"positive definite T={T}", lq > 0)
    if lam is not None:
        check(f"lambda_min T={T}", round(lq, 6) == lam)
        check(f"norm excess T={T}", close(sqrt(d2 + excess) - sqrt(d2), nrm, 4))
print(f"PASS {checks} checks")
