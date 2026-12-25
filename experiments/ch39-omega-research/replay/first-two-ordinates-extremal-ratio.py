"""Extremal ratio of a locator window for the first two ordinates (numerical evidence, Appendix C.14.5).

Let (L, U) be the open box around the ordinate gamma_j (j = 1 or 2), q(u) = (u^2 - L^2)(U^2 - u^2), and let F be
a real entire function of exponential type B/2.  The window H = q F^2 has half bandwidth B, and S(H) > 0 holds
exactly when
    lambda(F) = q(gamma_j) F(gamma_j)^2 / sum_{k != j} |q(gamma_k)| F(gamma_k)^2  >  1,
the sum running over the positive ordinates.  This program maximises lambda over the finite-dimensional space
    F(u) = sinc(c u)^p * sum_{|k| <= J} a_k sinc(s u - k pi),      s + p c = B/2,  p = 3,  c = 1/8000,
separately for even (a_k = a_-k) and odd (a_k = -a_-k) coefficients, with the sum over k cut at the first N
ordinates.  The maximum equals q(gamma_j) v^T G^(-1) v, where G is the Gram matrix of the basis functions for the
weights |q(gamma_k)| and v holds their values at gamma_j.  Since
    sinc(x - i pi) sinc(x - j pi) = (-1)^(i+j) sin(x)^2 / ((x - i pi)(x - j pi)),
partial fractions reduce G to the sums Y_i = sum_k w_k / (x_k - i pi) and D_i = sum_k w_k / (x_k - i pi)^2 with
x_k = s gamma_k and w_k = |q(gamma_k)| sinc(c gamma_k)^(2p) sin(x_k)^2.

This is numerical evidence, not a certificate.  The finite-dimensional space gives a lower estimate of the
supremum over all F, cutting the sum at N ordinates gives an upper estimate, and the ordinates enter as 25-digit
midpoints of Arb enclosures.  The printed radii cover only the rounding of the linear algebra, which is done in
3000-bit ball arithmetic because G is extremely ill-conditioned.

Run with Python and python-flint 0.9.0:
    python first-two-ordinates-extremal-ratio.py [box] [J] [N] [B ...]
Defaults: box 2, J = 400, N = 25000, B = 1867/1000 and 467/250.  Finding the ordinates takes a few minutes and
each value of B about five minutes on one core."""
import sys
import time

from flint import acb, arb, arb_mat, ctx, fmpq

BOXES = {1: ("14.134725139", "14.134725145"), 2: ("21.022039636", "21.022039642")}
P, C = 3, fmpq(1, 8000)


def rational(text):
    num, den = (text.split("/") + ["1"])[:2]
    return fmpq(int(num), int(den))


def ordinates(count):
    ctx.prec = 80
    digits = []
    for start in range(1, count + 1, 500):
        for zero in acb.zeta_zeros(start, min(500, count - start + 1)):
            digits.append(zero.imag.mid().str(25, radius=False))
    return digits


def extremal_ratio(B, box, J, zeros):
    L, U = arb(BOXES[box][0]), arb(BOXES[box][1])
    own = box - 1
    c = arb(C)
    s = arb(B) / 2 - P * c
    assert s > 0
    q = lambda u: (u * u - L * L) * (U * U - u * u)
    pi = arb.pi()
    idx = list(range(-J, J + 1))
    Y = {i: arb(0) for i in idx}
    D = {i: arb(0) for i in idx}
    for k, g in enumerate(zeros):
        if k == own:
            continue
        x = s * g
        w = abs(q(g)) * (c * g).sinc() ** (2 * P) * x.sin() ** 2
        for i in idx:
            r = 1 / (x - i * pi)
            Y[i] += w * r
            D[i] += w * r * r
    gram = lambda i, j: D[i] if i == j else (1 - 2 * ((i + j) % 2)) * (Y[i] - Y[j]) / ((i - j) * pi)
    g = zeros[own]
    value = {i: (c * g).sinc() ** P * (s * g - i * pi).sinc() for i in idx}
    out = []
    for sign, first in ((1, 0), (-1, 1)):                 # even, odd
        ks = list(range(first, J + 1))
        comb = lambda k: [(0, 1)] if k == 0 else [(k, 1), (-k, sign)]
        n = len(ks)
        M, v = arb_mat(n, n), arb_mat(n, 1)
        for a, ka in enumerate(ks):
            v[a, 0] = sum((cf * value[i] for i, cf in comb(ka)), arb(0))
            for b, kb in enumerate(ks):
                M[a, b] = sum((ca * cb * gram(i, j) for i, ca in comb(ka) for j, cb in comb(kb)), arb(0))
        y = M.solve(v)
        out.append(q(g) * sum((v[i, 0] * y[i, 0] for i in range(n)), arb(0)))
    return out


def main(argv):
    box = int(argv[0]) if len(argv) > 0 else 2
    J = int(argv[1]) if len(argv) > 1 else 400
    N = int(argv[2]) if len(argv) > 2 else 25000
    bands = [rational(x) for x in argv[3:]] or [fmpq(1867, 1000), fmpq(467, 250)]
    t0 = time.time()
    digits = ordinates(N)
    print("first %d ordinates found, the last is %s  [%.0f s]" % (N, digits[-1][:14], time.time() - t0), flush=True)
    ctx.prec = 3000
    zeros = [arb(d) for d in digits]
    for B in bands:
        t0 = time.time()
        even, odd = extremal_ratio(B, box, J, zeros)
        print("box %d  B = %s  J = %d  N = %d  even %s  odd %s  [%.0f s]"
              % (box, B, J, N, even.str(8), odd.str(8), time.time() - t0), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
