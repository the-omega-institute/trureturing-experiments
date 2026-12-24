#!/usr/bin/env python3
"""
Floating-point design for the Fourier-side localisation windows of the first two positive ordinates of the Riemann
zeta function (Appendix C.14 of OMEGA UNIFICATION).  This is not a certificate: the moments ell_j are Gauss-Legendre
sums without a truncation bound, the linear solve is approximate, and the ordinate gamma_j enters as a decimal value.

Basis.  For the box (L, U) around gamma_j, m, K and B (tau = B/2), take g_n = (1 - x^2)^m C_n^(m+1/2)(x) with
n = 2k + parity, k < K, G_n(v) = int_{-1}^{1} g_n(x) e^{ivx} dx and F_n = G_n (even n) or G_n/i (odd n), real on the
real line.  The design matrix S_mn = S(q F_m F_n), q(u) = (u^2 - L^2)(U^2 - u^2), is computed from the prime side of
the explicit formula in the Fourier-side form used by the certificate program,
    tau^5 S = sum_j P_j ell_j,
    ell_j = 2 tau int_0^2 (2-z)^j cosh(tau z/2) dz - int_0^2 Q_j(z) h(tau z) dz + 2^j C0 - sum_n Lambda(n) n^{-1/2} (2 - log n/tau)^j,
with P = g1 * g2 written in y = 2 - z (for odd g the two sign changes, F = G/i and g2(r - 1) = -g2(1 - r), cancel).
With v_n = F_n(tau gamma_j), using G_n(v) = 2^(m+1) m! (n+2m)!/(n! (2m)!) i^n j_{n+m}(v)/v^m,
    lambda* = q(gamma_j) v^T (q(gamma_j) v v^T - S)^{-1} v
is the largest value of q(gamma_j) F(gamma_j)^2 / (q(gamma_j) F(gamma_j)^2 - S(q F^2)) over the K-dimensional space.
If no other ordinate lies in the box, lambda* > 1 exactly when the space contains a window q F^2 with S(q F^2) > 0.
The maximiser a = (q v v^T - S)^{-1} v, scaled to largest absolute value 1, is written with --coef FILE as 50-digit
decimals, three per line, in the format of the data section of the certificate program.

Run:  python3 -B first-two-ordinates-fourier-locator-design.py --preset second --B 747/400 --K 300 [--coef FILE]
Options: --m (default 2), --prec bits (default 2000), --parity even|odd (default even).
The last line starts with FLOAT REFERENCE.
"""
import sys, time, math, argparse
from flint import arb, acb, ctx, fmpq, fmpq_poly, arb_mat

BOXES = {'second': ('21.022039636', '21.022039642'), 'first': ('14.134725139', '14.134725145')}
GAMMA = {'second': '21.02203963877155499262847959', 'first': '14.13472514173469379045725198'}


def rat(s):
    s = s.strip()
    if '/' in s:
        a, b = s.split('/')
        return fmpq(int(a), int(b))
    w, _, f = s.partition('.')
    return fmpq(int(w + f), 10 ** len(f))


def gegen(n, lam):
    x = fmpq_poly([0, 1])
    c0 = fmpq_poly([1])
    if n == 0:
        return c0
    c1 = fmpq_poly([0, 2 * lam])
    for k in range(2, n + 1):
        c0, c1 = c1, (2 * x * (k + lam - 1) * c1 - (k + 2 * lam - 2) * c0) * fmpq(1, k)
    return c1


def prime_powers(two_tau):
    out = []
    for n in range(2, 60):
        p = min(d for d in range(2, n + 1) if n % d == 0)
        k = n
        while k % p == 0:
            k //= p
        if k != 1:
            continue
        ln = arb(n).log()
        if ln < two_tau:
            out.append((n, p))
        elif ln > two_tau:
            break
        else:
            raise ValueError('log n = B undecided')
    return out


def gl_nodes(N):
    xs, ws = [], []
    for k in range((N + 1) // 2):
        x, w = arb.legendre_p_root(N, k, weight=True)
        xs.append(x); ws.append(w)
    X, W = [], []
    for k in range(N // 2):
        X += [xs[k], -xs[k]]; W += [ws[k], ws[k]]
    if N % 2:
        X.append(arb(0)); W.append(ws[N // 2])
    return X, W


def moments(tau, D, NGL):
    """ell_j, j = 0..D (Gauss-Legendre on [0, 2], no error bound)"""
    X, W = gl_nodes(NGL)
    acc_c = [arb(0)] * (D + 1)
    acc_h = [arb(0)] * (D + 1)
    for x, w in zip(X, W):
        z = 1 + x
        y = 2 - z
        cz = (tau * z / 2).cosh() * w
        xi = tau * z
        hz = (xi / 2).exp() / (2 * (acb(0, 1) * acb(xi)).sinc().real) * w
        p, Q, two = arb(1), arb(0), arb(1)
        for j in range(D + 1):
            acc_c[j] += p * cz
            acc_h[j] += Q * hz
            Q = y * Q - two
            p = p * y
            two = two * 2
    pp = prime_powers(2 * tau)
    kap = arb(0)
    for i in range(4000):
        a = 2 * i + arb(1) / 2
        t = (-a * 2 * tau).exp() / a
        kap += t
        if t < arb(2) ** (-ctx.prec - 20):
            break
    C0 = (acb(arb(1) / 4).digamma().real - arb.pi().log()) / 2 + kap
    lam = [(arb(p).log() / arb(n).sqrt(), 2 - arb(n).log() / tau) for n, p in pp]
    ell = []
    for j in range(D + 1):
        val = 2 * tau * acc_c[j] - acc_h[j] + arb(2) ** j * C0
        for c, yy in lam:
            val -= c * yy ** j
        ell.append(val)
    return ell, [n for n, _ in pp]


def borel(g, tau2, L, U):
    gpp = g.derivative().derivative()
    g1 = -gpp - tau2 * L * L * g
    g2 = gpp + tau2 * U * U * g
    psi1 = g1(fmpq_poly([1, -1]))
    phi2 = g2(fmpq_poly([-1, 1]))
    return ([c * math.factorial(a) for a, c in enumerate(psi1.coeffs())],
            [c * math.factorial(b) for b, c in enumerate(phi2.coeffs())])


def main():
    ap = argparse.ArgumentParser(description='floating-point design of Fourier-side localisation windows')
    ap.add_argument('--preset', required=True, choices=sorted(BOXES))
    ap.add_argument('--B', required=True, help='half bandwidth, p/q or decimal')
    ap.add_argument('--K', type=int, required=True)
    ap.add_argument('--m', type=int, default=2)
    ap.add_argument('--prec', type=int, default=2000)
    ap.add_argument('--parity', default='even', choices=['even', 'odd'])
    ap.add_argument('--coef', default=None, help='write the scaled coefficients to this file')
    args = ap.parse_args()
    T0 = time.time(); C0 = time.process_time()
    ctx.prec = args.prec
    L, U = (rat(t) for t in BOXES[args.preset])
    Bq = rat(args.B); tau = Bq / 2; taub = arb(tau)
    m, K = args.m, args.K
    par = 0 if args.parity == 'even' else 1
    ns = [2 * k + par for k in range(K)]
    w2 = fmpq_poly([1, 0, -1]) ** m
    polys = [w2 * gegen(n, fmpq(2 * m + 1, 2)) for n in ns]
    deg = max(p.degree() for p in polys)
    NGL = deg + args.prec // 5 + 40
    ell, pp = moments(taub, 2 * deg + 1, NGL)
    vecs = [borel(p, tau * tau, L, U) for p in polys]
    dA = max(len(a) for a, _ in vecs); dB = max(len(b) for _, b in vecs)
    Am = arb_mat(dA, K); Bm = arb_mat(dB, K)
    for k, (a, b) in enumerate(vecs):
        for i, c in enumerate(a):
            Am[i, k] = arb(c)
        for i, c in enumerate(b):
            Bm[i, k] = arb(c)
    Lam = arb_mat(dA, dB)
    for i in range(dA):
        for j in range(dB):
            Lam[i, j] = ell[i + j + 1] / arb(math.factorial(i + j + 1))
    Sraw = Am.transpose() * Lam * Bm
    tau5 = taub ** 5
    g = arb(GAMMA[args.preset]); vg = taub * g
    q = (g * g - arb(L) ** 2) * (arb(U) ** 2 - g * g)
    v = []
    for n in ns:
        const = arb(2 ** (m + 1) * math.factorial(m) * math.factorial(n + 2 * m)) / arb(math.factorial(n) * math.factorial(2 * m))
        sgn = [1, 1, -1, -1][n % 4]
        jn = (arb.pi() / (2 * vg)).sqrt() * vg.bessel_j(arb(n + m) + arb(1) / 2)
        v.append(const * sgn * jn / vg ** m)
    M = arb_mat(K, K)
    for i in range(K):
        for j in range(K):
            M[i, j] = q * v[i] * v[j] - (Sraw[i, j] + Sraw[j, i]) / (2 * tau5)
    a = M.solve(arb_mat(K, 1, v), algorithm='approx')
    lam = q * sum((v[i] * a[i, 0] for i in range(K)), arb(0))
    print('box %s %s  gamma %s  B %s  m %d  K %d  parity %s  prec %d  Gauss-Legendre nodes %d  prime powers %s'
          % (BOXES[args.preset], args.preset, GAMMA[args.preset], Bq, m, K, args.parity, args.prec, NGL, pp))
    print('lambda* = %s' % lam.mid().str(12, radius=False))
    if args.coef:
        ctx.prec = 400
        c = [a[i, 0].mid() for i in range(K)]
        big = max(c, key=lambda t: abs(t))
        s = [(t / big).mid().str(50, radius=False) for t in c]
        with open(args.coef, 'w') as fh:
            for i in range(0, K, 3):
                fh.write('    ' + ' '.join(s[i:i + 3]) + '\n')
        print('coefficients (largest absolute value 1, 50 digits) written to %s' % args.coef)
    print('time: wall %.1f s, CPU %.1f s' % (time.time() - T0, time.process_time() - C0))
    print('FLOAT REFERENCE: lambda* = %s for box %s, B = %s, K = %d (not a certificate)'
          % (lam.mid().str(12, radius=False), args.preset, Bq, K))


if __name__ == '__main__':
    main()
