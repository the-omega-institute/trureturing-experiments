"""Exact finite arithmetic checks of a rational-gap ramp obstruction."""
from fractions import Fraction as F
from math import gcd
from pathlib import Path
import json
from itertools import product

checks = 0
fixtures = 0


def check(value):
    global checks
    assert value
    checks += 1


def harmonic(n):
    return sum((F(1, k) for k in range(1, n + 1)), F(0))


def psi(t):
    return 2 * (t - t.numerator // t.denominator) - 1


def b2(t):
    a = t - t.numerator // t.denominator
    return a * a - a + F(1, 6)


def literal(nmax, r, x, z):
    delta = z - x
    dn = sum((psi(n * x) / n for n in range(1, nmax + 1)), F(0))
    ramp = F(0)
    cross = F(0)
    for n in range(1, nmax + 1):
        lo = (n * r).numerator // (n * r).denominator
        hi = (n * z).numerator // (n * z).denominator
        for k in range(lo + 1, hi + 1):
            t = F(k, n)
            w = delta if t <= x else z - t
            ramp += 2 * w / (delta * n)
            if x < t:
                cross += 2 * (z - t) / (delta * n)
    return dn, cross, ramp


def phi_finite(nmax, u):
    return sum((b2(n * u) / (n * n) for n in range(1, nmax + 1)), F(0))


def hinge(nmax, r, u):
    ans = F(0)
    for n in range(1, nmax + 1):
        lo = (n * r).numerator // (n * r).denominator
        hi = (n * u).numerator // (n * u).denominator
        ans += sum((2 * (u - F(k, n)) / n for k in range(lo + 1, hi + 1)), F(0))
    return ans


def positive_hinge(nmax, r, x, z):
    h, delta = x - r, z - x
    ans = F(0)
    for n in range(1, nmax + 1):
        lo = (n * r).numerator // (n * r).denominator
        hi = (n * z).numerator // (n * z).denominator
        for k in range(lo + 1, hi + 1):
            t = F(k, n)
            ans += 2 * (t - r if t <= x else h * (z - t) / delta) / n
    return ans


for B in range(2, 11):
    J = (B - 1) // 2
    tlimit = F(2 * J, B) - F(2 * J * (J + 1), B * B)
    for A in range(1, B):
        if gcd(A, B) != 1:
            continue
        D = pow(A, -1, B)
        C = (A * D - 1) // B
        centered = [psi(F(n * A, B)) + (n % B == 0) for n in range(1, B + 1)]
        prefixes = [sum(centered[:m], F(0)) for m in range(B + 1)]
        maxabs = max(map(abs, prefixes))
        check(prefixes[-1] == 0)
        check(maxabs < F(B, 4))
        for M in range(1, 13):
            p, q = A * M + C, B * M + D
            r, z = F(p, q), F(A, B)
            N = (B * q + 1) // 2
            K = N // B
            check(K == q // 2)
            delta = z - r
            check(delta == F(1, B * q))
            check(N == -((-1 / (2 * delta)).numerator // (-1 / (2 * delta)).denominator))
            dn, xn, tn = literal(N, r, r, z)
            ac = sum((centered[(n - 1) % B] / n for n in range(1, N + 1)), F(0))
            terms = F(0)
            ramp_formula = F(0)
            for n in range(1, N + 1):
                j = (A * n) % B
                diff = (n * z).numerator // (n * z).denominator - (n * r).numerator // (n * r).denominator
                check(diff == (n > j * q))
                if j and n > j * q:
                    check(j <= J)
                    terms += 2 * (F(1, n) - F(q * j, n * n))
                    ramp_formula += F(2 * q * j, n * n)
            joint = ac + harmonic(K) / B - F(2 * N, B * q) + terms
            check(tn == xn == ramp_formula)
            check(dn - xn == joint)
            check(abs(ac) <= maxabs)
            check(terms >= 0)
            check(joint >= harmonic(K) / B - F(2 * N, B * q) - maxabs)
            check(tn <= F(2 * J, B) + 2 * harmonic(J) / q)
            grid = sum((F(2, B) * (1 - F(j * q, N)) for j in range(1, J + 1)), F(0))
            check(abs(tn - grid) <= 2 * harmonic(J) / q)
            check(0 <= grid - tn <= 2 * harmonic(J) / q)
            ell_terms = sum((F(2 * B * ell, (j * q + B * ell) ** 2)
                             for j in range(1, J + 1)
                             for ell in range(1, (N - j * q) // B + 1)), F(0))
            ell_ramp = sum((F(2 * q * j, (j * q + B * ell) ** 2)
                            for j in range(1, J + 1)
                            for ell in range(1, (N - j * q) // B + 1)), F(0))
            check(ell_terms == terms)
            check(ell_ramp == tn)
            check(0 <= grid - tlimit <= F(1, 2 * B * q))
            check(abs(tn - tlimit) <= 2 * harmonic(J) / q + F(1, 2 * B * q))
            finite_secant = sum(((b2(n * z) - b2(n * r)) / (n * n * delta) for n in range(1, N + 1)), F(0))
            check(finite_secant == joint + N * delta)
            spq = sum((psi(n * r) / n for n in range(1, q)), F(0))
            acq = sum((centered[(n - 1) % B] / n for n in range(1, q)), F(0))
            check(spq == acq + harmonic(M) / B - F(2 * (q - 1), B * q))
            fixtures += 1

for M in range(1, 201):
    q = 2 * M + 1
    r = F(M, q)
    x, z = r, F(1, 2)
    dn, xn, tn = literal(q, r, x, z)
    check(xn == tn == 0)
    check(dn == harmonic(M) / 2 - 1)
    epsilon = F(1, 4 * q * (q + 1))
    x, z = r + epsilon, F(1, 2) - epsilon
    N = q + 1
    check(z - x == F(1, 2 * N))
    dn, xn, tn = literal(N, r, x, z)
    check(tn == xn == 0)
    check(dn == harmonic(M) / 2 - 1 + F(M, q * (q + 1)))
    fixtures += 2

elimination_fixtures = 0
conditioning_ratios = [F(1, 1000), F(1), F(1000)]
for r, delta, ratio in product([F(0), F(1, 4), F(-2, 3)], [F(1, 4), F(1, 10)], conditioning_ratios):
    h, d = ratio * delta, (ratio + 1) * delta
    x, z = r + h, r + d
    N = -((-1 / (2 * delta)).numerator // (-1 / (2 * delta)).denominator)
    pr, px, pz = (phi_finite(N, u) for u in (r, x, z))
    dn = sum((psi(n * r) / n for n in range(1, N + 1)), F(0))
    ax, az = hinge(N, r, x), hinge(N, r, z)
    t = (az - ax) / delta
    u = h * t - ax
    check(px - pr == h * dn + N * h * h - ax)
    check(pz - pr == d * dn + N * d * d - az)
    check(u == positive_hinge(N, r, x, z))
    check(u >= 0)

    def elimination(er, ex, ez, residual):
        global checks, fixtures, elimination_fixtures
        # Abstract source samples: the unique interpolating quadratic has
        # F(x)=F(z)=0; these are not original fixed-height physical roots.
        sr, sx, sz = pr + er + residual, px + ex, pz + ez
        cs = (h * (sz - sr) - d * (sx - sr)) / delta
        le = (d * ex - h * ez - delta * er) / delta
        check(residual == cs - N * h * d + u + le)
        check(sx - (px + ex) == sz - (pz + ez) == 0)
        check(sr - (pr + er) == residual)
        fixtures += 1
        elimination_fixtures += 1
        return le

    tau = F(1, 4 * N + 1)
    vertex_values = []
    for er, ex, ez in product([F(0), tau], repeat=3):
        le = (d * ex - h * ez - delta * er) / delta
        check(abs(le) <= d * tau / delta)
        vertex_values.append(le)
        for residual in [F(0), F(1, 3), F(-2, 5)]:
            check(elimination(er, ex, ez, residual) == le)
    check(max(vertex_values) == d * tau / delta)
    check(min(vertex_values) == -d * tau / delta)
    check(tau < F(1, 4 * N))
    tail_samples = [phi_finite(N + 3, v) - phi_finite(N, v) for v in (r, x, z)]
    tau_partial = sum((F(1, 4 * n * n) for n in range(N + 1, N + 4)), F(0))
    check(max(tail_samples) - min(tail_samples) <= tau_partial)
    check(tau_partial < F(1, 4 * N))
    for residual in [F(0), F(1, 3), F(-2, 5)]:
        le = elimination(*tail_samples, residual)
        check(abs(le) <= d * tau_partial / delta)
        check(abs(le) < d / (4 * N * delta))

result = {
    "assertions": checks,
    "exact_rational_fixtures": fixtures,
    "elimination_fixtures": elimination_fixtures,
    "conditioning_ratios": [str(v) for v in conditioning_ratios],
    "scope": "Exact finite psi/floor, all-crossing ramp, weighted harmonic joint identity, grid bounds, B2 finite secants, abstract three-point root elimination, coherent finite Bernoulli tails and range-corner sharpness; no original physical roots, physical suppliers, infinite-tail verification or Lean acceptance.",
    "conclusion": "For each fixed rational upper cusp A/B the complete joint arithmetic quantity has a positive harmonic drift; the ramp remains bounded. For B=2 it vanishes identically and the joint quantity is H_M/2-1, with a strict-interior variant."
}
out = Path(__file__).with_suffix(".json")
out.write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result))
