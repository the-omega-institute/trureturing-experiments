"""Independent exact checks for signed rational-period transport.

Finite diagnostics only; no analytic realization or Lean verification.
"""
from fractions import Fraction as F
from math import gcd, isqrt
import json
from pathlib import Path
import sys

assert sys.version_info >= (3, 12)
counts = {}


def check(test, group):
    assert test, group
    counts[group] = counts.get(group, 0) + 1


def harmonic(n):
    return sum((F(1, j) for j in range(1, n + 1)), F(0))


def psi(x):
    return 2 * (x - x.numerator // x.denominator) - 1


def direct(x, n):
    return sum((psi(j * x) / j for j in range(1, n + 1)), F(0))


def period(p, q):
    c = [F(0)] + [psi(F(j * p, q)) + int(j == q) for j in range(1, q + 1)]
    C = [F(0)]
    for v in c[1:]:
        C.append(C[-1] + v)
    return c, C


fixtures = 0
for q in range(2, 40):
    numerators = [p for p in range(1, q) if gcd(p, q) == 1]
    if q <= 10:
        numerators += [-1, q + 1, 2 * q - 1]
    universal = F((q - 1) ** 2 // 4, q)
    attained_positive = attained_negative = False
    for p in numerators:
        c, C = period(p, q)
        check(C[-1] == C[-2] == 0, "zero_mean_and_boundary")
        check(max(map(abs, C)) <= universal, "universal_prefix")
        attained_positive |= max(C) == universal
        attained_negative |= -min(C) == universal
        for m in range(q):
            bound = F(m * (q - m - 1), q)
            check(-bound <= C[m] <= bound, "fixed_length_prefix")
            check(C[m] == C[q - 1 - m], "prefix_symmetry")
        for J in (1, 3):
            L = J * q
            D = [F(0)]
            for n in range(1, L + 2 * q + 2):
                D.append(D[-1] + psi(F(n * p, q)) / n)
            for N in sorted({L, L + 1, L + q - 1, L + q, L + q + 1, L + 2 * q}):
                K, m = divmod(N, q)
                tail = C[m] / N + sum((C[n % q] / (n * (n + 1)) for n in range(L + 1, N)), F(0))
                drift = (harmonic(K) - harmonic(J)) / q
                check(D[N] == D[L] - drift + tail, "literal_tail_identity")
                check(abs(tail) <= max(map(abs, C)) / (L + 1), "tail_absolute_bound")
                check(tail <= max(C) / (L + 1), "tail_signed_bound")
                check(abs(tail) < F(1, 4 * J), "quarter_bound")
                fixtures += 1
    check(attained_positive and attained_negative, "prefix_sharpness")


def grid_points(a, b, n):
    lo = (n * a).numerator // (n * a).denominator + 1
    hi = (n * b).numerator // (n * b).denominator
    return [F(k, n) for k in range(lo, hi + 1)]


ramp_fixtures = 0
for r in (F(-4, 7), F(0), F(1, 3), F(2, 5), F(6, 7), F(8, 3)):
    for ell in (F(0), F(1, 80), F(1, 6), F(2, 3)):
        x = r + ell
        for delta in (F(1, 30), F(1, 5), F(1), F(3, 2)):
            z = x + delta
            for N in (1, 2, 7, 19):
                X = (2 / delta) * sum((sum((z - t for t in grid_points(x, z, n)), F(0)) / n for n in range(1, N + 1)), F(0))
                T = (2 / delta) * sum((sum((delta if t <= x else z - t for t in grid_points(r, z, n)), F(0)) / n for n in range(1, N + 1)), F(0))
                crossing = 2 * sum((F((n * x).numerator // (n * x).denominator - (n * r).numerator // (n * r).denominator, n) for n in range(1, N + 1)), F(0))
                check(T == crossing + X, "ramp_decomposition")
                check(T >= 0 and X >= 0, "ramp_positivity")
                check(direct(x, N) - X == direct(r, N) + 2 * N * (x - r) - T, "ramp_transport")
                ramp_fixtures += 1


def q5_positive(a, b):
    """Exact sign of a+b*sqrt(5), a,b rational."""
    if b == 0:
        return a > 0
    if a == 0:
        return b > 0
    if a > 0 and b > 0:
        return True
    if a < 0 and b < 0:
        return False
    return a * a > 5 * b * b if a > 0 else 5 * b * b > a * a


def alpha_floor(n):
    return (isqrt(5 * n * n) - n) // 2


golden_fixtures = 0
selected = sorted(set(range(9, 180)) | {200, 256, 511, 1000, 4096, 10000})
for N in selected:
    p, q = 1, 2
    while q * q < N:
        p, q = p + q, p + 2 * q
    # This recurrence advances lower Fibonacci convergents: 1/2, 3/5, 8/13.
    check(q <= N and q * q >= N, "golden_scale")
    eps_a, eps_b = -F(1, 2) - F(p, q), F(1, 2)
    check(q5_positive(eps_a, eps_b), "golden_lower")
    check(q5_positive(F(1, q * q) - eps_a, -eps_b), "golden_error")
    check(q5_positive(1 - N * eps_a, -N * eps_b), "golden_scaled_error")
    for n in range(1, q + 1):
        check((n * p) // q == alpha_floor(n), "golden_no_crossing")
    Dq = direct(F(p, q), q)
    _, C = period(p, q)
    check(Dq < 4, "golden_rational_head")
    Dalpha_a = -N - sum((F(2 * alpha_floor(n) + 1, n) for n in range(1, N + 1)), F(0))
    Dalpha_b = F(N)
    check(q5_positive(4 - Dalpha_a, -Dalpha_b), "golden_actual_upper")
    check(q5_positive(4 + Dalpha_a, Dalpha_b), "golden_actual_lower")
    U_a = Dq + max(C) / (q + 1) - (harmonic(N // q) - 1) / q + 2 * N * eps_a
    U_b = 2 * N * eps_b
    check(q5_positive(F(25, 4) - U_a, -U_b), "golden_signed_certificate")
    check(q5_positive(U_a - Dalpha_a, U_b - Dalpha_b), "golden_enclosure")
    golden_fixtures += 1

result = {
    "status": "pass",
    "verification": "exact finite arithmetic; no Lean or analytic-realization verification",
    "counts": counts,
    "assertions": sum(counts.values()),
    "period_cutoff_fixtures": fixtures,
    "ramp_fixtures": ramp_fixtures,
    "golden_fixtures": golden_fixtures,
    "source_commit": "618dc478634a4d9290522b143ec0746db8692d03",
}
Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result))
