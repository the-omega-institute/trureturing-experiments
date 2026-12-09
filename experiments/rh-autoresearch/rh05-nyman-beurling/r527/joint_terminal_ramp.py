"""Exact rational diagnostics for the finite terminal-cusp/ramp identity."""
from fractions import Fraction as Q
from math import gcd
from pathlib import Path
import json

assertions = 0
fixtures = 0


def require(condition):
    global assertions
    assert condition
    assertions += 1


def floor(x):
    return x.numerator // x.denominator


def psi(x):
    return 2 * (x - floor(x)) - 1


def bernoulli(x):
    u = x - floor(x)
    return u * u - u + Q(1, 6)


def harmonic(n):
    return sum((Q(1, k) for k in range(1, n + 1)), Q(0))


def literal(N, r, x, z):
    delta = z - x
    d = sum((psi(n * x) / n for n in range(1, N + 1)), Q(0))
    crossing = Q(0)
    ramp = Q(0)
    for n in range(1, N + 1):
        for k in range(floor(n * r) + 1, floor(n * z) + 1):
            wall = Q(k, n)
            weight = delta if wall <= x else z - wall
            ramp += 2 * weight / (n * delta)
            if x < wall:
                crossing += 2 * (z - wall) / (n * delta)
    secant = sum(((bernoulli(n * z) - bernoulli(n * x)) /
                  (n * n * delta) for n in range(1, N + 1)), Q(0))
    require(secant == d + N * delta - crossing)
    require(d - crossing == sum((psi(n * r) / n for n in range(1, N + 1)), Q(0))
            + 2 * N * (x - r) - ramp)
    return d - crossing, ramp, secant


def finite_phi(N, t):
    return sum((bernoulli(n * t) / (n * n) for n in range(1, N + 1)), Q(0))


def crossing_primitive(N, r, u):
    return sum((2 * (u - Q(k, n)) / n
                for n in range(1, N + 1)
                for k in range(floor(n * r) + 1, floor(n * u) + 1)), Q(0))


for B in range(2, 18):
    for A in range(1, B):
        if gcd(A, B) != 1:
            continue
        D = pow(A, -1, B)
        C = (A * D - 1) // B
        require(A * D - B * C == 1)
        for M in (1, 2, 3, 7):
            p, q = A * M + C, B * M + D
            r, a = Q(p, q), Q(A, B)
            N, J = (B * q + 1) // 2, (B - 1) // 2
            delta = a - r
            require(delta == Q(1, B * q))
            require(N == -floor(-1 / (2 * delta)))
            require(N // B == q // 2)
            exact, ramp, secant = literal(N, r, r, a)
            c = [Q(0)] + [psi(n * a) + (n % B == 0) for n in range(1, B + 1)]
            prefixes = [sum(c[1:k + 1], Q(0)) for k in range(B + 1)]
            maxabs = max(abs(s) for s in prefixes)
            require(prefixes[-1] == 0)
            require(maxabs <= Q((B - 1) ** 2 // 4, B))
            require(maxabs < Q(B, 4))
            centered = sum(((psi(n * a) + (n % B == 0)) / n
                            for n in range(1, N + 1)), Q(0))
            abel = prefixes[N % B] / N + sum((prefixes[n % B] / (n * (n + 1))
                                                    for n in range(1, N)), Q(0))
            require(centered == abel)
            require(abs(centered) <= maxabs)
            positive = Q(0)
            explicit_ramp = Q(0)
            for j in range(1, J + 1):
                L = (N - j * q) // B
                for ell in range(1, L + 1):
                    n = j * q + B * ell
                    require((A * n) % B == j)
                    require(n > j * q)
                    positive += Q(2 * B * ell, n * n)
                    explicit_ramp += Q(2 * q * j, n * n)
            joint = centered + harmonic(q // 2) / B - Q(2 * N, B * q) + positive
            require(exact == joint)
            require(ramp == explicit_ramp)
            require(positive >= 0)
            require(exact >= harmonic(q // 2) / B - Q(2 * N, B * q) - maxabs)
            require(Q(2 * N, B * q) <= 1 + Q(1, B * q))
            grid = Q(2 * J, B) - Q(q * J * (J + 1), B * N)
            limiting = Q(2 * J, B) - Q(2 * J * (J + 1), B * B)
            require(0 <= grid - ramp <= 2 * harmonic(J) / q)
            require(0 <= grid - limiting <= Q(1, 2 * B * q))
            require(0 <= limiting < Q(1, 2))
            cut = N * delta
            require(cut >= Q(1, 2))
            require(secant - 1 / (4 * cut) >= exact)
            fixtures += 1

for M in range(1, 257):
    q = 2 * M + 1
    r = Q(M, q)
    base, ramp, secant = literal(q, r, r, Q(1, 2))
    require(base == harmonic(M) / 2 - 1)
    require(ramp == 0)
    require(secant == harmonic(M) / 2 - Q(1, 2))
    epsilon = Q(1, 4 * q * (q + 1))
    x, z, N = r + epsilon, Q(1, 2) - epsilon, q + 1
    require(z - x == Q(1, 2 * N))
    inside, ramp, secant = literal(N, r, x, z)
    require(ramp == 0)
    require(inside == harmonic(M) / 2 - 1 + Q(M, q * (q + 1)))
    shift = epsilon / 3
    shifted, ramp, shifted_secant = literal(N, r, x + shift, z + shift)
    require(z + shift < Q(1, 2))
    require(ramp == 0)
    require(shifted == inside + 2 * N * shift)
    require(shifted_secant == secant + 2 * N * shift)
    fixtures += 3

paired_fixtures = 0
for B in range(2, 8):
    for A in range(1, B):
        if gcd(A, B) != 1:
            continue
        D = pow(A, -1, B)
        C = (A * D - 1) // B
        for M in (1, 2, 5):
            q = B * M + D
            r = Q(A * M + C, q)
            step = Q(1, B * q)
            x, z = r + step / 3, r + 2 * step / 3
            h, d, delta = x - r, z - r, z - x
            N = -floor(-1 / (2 * delta))
            L = N + 11
            # A coherent finite source and a polynomial residual check algebra
            # only. This function S is not the physical analytic supplier.
            def residual(t):
                return (t - x) * (t - z)
            def smooth_label(t):
                return finite_phi(L, t) + residual(t)
            def tail(t):
                return finite_phi(L, t) - finite_phi(N, t)
            R = residual(r)
            require(residual(x) == residual(z) == 0)
            primitive_x = crossing_primitive(N, r, x)
            primitive_z = crossing_primitive(N, r, z)
            T = (primitive_z - primitive_x) / delta
            joint, literal_T, _ = literal(N, r, x, z)
            require(T == literal_T)
            U = h * T - primitive_x
            require(U >= 0)
            C_S = (h * (smooth_label(z) - smooth_label(r))
                   - d * (smooth_label(x) - smooth_label(r))) / delta
            theta = (d * tail(x) - h * tail(z) - delta * tail(r)) / delta
            require(R == C_S - N * h * d + U + theta)
            tau = sum((Q(1, 4 * n * n) for n in range(N + 1, L + 1)), Q(0))
            require(abs(theta) <= d * tau / delta)
            require(tau < Q(1, 4 * N))
            require(abs(R - C_S + N * h * d - U) < d / (4 * N * delta))
            root_bound = ((smooth_label(x) - smooth_label(r)) / h
                          + N * h + (R - U) / h - (tail(x) - tail(r)) / h)
            require(joint == root_bound)
            affine_C = (h * (smooth_label(z) + 7 * z - 3 - smooth_label(r) - 7 * r + 3)
                        - d * (smooth_label(x) + 7 * x - 3 - smooth_label(r) - 7 * r + 3)) / delta
            require(affine_C == C_S)
            fixtures += 1
            paired_fixtures += 1

result = {
    "assertions": assertions,
    "exact_rational_fixtures": fixtures,
    "general_prefix_scope": "B=2..17, every coprime 0<A<B, M in {1,2,3,7}",
    "zero_ramp_scope": "M=1..256, base, strict-interior and common rational shift",
    "paired_residual_fixtures": paired_fixtures,
    "verified": ["literal complete finite ramp and cutoff", "finite B2 secant",
                 "strict integer-wall convention", "positive harmonic joint decomposition",
                 "one-sided ramp quadrature bounds", "tail-bound algebra only",
                 "coherent finite-source two-root residual identity and affine cancellation"],
    "not_verified": ["actual root equations", "fixed physical anchor", "analytic suppliers",
                     "infinite tail theorem", "Lean compilation", "kernel acceptance"],
}
Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result))
