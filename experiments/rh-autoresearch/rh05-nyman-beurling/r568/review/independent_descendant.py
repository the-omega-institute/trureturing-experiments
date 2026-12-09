#!/usr/bin/env python3
"""Independent exact partitions and Arb integration for a moving descendant cutoff.

The fixtures have odd prefix [q] and are not roots of the physical function.
The finite stopped-reciprocity correction bound 8 remains an analytic premise.
All integration cells and antiderivative values are rational; Arb only sums
their exact values and certifies comparisons. No sampled quadrature is used.
"""

from __future__ import annotations

import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

from flint import arb, ctx


def floor(x: Q) -> int:
    return x.numerator // x.denominator


def ceil(x: Q) -> int:
    return -floor(-x)


def ball(x: Q | int) -> arb:
    x = Q(x)
    return arb(x.numerator) / x.denominator


counts = {"rational_cells": 0, "frequency_integrals": 0,
          "exact_identities": 0, "cutoff_points": 0, "assertions": 0}


def check(value: bool) -> None:
    assert value
    counts["assertions"] += 1


def primitive(v: Q, u: Q, n: int, h: int) -> Q:
    s = v + u
    return -2 / s + (u + Q(2*h + 1, 2*n)) / s**2


def frequency_integral(a: Q, b: Q, u: Q, n: int) -> arb:
    """Integrate b(n*v)/n/(v+u)^3 with exact phase-wall partition."""
    start, end = floor(n*a), ceil(n*b) - 1
    # Telescoping the exact cell primitives leaves one explicit jump per wall.
    out = ball(primitive(b, u, n, end) - primitive(a, u, n, start))
    for h in range(start + 1, end + 1):
        at = Q(h, n)
        check(a < at < b)
        jump = -1/(n*(at + u)**2)
        # Check both extreme wall jumps independently; all use this same identity.
        if h in (start + 1, end):
            check(primitive(at, u, n, h - 1) - primitive(at, u, n, h) == jump)
        out += ball(jump)
    counts["rational_cells"] += end - start + 1
    # The primitive of b(n*v) has range 1/(4*n); a further 1/n is present.
    upper = ball(Q(1, 4*n*n)/(a + u)**3)
    check(abs(out) <= upper)
    counts["frequency_integrals"] += 1
    return out


def actual_cells(a: Q, b: Q, q: int, N: int):
    def t(v: Q) -> Q:
        return v/(q*v + 1)
    points = [a, b]
    for h in range(floor(N*t(a)) + 1, ceil(N*t(b))):
        den = N - q*h
        if den:
            at = Q(h, den)
            if a < at < b:
                points.append(at)
    points = sorted(set(points))
    return [(lo, hi, floor(N*t((lo + hi)/2)))
            for lo, hi in zip(points, points[1:])]


def integrate_actual(a: Q, b: Q, q: int, N: int) -> arb:
    out, u = arb(0), Q(1, q)
    for lo, hi, n1 in actual_cells(a, b, q, N):
        for n in range(1, floor(Q(n1)/lo) + 1):
            upper = min(hi, Q(n1, n))
            if upper > lo:
                out += frequency_integral(lo, upper, u, n)
    return out


def integrate_proxy(a: Q, b: Q, q: int, N: int) -> arb:
    out, u = arb(0), Q(1, q)
    for n in range(1, floor(Q(N, q)/(a + u)) + 1):
        upper = min(b, Q(N, q*n) - u)
        if upper > a:
            out += frequency_integral(a, upper, u, n)
    return out


def geometry(a: Q, b: Q, q: int):
    u = Q(1, q)
    Delta = (1/(a + u) - 1/(b + u))/q**2
    N = ceil(1/(2*Delta))
    B = (1/(a + u)**2 - 1/(b + u)**2)/2
    C = B/(q**3*Delta)
    R = 1/(a + u)**3/B
    check(C == (1/(a + u) + 1/(b + u))/(2*q))
    check(R == 1/(b - a) + 2/(a + u) - 1/(a + b + 2*u))
    check(R < 1/(b - a) + 2/a)
    check(Q(1, 2) <= N*Delta < Q(1, 2) + Delta)
    counts["exact_identities"] += 4
    for i in range(33):
        v = a + (b - a)*i/32
        n1 = floor(N*v/(q*v + 1))
        eta = N*v/(q*v + 1) - n1
        A = Q(N, q)/(v + u)
        m, k = floor(Q(n1)/v), floor(A)
        check(A == Q(n1)/v + eta/v)
        check(k - m in (0, 1))
        check(0 <= eta < 1)
        if k != m:
            check(Q(1, q)/(v + u)/k < (1 + 4/a)/N)
        counts["cutoff_points"] += 1
    return Delta, N, B, C, R


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    ctx.prec = 192
    output = []
    q, V = 32, 17
    for den in (2, 4, 8):
        eps = Q(1, den)
        for side in (-1, 1):
            a, b = (Q(V) - eps, Q(V)) if side < 0 else (Q(V), Q(V) + eps)
            Delta, N, B, C, R = geometry(a, b, q)
            actual = integrate_actual(a, b, q, N)/ball(q**3*Delta)
            proxy = integrate_proxy(a, b, q, N)/ball(q**3*Delta)
            delta_cut = (1 + 4/a)/N
            check(abs(actual - proxy) < ball(delta_cut))
            K = max(1, ceil(R/4))
            H = sum((Q(1, n) for n in range(1, K + 1)), Q(0))
            direct_bound = C*(H + R/(4*K))
            check(abs(proxy) <= ball(direct_bound))
            # Counterexample low-frequency identities with a complete high tail.
            lowK = floor(1/eps)
            check(lowK <= floor(Q(N, q)/(b + Q(1, q))))
            lowH = sum((Q(1, n) for n in range(1, lowK + 1)), Q(0))
            tail = C*R/(4*lowK) + delta_cut
            if side > 0:
                check(actual >= -ball(C*lowH + tail))
                check(actual <= ball(C*(2 - lowH) + tail))
            else:
                check(actual >= ball(C*(lowH - 2) - tail))
                check(actual <= ball(C*lowH + tail))
            output.append({"q": q, "epsilon": str(eps), "side": side,
                           "N": N, "actual_weighted_D_average": str(actual),
                           "proxy_weighted_D_average": str(proxy),
                           "cutoff_error_bound": str(ball(delta_cut)),
                           "R": str(R), "K": K,
                           "complete_D_bound": str(ball(direct_bound))})

    # Evaluate the analytical divergence certificate without summing enormous D.
    divergence = []
    for power in (32, 64, 128, 256):
        eps = Q(1, 2**power)
        for side in (-1, 1):
            a, b = (Q(V) - eps, Q(V)) if side < 0 else (Q(V), Q(V) + eps)
            Delta, N, B, C, R = geometry(a, b, q)
            K = 2**power
            check(K*eps == 1)
            check(K <= floor(Q(N, q)/(b + Q(1, q))))
            check(R/(4*K) < 1)
            h_lower = ball(K + 1).log()
            # H_K > log(K+1); transfer error 8 and low-frequency drift 2.
            guaranteed_magnitude = ball(C)*(h_lower - 11) - ball((1 + 4/a)/N)
            check(guaranteed_magnitude > 0)
            divergence.append({"power": power, "side": side,
                               "guaranteed_signed_descendant_magnitude": str(guaranteed_magnitude)})
    source = Path(__file__).resolve()
    result = {"kind": "supporting-controls-not-Lean-proof",
              "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
              "precision_bits": ctx.prec, "counts": counts,
              "moving_integral_fixtures": output,
              "conditional_divergence_certificates": divergence}
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"source_sha256": result["source_sha256"], "counts": counts,
                      "fixtures": len(output), "divergence": len(divergence)}))


if __name__ == "__main__":
    main()
