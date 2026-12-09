#!/usr/bin/env python3
"""Finite controls for cutoff-free continued-fraction prefixes.

These checks do not verify any physical root supplier or universal theorem.
"""

from __future__ import annotations

import argparse
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import random

from flint import arb, ctx

ctx.prec = 1024
counts: dict[str, int] = {}


def check(condition: bool, kind: str) -> None:
    if not condition:
        raise AssertionError(kind)
    counts[kind] = counts.get(kind, 0) + 1


def ball(value: F | int) -> arb:
    value = F(value)
    return arb(value.numerator) / value.denominator


def pullback(digits: tuple[int, ...], tail: F) -> F:
    for digit in reversed(digits):
        tail = 1 / (digit + tail)
    return tail


def continuants(digits: tuple[int, ...]) -> tuple[int, list[int]]:
    old_p, p = 1, 0
    old_q, q = 0, 1
    denominators = [0, 1]
    for digit in digits:
        old_p, p = p, digit * p + old_p
        old_q, q = q, digit * q + old_q
        denominators.append(q)
    return p, denominators


def weights(digits: tuple[int, ...], t: F) -> tuple[list[F], list[int]]:
    w, slopes = [F(1), t], [0, 1]
    for digit in digits[:-1]:
        w.append(w[-2] - digit * w[-1])
        slopes.append(slopes[-2] - digit * slopes[-1])
    return w, slopes


def prefix(w: list[F]) -> arb:
    return sum(
        ((-1) ** (i + 1) * ball(w[i]) * ball(w[i] / w[i + 1]).log()
         for i in range(len(w) - 1)), arb(0)
    )


def derivative(w: list[F], qs: list[int]) -> arb:
    return sum((qs[i] * ball(w[i] / w[i + 1]).log()
                + 1 / ball(w[i + 1]) for i in range(len(w) - 1)), arb(0))


def curvature(w: list[F]) -> F:
    return sum((F((-1) ** (i + 1), w[i] * w[i + 1] ** 2)
                for i in range(len(w) - 1)), F(0))


def primitive_term(a: F, b: F, sa: int, sb: int, t: F) -> arb:
    aa, bb = ball(a), ball(b)
    # Integrate a(t) log a(t), then a(t) log b(t), by affine substitution.
    first = aa * aa.log() * ball(t) if sa == 0 else (
        aa**2 * aa.log() / 2 - aa**2 / 4
    ) / sa
    lam = F(sa, sb)
    mu = a - lam * b
    second = (
        ball(lam) * (bb**2 * bb.log() / 2 - bb**2 / 4)
        + ball(mu) * (bb * bb.log() - bb)
    ) / sb
    return first - second


def integral_prefix(digits: tuple[int, ...], y: F, z: F) -> arb:
    wy, s = weights(digits, y)
    wz, _ = weights(digits, z)
    return sum(((-1) ** (i + 1) * (
        primitive_term(wz[i], wz[i + 1], s[i], s[i + 1], z)
        - primitive_term(wy[i], wy[i + 1], s[i], s[i + 1], y)
    ) for i in range(len(digits))), arb(0))


def inspect(digits: tuple[int, ...], xi: F) -> None:
    j = len(digits)
    p, qs = continuants(digits)
    q, qprev = qs[-1], qs[-2]
    r = F(p, q)
    near, far = pullback(digits, xi / 2), pullback(digits, xi)
    y, z = sorted((near, far))
    length = z - y
    wy, slopes = weights(digits, y)
    wz, _ = weights(digits, z)
    wr, _ = weights(digits, r)
    minimum = min(wy[-1], wz[-1])
    Q = 1 / minimum
    M = q * ball(Q).log() + 4 * ball(Q)
    check(qprev < q or j == 1, "continuants")
    check(sum(qs[:j]) < q, "denominator_sum")
    check(all(w > 0 for w in wr), "positive_center_extension")
    check(wr[-1] == F(1, q), "center_last_weight")
    check(all((w * q).denominator == 1 for w in wr), "integer_center_residuals")
    if j >= 2 and digits[-1] == 1:
        canonical = digits[:-2] + (digits[-2] + 1,)
        check(pullback(canonical, F(0)) == r, "last_one_same_rational")
        check(wr[-2] == wr[-1], "last_one_zero_log")
        shorter = prefix(weights(canonical, r)[0])
        check((prefix(wr) - shorter).contains(0), "last_one_prefix_extension")
        _, short_qs = continuants(canonical)
        short_derivative = derivative(weights(canonical, r)[0], short_qs)
        extended_derivative = derivative(wr, qs)
        check((extended_derivative - short_derivative - q).contains(0),
              "last_one_derivative_differs_by_q")
        check(extended_derivative > short_derivative, "last_one_derivative_distinct")

    previous_curvature = None
    for theta in (F(0), F(1, 5), F(1, 2), F(4, 5), F(1)):
        t = y + theta * length
        w, ss = weights(digits, t)
        check(all(w[i] > w[i + 1] > 0 for i in range(j)), "positive_weight_chain")
        for i in range(j):
            check(ss[i] == (-1) ** (i - 1) * qs[i] if i else ss[i] == 0,
                  "affine_slopes")
            check(ss[i] * w[i + 1] - ss[i + 1] * w[i] == (-1) ** (i + 1),
                  "unit_determinants")
            raw_second = (
                F(ss[i] ** 2, w[i]) - F(2 * ss[i] * ss[i + 1], w[i + 1])
                + w[i] * F(ss[i + 1] ** 2, w[i + 1] ** 2)
            )
            check(raw_second == 1 / (w[i] * w[i + 1] ** 2), "second_derivative_identity")
            raw_third = -F(ss[i] * w[i + 1] + 2 * ss[i + 1] * w[i],
                           w[i] ** 2 * w[i + 1] ** 3)
            positive_third = F(2 * qs[i + 1] * w[i] - qs[i] * w[i + 1],
                               w[i] ** 2 * w[i + 1] ** 3)
            check((-1) ** (i + 1) * raw_third == positive_third > 0,
                  "positive_third_derivative_identity")
        terms = [1 / (w[i] * w[i + 1] ** 2) for i in range(j)]
        second = curvature(w)
        check(all(terms[i] < terms[i + 1] for i in range(j - 1)), "curvature_growth")
        check((-1) ** j * second > 0, "curvature_parity")
        check(abs(second) <= terms[-1] <= Q**3, "curvature_bound")
        if previous_curvature is not None:
            check(previous_curvature < second, "increasing_curvature")
        previous_curvature = second
        check(sum((1 / v for v in w[1:]), F(0)) < 4 * Q,
              "inverse_weight_sum")
        direct = sum(((-1) ** (i + 1) * (
            ss[i] * ball(w[i] / w[i + 1]).log()
            + ss[i] - ball(w[i]) * ss[i + 1] / ball(w[i + 1])
        ) for i in range(j)), arb(0))
        positive = derivative(w, qs)
        check((direct - positive).contains(0), "first_derivative_identity")
        check(positive > 0 and positive < M, "positive_slope_bound")
        first_N = (64 * Q).__ceil__()
        outputs = []
        for N in (first_N, first_N + 1, first_N + 17, first_N * 2):
            n = N
            x = t
            product = F(1)
            stopped = arb(0)
            for i in range(j):
                check(product == w[i], "actual_weight_match")
                nnext = (n * x).__floor__()
                check(nnext >= 1, "actual_reachability")
                stopped += (-1) ** (i + 1) * ball(product) * ball(1 / x).log()
                n = nnext
                product *= x
                x = 1 / x - (1 / x).__floor__()
            outputs.append(n)
            check((stopped - prefix(w)).contains(0), "cutoff_free_prefix")
        check(len(set(outputs)) > 1, "distinct_cutoff_histories")

    average = integral_prefix(digits, y, z) / ball(length)
    middle = prefix(weights(digits, (y + z) / 2)[0])
    trapezoid = (prefix(wy) + prefix(wz)) / 2
    center = prefix(wr)
    Dstar = derivative(wr, qs)
    # Integer residuals determine the same derivative, with the fixed prefix retained.
    residuals = [int(q * v) for v in wr]
    integer_derivative = sum((
        qs[i] * ball(F(residuals[i], residuals[i + 1])).log()
        + ball(F(q, residuals[i + 1])) for i in range(j)), arb(0))
    check((Dstar - integer_derivative).contains(0), "integer_center_derivative")
    if j % 2:
        check(middle > average > trapezoid, "odd_concave_means")
        debit = center - average
        upper = M * ball(r - (y + z) / 2)
        check(debit > 0 and debit < upper, "odd_center_enclosure")
        u = F(qprev, q)
        check(Q == q * (1 + u * xi), "odd_Q_geometry")
        check(r - y == xi / (q * q * (1 + u * xi)), "odd_center_distance")
        final = ball(xi / q) * (ball(Q).log() / ball(1 + u * xi) + 4)
        check(upper < final, "odd_uniform_center_debit")
        h = r - y
        mu1 = h - length / 2
        mu2 = h**2 - h * length + length**2 / 3
        tangent = center - Dstar * ball(mu1)
        tangent_gap = tangent - average
        By, Br = -curvature(wy), -curvature(wr)
        check(0 < Br < By <= Q**3, "odd_exact_curvature_enclosure")
        check(ball(Br * mu2 / 2) < tangent_gap < ball(By * mu2 / 2),
              "odd_two_sided_tangent_remainder")
        check(0 < tangent_gap < ball(Q**3 * mu2 / 2), "odd_cubic_tangent_bound")
        check(Q**3 * mu2 / 2 <= xi**2 * (1 + u * xi) / (2 * q),
              "odd_absolute_tangent_budget")
        check(mu2 <= h * mu1, "second_moment_ratio")
        C = q * mu1
        reciprocal_C = (1 / (1 / xi + u) + 1 / (2 / xi + u)) / (2 * q)
        check(C == reciprocal_C > 0, "exact_C_first_moment")
        check(((center - tangent) / ball(C) - Dstar / q).contains(0),
              "normalized_tangent_drift")
        normalized_budget = xi * (1 + u * xi)**2 / 2
        check(Q**3 * mu2 / (2 * C) <= normalized_budget,
              "normalized_tangent_budget_exact")
        normalized_gap = (center - average) / ball(C) - Dstar / q
        check(0 < normalized_gap < ball(normalized_budget),
              "normalized_actual_tangent_remainder")
        # Rational right endpoint: only the continuous affine prefix is used there.
        endpoint_average = integral_prefix(digits, y, r) / ball(h)
        endpoint_gap = center - Dstar * ball(h / 2) - endpoint_average
        check(ball(Br * h**2 / 6) < endpoint_gap < ball(By * h**2 / 6),
              "rational_endpoint_tangent_bound")
        endpoint_C = q * h / 2
        check(endpoint_C == 1 / (2 * q * (1 / xi + u)), "rational_endpoint_C")
        check(0 < endpoint_gap / ball(endpoint_C) < ball(normalized_budget),
              "rational_endpoint_normalized_bound")
    else:
        check(trapezoid > average > middle, "even_convex_means")
        debit = average - center
        upper = M * ball((y + z) / 2 - r)
        check(debit > 0 and debit < upper, "even_center_enclosure")
        mu1 = (y + z) / 2 - r
        mu2 = ((z - r)**3 - (y - r)**3) / (3 * length)
        tangent_gap = average - (center + Dstar * ball(mu1))
        Br, Bz = curvature(wr), curvature(wz)
        check(0 < Br < Bz <= Q**3, "even_exact_curvature_enclosure")
        check(ball(Br * mu2 / 2) < tangent_gap < ball(Bz * mu2 / 2),
              "even_two_sided_tangent_remainder")
    check(abs(average - middle) < ball(Q**3 * length**2 / 24), "midpoint_error")
    check(abs(average - trapezoid) < ball(Q**3 * length**2 / 12), "trapezoid_error")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    rng = random.Random(570192)
    fixtures = []
    for j in range(1, 17):
        fixtures.extend([
            (tuple([1] * j), F(1, 32)),
            (tuple([2] * j), F(1, 64)),
            (tuple([3] * (j - 1) + [1]), F(1, 128)),
            (tuple(rng.randint(1, 9) for _ in range(j)), F(1, 2**(j + 6))),
        ])
    fixtures.extend([
        (tuple([1] * 31), F(1, 2**40)),
        (tuple([7, 2, 1] * 11), F(1, 2**45)),
        (tuple([2] * 34 + [1]), F(1, 2**48)),
    ])
    for digits, xi in fixtures:
        inspect(digits, xi)
    # The reachability condition is essential, already at the first stage.
    x = F(3, 10)
    check((1 * x).__floor__() == 0 and (4 * x).__floor__() == 1,
          "excluded_saturation_fixture")
    check(ball(x).log() < 0, "excluded_prefix_changes")
    payload = {
        "status": "finite_checks_passed",
        "scope": "finite CF prefixes; no physical suppliers or Lean theorem verified",
        "fixtures": len(fixtures),
        "arithmetic": "Fraction and Arb1024",
        "assertions": sum(counts.values()),
        "counts": counts,
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    output = args.output or Path(__file__).with_name("independent_prefix.terminal.json")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps(payload, sort_keys=True))


if __name__ == "__main__":
    main()
