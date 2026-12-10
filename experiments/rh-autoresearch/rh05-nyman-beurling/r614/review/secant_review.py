"""Exact finite Bernoulli secants and signed unimodular crossing transport.

Independent finite arithmetic controls, not a Lean proof or an infinite-source
acceptance check. Fractions preserve rational endpoint conventions exactly.
"""
from collections import Counter
from fractions import Fraction as F
from math import gcd
from pathlib import Path
import json
import sys

assert sys.version_info >= (3, 12)
COUNTS = Counter()


def check(value, name):
    assert value, name
    COUNTS[name] += 1


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def fract(x):
    return x - floor(x)


def b2(x):
    x = fract(x)
    return x*x - x + F(1, 6)


def harmonic_table(n):
    values = [F(0)]
    for k in range(1, n+1):
        values.append(values[-1] + F(1, k))
    return values


def direct(y, z, n):
    return sum(((b2(k*z)-b2(k*y))/(k*k*(z-y))
                for k in range(1, n+1)), F(0))


def saw(x, n):
    return sum(((fract(k*x)-F(1, 2))/k
                for k in range(1, n+1)), F(0))


def primitive_crossings(y, z, n):
    result = []
    for q in range(1, n+1):
        for a in range(floor(q*y)+1, floor(q*z)+1):
            if gcd(a, q) == 1:
                result.append((a, q))
    return result


def finite_pair(y, z):
    delta = z-y
    n = ceil(1/(2*delta))
    check(0 < delta < F(1, 2), "pair_domain")
    check(F(1, 2) <= n*delta < 1, "literal_ceiling")
    table = harmonic_table(n)
    crossings = primitive_crossings(y, z, n)
    correction = F(0)
    unilateral = F(0)
    for a, q in crossings:
        c = F(a, q)
        midpoint = (2*c-y-z)/delta
        check(-1 < midpoint <= 1, "signed_midpoint_range")
        correction += table[n//q] * midpoint/q
        unilateral += table[n//q] * (z-c)/q
    truth = direct(y, z, n)
    check(truth == saw(y, n)+saw(z, n)+correction,
          "signed_primitive_crossing_identity")
    check(truth == 2*saw(y, n)+n*delta-2*unilateral/delta,
          "unilateral_primitive_crossing_identity")
    grouped = {}
    for k in range(1, n+1):
        ky, kz = floor(k*y), floor(k*z)
        check(kz-ky in (0, 1), "same_pair_binary_mask")
        if kz-ky:
            c = F(kz, k)
            check(y < c <= z, "actual_crossing_endpoint_convention")
            grouped[c] = grouped.get(c, F(0)) + F(1, k)
    check(set(grouped) == {F(a, q) for a, q in crossings},
          "primitive_crossing_support_exact")
    for a, q in crossings:
        check(grouped[F(a, q)] == table[n//q]/q,
              "actual_multiplicity_harmonic_weight")
    return n, truth, crossings, table


def matrix(prefix):
    p0, p1, q0, q1 = 0, 1, 1, 0
    for a in prefix:
        p0, p1, q0, q1 = p1, a*p1+p0, q1, a*q1+q0
    return p1, p0, q1, q0


def chart_checks(prefix, ta, tb):
    p, p0, q, q0 = matrix(prefix)
    eps = p*q0-p0*q
    check(abs(eps) == 1 and q > 0 and q0 > 0,
          "continued_fraction_unimodular_matrix")
    def x(t):
        return (p*t+p0)/(q*t+q0)
    if x(ta) < x(tb):
        ty, tz = ta, tb
    else:
        ty, tz = tb, ta
    y, z = x(ty), x(tz)
    delta = z-y
    check(delta == eps*(tz-ty)/((q*ty+q0)*(q*tz+q0)),
          "signed_full_denominator_gap")
    n, truth, crossings, table = finite_pair(y, z)
    check(n <= 800, "bounded_control_size")
    recovered = []
    signed = F(0)
    for v in range(1, n//(q+q0)+1):
        for u in range(v+1, (n-q0*v)//q+1):
            if gcd(u, v) != 1:
                continue
            a, b = p*u+p0*v, q*u+q0*v
            check(gcd(a, b) == 1, "primitive_chart_preserves_gcd")
            c = F(a, b)
            if not y < c <= z:
                continue
            check(b <= n, "physical_height_cutoff")
            inverse_u = eps*(q0*a-p0*b)
            inverse_v = eps*(-q*a+p*b)
            check((u, v) == (inverse_u, inverse_v),
                  "primitive_chart_exact_inverse")
            numerator = ((q*(tz+ty)+2*q0)*u
                         -(2*q*ty*tz+q0*(ty+tz))*v)
            transported = numerator/(b*(tz-ty))
            check(transported == (2*c-y-z)/delta,
                  "signed_midpoint_full_chart_transport")
            signed += table[n//b]*numerator/(b*b*(tz-ty))
            recovered.append((a, b))
    check(sorted(recovered) == sorted(crossings),
          "complete_oriented_chart_crossing_support")
    check(truth == saw(y, n)+saw(z, n)+signed,
          "signed_finite_continued_fraction_decomposition")
    return {"prefix": prefix, "determinant": eps,
            "left_tail": str(ty), "right_tail": str(tz),
            "N": n, "crossings": len(crossings), "Sigma": str(truth)}


def cusp_controls():
    # At integer cusps the complete literal-N identity is elementary and exact.
    rows = []
    for n in [2, 3, 5, 10, 20, 50, 100, 200, 400]:
        delta = F(1, 2*n)
        table = harmonic_table(n)
        for integer in [-3, 0, 5]:
            left = direct(F(integer)-delta, F(integer), n)
            right = direct(F(integer), F(integer)+delta, n)
            check(left == table[n]-F(1, 2), "integer_cusp_positive_harmonic")
            check(right == -table[n]+F(1, 2), "integer_cusp_negative_harmonic")
        rows.append({"N": n, "left": str(left), "right": str(right)})
    # First part of the rational-cusp proof: exact periodic slope and a
    # crude, uniform Abel control on each period's centered prefixes.
    for q in range(1, 14):
        for a in range(1, q+1):
            if gcd(a, q) != 1:
                continue
            partial = F(0)
            for k in range(1, 3*q+1):
                slope = 2*fract(F(k*a, q))-1+2*(k % q == 0)
                partial += slope-F(1, q)
                check(abs(partial) <= q, "rational_cusp_centered_prefix_bound")
            check(partial == 0, "rational_cusp_exact_period_mean")
            for m in [q, 2*q, 3*q]:
                delta = F(1, 4*q*m)
                low = direct(F(a, q)-delta, F(a, q), m)
                slopes = sum(((2*fract(F(k*a, q))-1+2*(k % q == 0))/k
                              for k in range(1, m+1)), F(0))
                check(low == slopes-m*delta,
                      "rational_cusp_low_block_exact")
            for delta in [F(1, 3), F(1, 2*q), F(1, 5*q), F(2, 7*q)]:
                n = ceil(1/(2*delta))
                table = harmonic_table(n)
                c = F(a, q)
                left = direct(c-delta, c, n)
                right = direct(c, c+delta, n)
                left_slope = sum(((2*fract(k*c)-1+2*(k % q == 0))/k
                                  for k in range(1, n+1)), F(0))
                right_slope = sum(((2*fract(k*c)-1)/k
                                   for k in range(1, n+1)), F(0))
                check(abs(left_slope-table[n]/q) <= q,
                      "left_cusp_weighted_periodic_residual")
                check(abs(right_slope+table[n]/q) <= q,
                      "right_cusp_weighted_periodic_residual")
                positive = left-left_slope+n*delta
                negative = right-right_slope-n*delta
                check(0 <= positive < 2*q,
                      "left_cusp_complete_positive_crossing_debit")
                check(-2*q < negative <= 0,
                      "right_cusp_complete_negative_crossing_debit")
                check(abs(left-table[n]/q) <= 3*q+1,
                      "left_cusp_full_harmonic_estimate")
                check(abs(right+table[n]/q) <= 3*q+1,
                      "right_cusp_full_harmonic_estimate")
    return rows


def main():
    for shift in [-2, 0, 3]:
        for left in [F(0), F(1, 7), F(2, 5), F(5, 6), F(99, 100)]:
            for delta in [F(1, 3), F(2, 7), F(1, 7), F(1, 20), F(2, 71)]:
                finite_pair(shift+left, shift+left+delta)
    charts = []
    for prefix in [[0, 1], [0, 2], [0, 1, 2], [0, 2, 1],
                   [3, 1, 1], [2, 1, 2], [0, 1, 1, 1]]:
        for ta, tb in [(F(4, 3), F(7, 3)), (F(2), F(4)),
                       (F(3, 2), F(5, 2))]:
            charts.append(chart_checks(prefix, ta, tb))
    cusp = cusp_controls()
    result = {"scope": "exact independent finite rational controls; no Lean claim",
              "assertions": dict(COUNTS),
              "total_assertions": sum(COUNTS.values()),
              "charts": charts, "integer_cusp_controls": cusp,
              "original_pair_exclusion_claimed": False,
              "Lean_verification_claimed": False}
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({"total_assertions": result["total_assertions"],
                      "chart_cases": len(charts),
                      "assertions": dict(COUNTS)}, sort_keys=True))


if __name__ == "__main__":
    main()
