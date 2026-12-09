"""Independent finite arithmetic for the common-tail two-root certificate.

No physical roots, infinite theorem, or Lean acceptance are checked here.
All finite identities use fractions; infinite-tail numerical checks retain
an explicit uncomputed range remainder. Only this file's sibling JSON is
written. Run with Python 3.12 and PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
from fractions import Fraction as Q
from math import factorial
from pathlib import Path


COUNTS: dict[str, int] = {}
FIXTURES: dict[str, int] = {}
TAIL_TERMS = 0


def check(condition: bool, section: str) -> None:
    assert condition, section
    COUNTS[section] = COUNTS.get(section, 0) + 1


def fixture(section: str) -> None:
    FIXTURES[section] = FIXTURES.get(section, 0) + 1


def floor(x: Q) -> int:
    return x.numerator // x.denominator


def ceil(x: Q) -> int:
    return -floor(-x)


def fract(x: Q) -> Q:
    return x - floor(x)


def b2(x: Q) -> Q:
    u = fract(x)
    return u * u - u + Q(1, 6)


def phi(m: int, x: Q) -> Q:
    return sum((b2(n * x) / (n * n) for n in range(1, m + 1)), Q(0))


def omega(m: int, stop: int, x: Q) -> Q:
    return sum((fract(n * x) * (1 - fract(n * x)) / (n * n)
                for n in range(m + 1, stop + 1)), Q(0))


def walls(n: int, r: Q, u: Q) -> list[Q]:
    return [Q(k, n) for k in range(floor(n * r) + 1, floor(n * u) + 1)]


def ramp(m: int, r: Q, u: Q) -> Q:
    return 2 * sum((sum((u - wall for wall in walls(n, r, u)), Q(0)) / n
                    for n in range(1, m + 1)), Q(0))


def stable_secant_term(n: int, x: Q, delta: Q) -> Q:
    v, beta = fract(n * x), n * delta
    crossings = floor(v + beta)
    debit = (2 * crossings * (v + beta) - crossings * (crossings + 1))
    return (2 * v - 1) / n + delta - debit / (n * n * delta)


def finite_identity_checks() -> None:
    for r in (Q(-1, 3), Q(0), Q(1, 7), Q(2, 5), Q(1)):
        for h in (Q(1, 13), Q(1, 2), Q(2)):
            for delta in (Q(1, 10), Q(1, 3), Q(2, 5)):
                x, z, d = r + h, r + h + delta, h + delta
                ncut = ceil(1 / (2 * delta))
                for m in (1, ncut, ncut + 3):
                    fixture("stable_finite_certificate")
                    px, pr, pz = phi(m, x), phi(m, r), phi(m, z)
                    ax, az = ramp(m, r, x), ramp(m, r, z)
                    u = h * (az - ax) / delta - ax
                    direct = (d * px - h * pz - delta * pr) / delta
                    stable = px - pr - h * sum(
                        (stable_secant_term(n, x, delta) for n in range(1, m + 1)), Q(0))
                    check(direct == -m * h * d + u, "stable_finite_certificate")
                    check(direct == stable, "stable_finite_certificate")
                    for n in range(1, m + 1):
                        check(stable_secant_term(n, x, delta)
                              == (b2(n * z) - b2(n * x)) / (n * n * delta),
                              "stable_finite_certificate")
                    if m == ncut:
                        check(m * delta < 1, "prescribed_single_wall")
                        check(all(len(walls(n, x, z)) <= 1 for n in range(1, m + 1)),
                              "prescribed_single_wall")
                    # Coherent synthetic finite source, with ONE S at both roots.
                    stop = m + 5
                    for lam in (Q(-3, 7), Q(2, 5)):
                        fixture("coherent_two_root_equations")

                        def smooth(t: Q) -> Q:
                            return phi(stop, t) + lam * (t - x) * (t - z)

                        sx, sr, sz = smooth(x), smooth(r), smooth(z)
                        cs = h * (sz - sx) / delta - (sx - sr)
                        ex, er, ez = phi(stop, x) - px, phi(stop, r) - pr, phi(stop, z) - pz
                        theta = ex - er - h * (ez - ex) / delta
                        residual = sr - phi(stop, r)
                        check(sx == phi(stop, x), "coherent_two_root_equations")
                        check(sz == phi(stop, z), "coherent_two_root_equations")
                        check(residual == cs + direct + theta, "coherent_two_root_equations")


def sharp_modulus_checks() -> None:
    for i in range(12):
        for j in range(12):
            u, v = Q(i, 12), Q(j, 12)
            fixture("bernoulli_exact_shift_modulus")
            check(abs(b2(u + v) - b2(u)) <= v * (1 - v),
                  "bernoulli_exact_shift_modulus")
            check(b2(v) - b2(0) == -v * (1 - v),
                  "bernoulli_exact_shift_modulus")
            check(b2(0) - b2(-v) == v * (1 - v),
                  "bernoulli_exact_shift_modulus")
    for m in (0, 3, 11):
        for h in (Q(1, 7), Q(1), Q(4, 3)):
            for delta in (Q(1, 13), Q(1, 3)):
                stop = m + 17
                radius = omega(m, stop, h) + h * omega(m, stop, delta) / delta
                for x in (Q(0), Q(1, 6), Q(2, 5), Q(1)):
                    fixture("sharp_shared_tail_radius")
                    r, z, d = x - h, x + delta, h + delta
                    e = lambda t: phi(stop, t) - phi(m, t)
                    theta = e(x) - e(r) - h * (e(z) - e(x)) / delta
                    tau = sum((Q(1, 4 * n * n) for n in range(m + 1, stop + 1)), Q(0))
                    check(abs(theta) <= radius, "sharp_shared_tail_radius")
                    check(radius <= d * tau / delta, "sharp_shared_tail_radius")
                    if x.denominator == 1:
                        check(theta == radius, "sharp_shared_tail_radius")


def multiplication_checks() -> None:
    for q in range(1, 10):
        for t in (Q(0), Q(1, 13), Q(1, 2), Q(7, 6)):
            fixture("bernoulli_multiplication")
            check(sum((b2(Q(j, q) + t) for j in range(q)), Q(0))
                  == b2(q * t) / q, "bernoulli_multiplication")
    for k in range(1, 30):
        fixture("cell_total_variation")
        critical = Q(2 * k * (k + 1), 2 * k + 1)
        val = fract(critical) * (1 - fract(critical)) / (critical * critical)
        check(val == Q(1, 4 * k * (k + 1)), "cell_total_variation")


BITS = 192
SCALE = 1 << BITS


def dyadic_add_fraction(bounds: tuple[int, int], value: Q) -> tuple[int, int]:
    scaled = value * SCALE
    return bounds[0] + floor(scaled), bounds[1] + ceil(scaled)


def log_unit_interval(value: Q) -> tuple[Q, Q]:
    """Rigorous rational enclosure of log(value), 1 <= value <= 2."""
    assert 1 <= value <= 2
    zz = (value - 1) / (value + 1)
    zl, zu = floor(zz * SCALE), ceil(zz * SCALE)
    sql, squ = zl * zl // SCALE, ceil(Q(zu * zu, SCALE))
    pl, pu = zl, zu
    low = high = 0
    terms = 80
    for k in range(terms):
        low += (2 * pl) // (2 * k + 1)
        high += ceil(Q(2 * pu, 2 * k + 1))
        pl, pu = pl * sql // SCALE, ceil(Q(pu * squ, SCALE))
    high += ceil(Q(9 * pu, 4 * (2 * terms + 1)))
    return Q(low, SCALE), Q(high, SCALE)


LOG_TWO = log_unit_interval(Q(2))


def log_rational(value: Q) -> tuple[Q, Q]:
    assert value > 0
    exponent = 0
    while value >= 2:
        value /= 2
        exponent += 1
    while value < 1:
        value *= 2
        exponent -= 1
    low, high = log_unit_interval(value)
    if exponent >= 0:
        return low + exponent * LOG_TWO[0], high + exponent * LOG_TWO[1]
    return low + exponent * LOG_TWO[1], high + exponent * LOG_TWO[0]


def atan_bounds(denominator: int, terms: int = 64) -> tuple[Q, Q]:
    partial = sum((Q((-1) ** k, (2 * k + 1) * denominator ** (2 * k + 1))
                   for k in range(terms)), Q(0))
    next_term = Q((-1) ** terms, (2 * terms + 1) * denominator ** (2 * terms + 1))
    return min(partial, partial + next_term), max(partial, partial + next_term)


def rational_limit_constant(q: int) -> tuple[Q, Q]:
    """c_q=-(1/q)*integral_(q/2)^infinity (fract(t)^2-fract(t))/t^2 dt."""
    a5, a239 = atan_bounds(5), atan_bounds(239)
    pi_low, pi_high = 16 * a5[0] - 4 * a239[1], 16 * a5[1] - 4 * a239[0]
    l2pi_low, l2pi_high = log_rational(2 * pi_low)[0], log_rational(2 * pi_high)[1]
    a = Q(q, 2)
    k = floor(a)
    base = -a - 2 * k - 1 + Q(k * (k + 1), 1) / a
    la, lf = log_rational(a), log_rational(Q(factorial(k)))
    int_low = l2pi_low + base + (2 * k + 1) * la[0] - 2 * lf[1]
    int_high = l2pi_high + base + (2 * k + 1) * la[1] - 2 * lf[0]
    return -int_high / q, -int_low / q


def rational_tail_limit_checks() -> list[dict[str, object]]:
    global TAIL_TERMS
    readouts = []
    for q in (1, 2, 3, 5, 7):
        c_low, c_high = rational_limit_constant(q)
        check(c_low > 0, "positive_rational_cusp_constant")
        for ncut in (16, 64, 128):
            fixture("infinite_tail_with_explicit_remainder")
            delta, x = Q(1, 2 * ncut), Q(1, q)
            stop = 256 * ncut
            lower = upper = 0
            for n in range(ncut + 1, stop + 1):
                value = (b2(n * (x + delta)) - b2(n * x)) / (n * n * delta)
                lower, upper = dyadic_add_fraction((lower, upper), value)
            TAIL_TERMS += stop - ncut
            # Absolute tail difference bound 1/(4*stop*delta), never omitted.
            remaining = 1 / (4 * stop * delta)
            full_low, full_high = Q(lower, SCALE) - remaining, Q(upper, SCALE) + remaining
            rate = Q(3, 4 * ncut) if q == 1 else Q(3 * q, 2 * ncut)
            check(full_low >= -c_high - rate, "infinite_tail_with_explicit_remainder")
            check(full_high <= -c_low + rate, "infinite_tail_with_explicit_remainder")
            if q == 1:
                check(full_high < 0, "infinite_tail_with_explicit_remainder")
            readouts.append({
                "q": q, "N": ncut, "finite_tail_stop": stop,
                "complete_secant_enclosure": [str(full_low), str(full_high)],
                "limit_minus_cq_rational_bounds": [str(-c_high), str(-c_low)],
                "limit_minus_cq_approximation": -float(c_low),
                "proven_rate_bound_tested": str(rate),
                "uncomputed_tail_radius": str(remaining),
            })
    return readouts


def main() -> None:
    finite_identity_checks()
    sharp_modulus_checks()
    multiplication_checks()
    readouts = rational_tail_limit_checks()
    result = {
        "scope": "Exact finite rational identities and directed enclosures with explicit infinite remainder; no physical roots or Lean verification.",
        "assertions_by_section": COUNTS,
        "assertions_total": sum(COUNTS.values()),
        "fixtures_by_section": FIXTURES,
        "fixtures_total": sum(FIXTURES.values()),
        "finite_tail_terms_enclosed": TAIL_TERMS,
        "rational_cusp_constants": {
            str(q): {
                "rational_bounds": [str(v) for v in rational_limit_constant(q)],
                "approximation": float(rational_limit_constant(q)[0]),
            } for q in (1, 2, 3, 5, 7)},
        "tail_readouts": readouts,
    }
    output = Path(__file__).with_suffix(".json")
    output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: result[k] for k in (
        "assertions_total", "fixtures_total", "finite_tail_terms_enclosed",
        "assertions_by_section", "fixtures_by_section", "rational_cusp_constants")}, indent=2))


if __name__ == "__main__":
    main()
