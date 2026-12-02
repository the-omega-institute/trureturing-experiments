"""Rational certificate for the dyadic count of local two-prime flavor windows."""

from fractions import Fraction as Q
from json import dumps
from math import isqrt


GRID = 10**9
PRODUCT_CAP = 40000
RHO_MIN = Q(99, 250000)
SPECTRAL_MIN = RHO_MIN / (1 + RHO_MIN) ** 2
TWO_PI_UPPER = Q("6.283186")
MIN_EXPONENT = 20


def ceil(rational):
    return -(-rational // 1)


def sqrt_lower(value):
    return Q(isqrt(value.numerator * GRID**2 // value.denominator), GRID)


def log_on_unit_octave(value):
    """Enclose log(x) for 1 <= x <= 2 with the atanh series."""
    assert 1 <= value <= 2
    z = (value - 1) / (value + 1)
    lower = 2 * sum(z**power / power for power in range(1, 24, 2))
    return lower, lower + 2 * z**25 / (25 * (1 - z**2))


LOG_TWO_LOWER, LOG_TWO_UPPER = log_on_unit_octave(Q(2))


def log_upper(value):
    assert value >= 1
    shift = 0
    while value > 2:
        value /= 2
        shift += 1
    _, upper = log_on_unit_octave(value)
    return Q(ceil((upper + shift * LOG_TWO_UPPER) * GRID), GRID)


def verify_pi_upper():
    def atan_sum(z, terms):
        return sum((-1) ** j * z ** (2 * j + 1) / (2 * j + 1) for j in range(terms))

    assert 32 * atan_sum(Q(1, 5), 7) - 8 * atan_sum(Q(1, 239), 2) < TWO_PI_UPPER


def ckm_ratios():
    """Outward Taylor bounds for the PDG first column on the full angle box."""
    t12_lo, t12_hi = Q("0.22622"), Q("0.22786")
    t23_lo, t23_hi = Q("0.04233"), Q("0.04317")
    t13_lo, t13_hi = Q("0.00369"), Q("0.00385")
    delta_lo, delta_hi = Q("1.116"), Q("1.162")

    def sine_lo(x):
        return x - x**3 / 6

    def sine_hi(x):
        return sine_lo(x) + x**5 / 120

    def cosine_lo(x):
        return 1 - x**2 / 2 + x**4 / 24 - x**6 / 720

    def cosine_hi(x):
        return cosine_lo(x) + x**8 / 40320

    u_lo = (cosine_lo(t12_hi) * cosine_lo(t13_hi)) ** 2
    u_hi = (cosine_hi(t12_lo) * cosine_hi(t13_lo)) ** 2
    a_lo = sine_lo(t12_lo) * sine_lo(t23_lo)
    a_hi = sine_hi(t12_hi) * sine_hi(t23_hi)
    b_lo = cosine_lo(t12_hi) * cosine_lo(t23_hi) * sine_lo(t13_lo)
    b_hi = cosine_hi(t12_lo) * cosine_hi(t23_lo) * sine_hi(t13_hi)
    t_lo = a_lo**2 + b_lo**2 - 2 * a_hi * b_hi * cosine_hi(delta_lo)
    t_hi = a_hi**2 + b_hi**2 - 2 * a_lo * b_lo * cosine_lo(delta_hi)

    # These small rationals are outward bounds for the same closed box.
    assert Q("0.948") < u_lo <= u_hi < Q("0.951")
    assert Q(1, PRODUCT_CAP) < t_lo <= t_hi < Q("0.0001")
    assert Q("0.04") < 1 - u_hi - t_hi and 1 - u_lo - t_lo < Q("0.06")
    c_over_u = ((1 - u_hi - t_hi) / u_hi, (1 - u_lo - t_lo) / u_lo)
    t_over_u = (t_lo / u_hi, t_hi / u_lo)
    assert Q(1, 19) < c_over_u[0] <= c_over_u[1] < Q(1, 18)
    return c_over_u, t_over_u


def prime_pairs():
    primes = [
        n for n in range(2, PRODUCT_CAP // 2)
        if all(n % d for d in range(2, isqrt(n) + 1))
    ]
    for i, p in enumerate(primes):
        if p * p >= PRODUCT_CAP:
            break
        for q in primes[i + 1:]:
            if p * q >= PRODUCT_CAP:
                break
            yield p, q


def phase_data(p, q, light_middle):
    r_squared = Q(1, p * q)
    r_upper = sqrt_lower(r_squared) + Q(1, GRID)
    x = Q(1, p) + Q(1, q)
    y_lo, y_hi = -2 * r_upper, 2 * r_upper
    if light_middle is not None:
        y_lo = max(y_lo, light_middle[0] - x)
        y_hi = min(y_hi, light_middle[1] - x)
        if y_lo > y_hi:
            return None
    y = min(y_hi, max(y_lo, -(1 + r_squared) / 2))
    determinant_upper = (x - y) * (1 + x + y + r_squared)
    norm_product = (1 + Q(1, p) + Q(1, p**2)) * (1 + Q(1, q) + Q(1, q**2))
    trace_offset = sqrt_lower(norm_product) + 1 - r_upper - r_squared
    return determinant_upper, trace_offset


def spectral_upper(width, log_ratio_upper, phase):
    determinant_upper, trace_offset = phase
    angle = width * log_ratio_upper
    trace_lower = trace_offset - angle**2 / 2
    assert 0 < angle < 1 and trace_lower > 0
    return determinant_upper * angle**2 / (16 * trace_lower**2)


def dyadic_exponents(width):
    log_two_lo = Q("0.693147180")
    log_two_pi_hi = Q("1.837878")
    assert log_two_lo < LOG_TWO_LOWER <= LOG_TWO_UPPER < 1
    assert log_upper(TWO_PI_UPPER) < log_two_pi_hi
    assert Q(2 * MIN_EXPONENT + 21, 2**MIN_EXPONENT) < Q(1, 10000)

    rows = {}
    for radius in (3, 4, 9, 609):
        numerator_per_height = 2 * radius / width + Q(2 * radius, 2**MIN_EXPONENT)
        limits = {}
        for divisor in (2, 100):
            threshold = (
                (divisor * numerator_per_height + Q(1, 10000)) * TWO_PI_UPPER
                + log_two_pi_hi + 1
            ) / log_two_lo - 2
            exponent = max(MIN_EXPONENT, ceil(threshold))
            count_per_height = (
                ((exponent + 2) * log_two_lo - log_two_pi_hi - 1) / TWO_PI_UPPER
                - Q(1, 10000)
            )
            assert count_per_height >= divisor * numerator_per_height
            limits[f"1/{divisor}"] = exponent
        rows[str(radius)] = limits
    return rows


def main():
    verify_pi_upper()
    middle, small = ckm_ratios()
    pairs = list(prime_pairs())
    assert len(pairs) == 9744

    named = {(29, 443), (31, 389)}
    unrestricted = []
    screened = []
    named_data = {}
    for p, q in pairs:
        log_ratio = log_upper(Q(q, p))
        full = phase_data(p, q, None)
        unrestricted.append(((p, q), log_ratio, full))
        if small[0] <= Q(1, p * q) <= small[1]:
            restricted = phase_data(p, q, middle)
            if restricted is not None:
                screened.append(((p, q), log_ratio, restricted))
                if (p, q) in named:
                    named_data[p, q] = (log_ratio, full, restricted)

    cases = [
        ("all_pairs_all_phases", Q("0.0227"), unrestricted),
        ("all_pairs_ckm_light_column", Q("0.1455"), screened),
    ]
    for p, q, phase_width, ckm_width in (
        (29, 443, Q("0.225"), Q("0.322")),
        (31, 389, Q("0.245"), Q("0.371")),
    ):
        log_ratio, full, restricted = named_data[p, q]
        cases.extend((
            (f"{p},{q}_all_phases", phase_width, [((p, q), log_ratio, full)]),
            (f"{p},{q}_ckm_light_column", ckm_width, [((p, q), log_ratio, restricted)]),
        ))

    results = {}
    for label, width, entries in cases:
        max_upper, worst_pair = max(
            (spectral_upper(width, log_ratio, phase), pair)
            for pair, log_ratio, phase in entries
        )
        assert max_upper < SPECTRAL_MIN, (label, worst_pair, ceil(max_upper * GRID))
        results[label] = {
            "strict_width_lower": str(width),
            "pairs_checked": len(entries),
            "pair_maximizing_spectral_upper": list(worst_pair),
            "spectral_upper_ceiling_per_billion": ceil(max_upper * GRID),
            "minimum_certified_exponents": dyadic_exponents(width),
        }

    print(dumps({
        "mass_gap_ratio_lower": str(RHO_MIN),
        "trace_normalized_spectral_product_lower": str(SPECTRAL_MIN),
        "prime_product_strict_cap": PRODUCT_CAP,
        "ckm_light_column_prime_pairs": [list(pair) for pair, _, _ in screened],
        "cases": results,
    }, indent=2))


if __name__ == "__main__":
    main()
