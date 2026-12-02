#!/usr/bin/env python3
"""Propagate the fixed actual-zero CKM certificate through positive reweighting."""

import json
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path


SOURCE_COMMIT = "cab0a4d8aecccd6aa8d10daee7c370fcfd08454d"
SOURCE_SHA = "b6d6964ff0569d9a4dada52b6f89b190df57b3c2c66a5c56b7538c7ce1624856"
CASES = ((9246927185, "0.601394712084"), (17407131733, "0.456458158909"))
RADIUS = 609
TERMS = 24


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def decimal_endpoint(n, places):
    scale = 10**places
    return f"{n // scale}.{n % scale:0{places}d}"


def outward(lower, upper, places):
    require(0 <= lower <= upper, "ordered nonnegative interval")
    scale = 10**places
    lo = lower.numerator * scale // lower.denominator
    hi = -(-upper.numerator * scale // upper.denominator)
    return [decimal_endpoint(n, places) for n in (lo, hi)]


def sqrt_bracket(value, places):
    scale = 10**places
    n = isqrt(value.numerator * scale**2 // value.denominator)
    lo, hi = Fraction(n, scale), Fraction(n + 1, scale)
    require(lo**2 <= value < hi**2, "square root bracket")
    return lo, hi


def atanh_bracket(x):
    require(0 < x < 1, "positive atanh argument below one")
    total = Fraction(0)
    power = x
    x_squared = x * x
    for j in range(TERMS):
        total += power / (2 * j + 1)
        power *= x_squared
    remainder = power / ((2 * TERMS + 1) * (1 - x_squared))
    return total, total + remainder


def certify(window, ordinal, delta_text, scale):
    delta = Fraction(delta_text)
    require(window["ordinal"] == ordinal, "anchor ordinal")
    first = window["first_ordinal"]
    last = window["last_ordinal"]
    heights = window["heights"]
    require(first == ordinal - RADIUS and last == ordinal + RADIUS
            and len(heights) == last - first + 1
            and window["multiplicity_per_interval"] == 1, "complete counted window")
    require(heights[0][0] > 0 and all(lo <= hi for lo, hi in heights)
            and all(left[1] < right[0] for left, right in zip(heights, heights[1:])),
            "strictly ordered positive ordinates")
    distance_lower = {
        sign: window["euclidean_separation"][sign]["distance_interval"][0]
        for sign in ("+", "-")
    }
    require(all(Fraction(n, scale) > delta for n in distance_lower.values()),
            "both published distance lower endpoints strictly exceed delta")

    a_lo, a_hi = (Fraction(n, scale) for n in heights[0])
    b_lo, b_hi = (Fraction(n, scale) for n in heights[-1])
    quarter = Fraction(1, 4)
    q_lo = (b_lo**2 + quarter) / (a_hi**2 + quarter)
    q_hi = (b_hi**2 + quarter) / (a_lo**2 + quarter)
    require(1 < q_lo <= q_hi, "squared modulus ratio exceeds one")
    r_lo = sqrt_bracket(q_lo, 24)[0]
    r_hi = sqrt_bracket(q_hi, 24)[1]

    r_threshold = ((2 + delta) / (2 - delta))**2
    require(1 < r_lo <= r_hi and q_hi < r_threshold, "both tilts are excluded")
    threshold_atanh_lo, threshold_atanh_hi = atanh_bracket(delta / 2)
    log_threshold_lo = 4 * threshold_atanh_lo
    log_threshold_hi = 4 * threshold_atanh_hi
    # For Q = R_1^2, log(R_1) = atanh((Q-1)/(Q+1)).
    log_r_lo = atanh_bracket((q_lo - 1) / (q_lo + 1))[0]
    log_r_hi = atanh_bracket((q_hi - 1) / (q_hi + 1))[1]
    k_lo, k_hi = log_threshold_lo / log_r_hi, log_threshold_hi / log_r_lo
    integer_floor = k_lo.numerator // k_lo.denominator
    require(integer_floor < k_lo <= k_hi < integer_floor + 1,
            "real threshold lies strictly between successive integers")

    span_lo, span_hi = b_lo - a_hi, b_hi - a_lo
    return {
        "ordinal": ordinal,
        "primes": window["primes"],
        "endpoint_ordinals": [first, last],
        "endpoint_height_numerators": [heights[0], heights[-1]],
        "height_span_interval": outward(span_lo, span_hi, 15),
        "source_distance_lower_numerators": distance_lower,
        "delta": delta_text,
        "strict_R_threshold_exact": str(r_threshold),
        "strict_R_threshold_interval": outward(r_threshold, r_threshold, 15),
        "amplitude_R_interval": outward(r_lo, r_hi, 20),
        "power_R_interval": outward(q_lo, q_hi, 20),
        "amplitude_displacement_strict_upper": outward(
            0, (r_hi - 1) / 2, 15
        )[1],
        "power_displacement_strict_upper": outward(0, (q_hi - 1) / 2, 15)[1],
        "strict_abs_k_threshold_interval": outward(k_lo, k_hi, 6),
        "necessary_minimum_integer_abs_k": integer_floor + 1,
        "strict_log_lipschitz_threshold_interval_per_height": outward(
            log_threshold_lo / span_hi, log_threshold_hi / span_lo, 15
        ),
    }


def main():
    source_file = Path(__file__).with_name("ch39-actual-zero-phase-windows.json")
    data = source_file.read_bytes()
    require(sha256(data).hexdigest() == SOURCE_SHA, "fixed cab0a4d8 certificate")
    source = json.loads(data)
    scale = source["outward_denominator"]
    require(scale == 10**30 and source["maximum_window_radius"] == RADIUS,
            "height and distance units")
    report = {
        "source_commit": SOURCE_COMMIT,
        "source_certificate_sha256": SOURCE_SHA,
        "source_height_and_distance_denominator": scale,
        "source_window_radius_in_ordinals": RADIUS,
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "atanh_series_terms": TERMS,
        "results": [certify(window, ordinal, delta, scale)
                    for window, (ordinal, delta) in zip(source["results"], CASES, strict=True)],
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
