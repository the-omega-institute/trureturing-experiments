"""Exact weight interval at the decoded three-public endpoint of #3701."""

import json
from fractions import Fraction as Q
from hashlib import sha256
from math import comb
from pathlib import Path
from runpy import run_path

BASELINE = Path(__file__).with_name("arbitrary-encoder-weights.py")
baseline = run_path(str(BASELINE))
C, H, SINGLET = (baseline[key] for key in ("C", "H", "SINGLET"))
BASE_FLOOR, RATIO_MIN = (baseline[key] for key in ("P_MAX", "R_MIN"))
f = baseline["f"]

START = Q(12, 25)
COMPLEMENT_CEILING = Q(479, 1000)
CEILING = Q(12019, 25000)
FLOOR = Q(14061, 100000)
STRIP = Q(179, 1000), Q(203, 1000)
EPSILON = Q(1, 400)
ALPHA = Q(1, 30) - Q(30, 4096)
BETA = Q(66, 4096) - Q(1, 66)
TAU, OMEGA = Q(16, 17) * ALPHA**2, 4 * BETA**2
M = sum(h * h for h in H) * Q(1, 4)
W = [Q(1, h) - h / M for h in H]
INVERSE_BASELINE = sum(w * w for w in W) / 4


def endpoint():
    canonical_bytes = BASELINE.with_suffix(".json").read_bytes()
    canonical = json.loads(canonical_bytes)
    assert baseline["verify_endpoint"]() == canonical["endpoint"]
    assert baseline["verify_r451"](SINGLET) == canonical["r451"]
    choi = baseline["payload_choi"](baseline["calibrated_bell_columns"]())
    block = [[choi[5 * i][5 * j] for j in range(4)] for i in range(4)]
    moment = sum(W[i] * block[i][j] * W[j] for i in range(4) for j in range(4))
    assert block[0][0] == SINGLET and moment == Q(1459489, 4572057600)
    assert moment - INVERSE_BASELINE == Q(6640929, 41656524800)
    return moment, {
        "canonical_match": canonical["endpoint"],
        "canonical_json_sha256": sha256(canonical_bytes).hexdigest(),
        "principal_bell_block_times_328": [[int(328 * entry) for entry in row] for row in block],
        "inverse_baseline": str(INVERSE_BASELINE),
        "inverse_moment": str(moment),
        "inverse_excess": str(moment - INVERSE_BASELINE),
    }


def inverse_deficit(weight):
    return Q(734**2, 3362 * 4096) * max(4 * weight - 1, 0) / (4096 - 2936 * weight)


def gap_polynomials(v, r, moment, case):
    """Evaluate the cleared numerator and denominator at fixed v.

    The base and low-return cases have degree bounds (4, 2) in r. For
    high return, multiply through by (1-4r)^2 on the strip. This adds
    two to each degree bound and keeps the clearing factor positive.
    """
    u, d = 1 - v - r, 1 - 2 * v
    y = SINGLET - f(v) / 4
    lower = r * (moment - INVERSE_BASELINE + inverse_deficit(v))
    lower += (u - r) * (TAU * (y - r) - OMEGA * (1 - u))
    denominator = 432 + 3729 * d - 799 * (4 * u * y - (4 * u - 1) * r)
    scale = Q(1)
    if case == "low_return":
        lower += (u - r) * TAU * EPSILON
    elif case == "high_return":
        cutoff = 1 - 4 * r
        scale = cutoff**2
        # This polynomial is (1-4r)^2 times the excess decoder trace e(r).
        trace_excess = ((16 * r * (1 - 4 * C * r) - 4 * cutoff)
                        * (r - EPSILON) * cutoff - 64 * r**2 * (1 - C) * EPSILON)
        denominator = scale * denominator - Q(799, 4) * trace_excess
    numerator = (lower - d / 900) * denominator + d**2 * scale
    return numerator, denominator


def bernstein_minimum(samples):
    """Convert exact samples at z=i/n of a degree <= n polynomial."""
    n = len(samples) - 1
    powers = [Q(0)] * (n + 1)
    term = [Q(1)]
    for order in range(n + 1):
        # Newton's term is binom(n*z, order) times the forward difference.
        for index, coefficient in enumerate(term):
            powers[index] += samples[0] * coefficient
        if order < n:
            samples = [right - left for left, right in zip(samples, samples[1:])]
            next_term = [Q(0)] * (order + 2)
            for index, coefficient in enumerate(term):
                next_term[index] -= order * coefficient / (order + 1)
                next_term[index + 1] += n * coefficient / (order + 1)
            term = next_term
    return min(
        sum(powers[j] * Q(comb(i, j), comb(n, j)) for j in range(i + 1))
        for i in range(n + 1)
    )


def certify(v, moment, case, lo, hi):
    assert BASE_FLOOR <= lo < hi <= (1 - v) / 2
    if case == "high_return":
        assert STRIP[0] <= lo < hi <= STRIP[1] < Q(1, 4)
    degrees = (6, 4) if case == "high_return" else (4, 2)
    cells = 16
    width = (hi - lo) / cells
    minima = []
    for index, degree in enumerate(degrees):
        minima.append(min(
            bernstein_minimum([
                gap_polynomials(v, lo + width * (cell + Q(i, degree)), moment, case)[index]
                for i in range(degree + 1)
            ])
            for cell in range(cells)
        ))
    assert min(minima) > 0
    left_num, left_den = gap_polynomials(v, lo, moment, case)
    right_num, right_den = gap_polynomials(v, hi, moment, case)
    return {
        "v": str(v),
        "closed_interval": [str(lo), str(hi)],
        "degree_bounds": list(degrees),
        "cells": cells,
        "numerator_bernstein_minimum": str(minima[0]),
        "denominator_bernstein_minimum": str(minima[1]),
        "gap_at_left": str(left_num / left_den),
        "gap_at_right": str(right_num / right_den),
    }


def monotonicity():
    def y(v):
        return SINGLET - f(v) / 4

    assert Q(1, 4) < y(COMPLEMENT_CEILING) < y(Q(1, 2)) < Q(13, 50)
    assert (1 - Q(1, 2)) / 2 == Q(1, 4)
    assert 1 - COMPLEMENT_CEILING - BASE_FLOOR < Q(39, 100)
    assert f(4 * STRIP[1]) > Q(1, 2) and f(4 * STRIP[0]) < 4 * STRIP[0]
    assert (32 * STRIP[1] - 4) * STRIP[1] < Q(3, 5)
    constant = 432 - 799 * (Q(13, 50) + Q(14, 25) * (Q(13, 50) - BASE_FLOOR) + Q(3, 20))
    assert constant > 50
    assert -7458 + 4 * 799 * Q(13, 50) < 0
    assert TAU * (1 - C) / 4 > OMEGA
    assert TAU * (Q(13, 50) + EPSILON) < Q(1, 5000)
    max_d = 1 - 2 * COMPLEMENT_CEILING
    d_over_den = max_d / (constant + 3729 * max_d)
    derivative = Q(2, 900) - 4 * d_over_den - Q(1, 5000)
    assert derivative > Q(1, 1000)
    return {
        "v_range": [str(COMPLEMENT_CEILING), "1/2"],
        "denominator_gt": f"{constant} + 3729 d",
        "d_over_denominator_upper": str(d_over_den),
        "gap_derivative_lower_bound": str(derivative),
    }


def floor_test(p, cap):
    low_plane, high_plane = (baseline[key] for key in ("LOW_PLANE", "HIGH_PLANE"))
    rho = (1 - p - cap) / cap
    assert RATIO_MIN < rho <= 1 and 0 < p < Q(1, 5)
    assert 1 - 2 * Q(1, 4) * p - 6 * Q(1, 16) * p**2 > 0
    low = low_plane[0] + low_plane[2] * p
    high = high_plane[0] + high_plane[2] * p
    slope = (high - low) / (1 - RATIO_MIN)
    intercept = high - slope
    derivative = ((slope - intercept / rho**2) / (1 - p) - 1) / 4
    assert intercept < 0 and derivative < 0
    upper = (
        p + (1 - rho) / 4 + (intercept + slope * rho) / (4 * (1 - p - cap))
        + p**2 / ((1 - p) * (1 + rho)) - p**3 * rho**2 / ((1 - p) * (1 + rho)**3)
        - 2 * p**4 * rho**3 / ((1 - p) * (1 + rho)**5)
    )
    assert SINGLET > upper
    return {
        "p": str(p),
        "cap": str(cap),
        "ratio_minimum": str(rho),
        "ratio_derivative_upper": str(derivative),
        "target_return_gap": str(SINGLET - upper),
    }


def scalar_controls(moment):
    old_weights = [Q(3, 20), Q(37, 100), START]
    old_returns = [old_weights[0], SINGLET - old_weights[0] - f(START) / 4, f(START) / 4]
    old_inverse = [Q(102, 10**6), Q(71, 10**6), moment - Q(173, 10**6)]
    num, den = gap_polynomials(START, old_weights[0], moment, "base")
    old_gap = num / den
    assert old_gap > Q(6, 10**7)
    old_slacks = []
    old_total = sum(p * q for p, q in zip(old_weights, old_inverse))
    for p, x, q in zip(old_weights, old_returns, old_inverse):
        assert 0 < x <= min(p, f(p) / 4)
        assert 0 < q <= min(INVERSE_BASELINE - inverse_deficit(p), (ALPHA + BETA)**2 * p)
        assert q >= Q(10, 11) * ALPHA**2 * x - 11 * BETA**2 * p
        d = 1 - 2 * p
        slack = d / 900 - d**2 / (432 + 3729 * d) - old_total + p * q
        assert slack > 0
        old_slacks.append(str(slack))

    weights = [Q(19, 100), Q(33, 100), START]
    returns = [Q(189, 1000), SINGLET - Q(189, 1000) - f(START) / 4, f(START) / 4]
    inverse = [Q(129, 10**6), Q(44, 10**6), moment - Q(173, 10**6)]
    triplets = [Q(7, 100), Q(57, 328) - Q(12, 100), Q(1, 20)]
    gamma = [Q(25651121, 27225000), 16 * weights[1] * returns[1]]
    gamma.append(4 - sum(gamma))
    assert sum(returns) == SINGLET and sum(inverse) == moment and sum(triplets) == Q(57, 328)
    weighted_inverse = sum(p * q for p, q in zip(weights, inverse))
    cross_terms, slacks = [], []
    for p, x, q, z, g in zip(weights, returns, inverse, triplets, gamma):
        cross = (q - ALPHA**2 * x - BETA**2 * z) / (2 * ALPHA * BETA)
        assert 0 < x <= min(p, f(p) / 4) and 0 < z <= min(p, (1 - p) / 4)
        assert x * z > cross**2 and 0 < q <= min(INVERSE_BASELINE - inverse_deficit(p), (ALPHA + BETA)**2 * p)
        assert max(4 * x, 16 * p * x) <= g <= min(4, 16 * p)
        d = 1 - 2 * p
        denom = 432 + 3729 * d - Q(799, 4) * (4 - g)
        assert denom > 0
        slack = d / 900 - d**2 / denom - weighted_inverse + p * q
        assert slack > Q(4, 10**7)
        cross_terms.append(cross)
        slacks.append(str(slack))
    assert sum(cross_terms) == Q(23, 328)
    assert inverse[1] >= TAU * returns[1] - OMEGA * (1 - weights[1])
    p = weights[0]
    t = f(4 * p)
    k = (1 - t) / (t * (1 - 4 * C * p))
    assert gamma[0] == 16 * p * ((1 + k) * returns[0] - k * p) / t
    return {
        "old_profile": list(map(str, old_weights)),
        "old_opposite_slacks": old_slacks,
        "new_exclusion_at_old_profile": str(old_gap),
        "surviving_profile": list(map(str, weights)),
        "surviving_opposite_slacks": slacks,
        "surviving_choi_cross_terms": list(map(str, cross_terms)),
    }


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    moment, target = endpoint()
    assert INVERSE_BASELINE < moment
    monotone = monotonicity()
    certificates = {}
    for name, ceiling, left, right in (
        ("R456", Q(601, 1250), Q(3, 20), Q(23, 100)),
        ("refined", CEILING, Q(39, 250), Q(113, 500)),
    ):
        certificates[name] = {
            "left": certify(ceiling, moment, "base", BASE_FLOOR, STRIP[0]),
            "right": certify(ceiling, moment, "base", STRIP[1], (1 - ceiling) / 2),
            "low_return": certify(ceiling, moment, "low_return", *STRIP),
            "high_return": certify(ceiling, moment, "high_return", *STRIP),
            "tail_left": certify(START, moment, "base", BASE_FLOOR, left),
            "tail_right": certify(START, moment, "base", right, (1 - START) / 2),
        }

    assert 2 * FLOOR + CEILING < 1
    certificates["refined"]["small_weight_complement"] = certify(
        COMPLEMENT_CEILING, moment, "base", BASE_FLOOR, FLOOR
    )
    original_floor = floor_test(Q(281, 2000), Q(601, 1250))
    refined_floor = floor_test(FLOOR, COMPLEMENT_CEILING)
    assert Q(original_floor["target_return_gap"]) > Q(4, 100000)
    assert Q(refined_floor["target_return_gap"]) > Q(9, 10**6)

    middle_lo = 1 - CEILING - Q(113, 500)
    middle_hi = 1 - START - Q(39, 250)
    assert middle_lo == Q(7331, 25000) and middle_hi == Q(91, 250)
    assert 16 * FLOOR > 2 and 16 * middle_lo > 4 and 16 * START > 7
    receipt = {
        "endpoint": target,
        "monotonicity": monotone,
        "certificates": certificates,
        "floor": {"R456": original_floor, "refined": refined_floor},
        "controls": scalar_controls(moment),
    }
    print(json.dumps(receipt, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
