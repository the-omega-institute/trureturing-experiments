#!/usr/bin/env python3
"""Check the rational bounds for the common translation to nearest zeta zeros."""

import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SHELL = "ch39-common-three-height-shell.json"
SHELL_SHA256 = "2a9d1132c8f93ee661231fb513a84b2cea9076a3afb76538891bbc37208fa36f"
ANCHORS = ((9246927185, 29, 443), (17407131733, 31, 389))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def main():
    shell_bytes = (ROOT / SHELL).read_bytes()
    require(sha256(shell_bytes).hexdigest() == SHELL_SHA256, "pinned Arb input")
    shell = json.loads(shell_bytes)
    witness = shell["tolerance_witness"]
    center, half_step = (Fraction(witness[key]) for key in ("center_exact", "half_width_exact"))
    height_budget = Fraction(witness["max_height_rounding_error_exact"])
    weights = shell["path_counts"]
    rho = Fraction(shell["mass_ratio_target"])
    require(center == Fraction("1216.2192923") and half_step == Fraction("702.5938195")
            and height_budget == Fraction(1, 10**12) and weights == [6, 7, 6]
            and shell["m"] == 1 and shell["strength_squared_exact"] == "1/24"
            and rho == Fraction(1, 2500), "original common shell and tolerance witness")

    m, q = 10**15, 10**14
    w = Fraction(1, 10**13)
    log_two_lower = Fraction(693, 1000)
    two_pi_upper = Fraction(44, 7)
    # The first three positive terms of the log(2) series are enough.
    require(2 * sum(Fraction(1, k * 3**k) for k in (1, 3, 5)) > log_two_lower,
            "log(2) lower bound")
    # For t >= N = 2**(2**m), log(t) > 2**(m-1) and log(log(t)) > Y.
    # Keep the smaller integer lower bound on log(t) to evaluate the count.
    log_t_lower = 2**60
    y = (m - 1) * log_two_lower
    require(m - 1 > 60 and log_two_lower > Fraction(1, 2)
            and log_t_lower > 2465 * 3 and y > 26, "count theorem height range")
    require(60 * Fraction("0.285") > Fraction(21, 2) and 2**21 > 1400**2,
            "power in the Simonič correction")
    a = Fraction(19, 25)
    require(Fraction("0.759282") + Fraction("20.1911") / (1400 * 26) < a,
            "Simonič coefficient upper bound")
    require(0 < w < 1 and two_pi_upper < 7
            and sum(Fraction(2**k, f) for k, f in enumerate((1, 1, 2, 6, 24, 120))) > 7,
            "unit interval and log(2*pi) < 2")
    main_coefficient = w / two_pi_upper
    net_coefficient = main_coefficient - 2 * a / y
    additive_loss = 2 * main_coefficient + a / y + 1
    require(net_coefficient > 0, "positive coefficient of log(t)")
    lower_count = log_t_lower * net_coefficient - additive_loss
    require(lower_count > 15812, "strict open-interval count bound")

    # The Q-by-Q partition gives one common multiplier 1 <= j <= Q**2.
    # L_i > 1 lets us compare both total errors in units of L_i.
    return_error = two_pi_upper / q
    require(center - half_step > w and half_step > 2 * w,
            "targets and both neighboring intervals above N, with disjoint rounding ranges")
    scale = shell["bounds_denominator"]
    angle_box = [tuple(map(Fraction, walls)) for walls in shell["angle_box_closed"]]
    results = []
    for (ordinal, p, prime_q), row in zip(ANCHORS, witness["rounding_enclosure"], strict=True):
        # log(q/p) > 2 (q-p)/(q+p), the first term of its positive series.
        require(Fraction(2 * (prime_q - p), prime_q + p) > 1, "L_i > 1")
        require(return_error + w < height_budget, "translation plus rounding fits Arb rectangle")
        require(row["ordinal"] == ordinal and 0 < row["J"][0], "anchor and positive orientation")
        angular_margin = min(
            min(Fraction(lo, scale) - wall_lo, wall_hi - Fraction(hi, scale))
            for (lo, hi), (wall_lo, wall_hi) in zip(row["angles"], angle_box, strict=True)
        )
        mass_lo, mass_hi = (Fraction(v, scale) for v in row["relative_mass_ratio_error"])
        require(angular_margin > 0 and Fraction(-1, 100) < mass_lo <= mass_hi < Fraction(1, 100),
                "strict CKM and mass-ratio tolerance")
        results.append({
            "ordinal": ordinal,
            "primes": [p, prime_q],
            "angle_intervals": row["angles"],
            "J_interval": row["J"],
            "relative_mass_ratio_error_interval": row["relative_mass_ratio_error"],
        })

    print(json.dumps({
        "anchor_readout": results,
        "readout_denominator": scale,
        "path_counts": weights,
        "strength_squared": shell["strength_squared_exact"],
        "mass_ratio_target": str(rho),
        "center": witness["center_exact"],
        "half_step": witness["half_width_exact"],
        "base_N": {"form": "2^(2^m)", "m": m},
        "partition_side_Q": q,
        "multiplier_range_inclusive": [1, q**2],
        "open_interval_width": str(w),
        "log_log_t_lower": str(y),
        "log_t_lower": log_t_lower,
        "net_log_t_coefficient": str(net_coefficient),
        "additive_loss_upper": str(additive_loss),
        "open_interval_count_strict_lower": str(lower_count),
        "open_interval_count_integer_minimum": lower_count // 1 + 1,
        "phase_return_error_upper": str(return_error),
        "total_error_over_frequency_upper": str(return_error + w),
        "rectangle_radius_over_frequency": str(height_budget),
        "continuous_certificate_sha256": SHELL_SHA256,
    }, indent=2))


if __name__ == "__main__":
    main()
