#!/usr/bin/env python3
"""Replay the finite estimates for fixed-input outer-window density."""

import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCE = "ch39-outer-zeros-shared-low-energy-inputs.json"
SOURCE_SHA256 = "f52b55518149b58d1992bdb1a297b59e8d7cebf80cca6a4095f0250dd038b085"
SLOPE_LOWER = F("0.00426374")
SLOPE_UPPER = F("0.00432340")
GLOBAL_ERROR = F("1.2e-14")
ROOT_ERROR = F("3.01e-84")
ROOT_TIME_UPPER = F("26.9059547")
NANO = F(1, 10**9)


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def ball(q):
    return arb(q.numerator) / q.denominator


def tolerance_record(epsilon, angle_width, error):
    width = min(angle_width, 2 * (error + epsilon) / SLOPE_LOWER)
    return {
        "residual_tolerance": str(epsilon),
        "absolute_angle_diameter_upper_nanoturns": str(width),
        "haar_upper_all_stable_first_clocks": str(2 * NANO * width),
        "haar_upper_on_eta_1_over_50": str(F(23, 25) * 2 * NANO * width),
        "conditional_haar_upper_inside_stable_angle_box": str(width / angle_width),
    }


def main():
    ctx.prec, ctx.threads = 192, 1
    source = (HERE / SOURCE).read_bytes()
    require(sha256(source).hexdigest() == SOURCE_SHA256, "pinned Arb certificate")
    data = json.loads(source)
    scale = data["tick_denominator"]
    require(
        data["initial_g1_g2"] == ["0.467453", "0.63811"]
        and data["initial_g3_closed_interval"] == ["1.0553", "1.0613"]
        and data["initial_y_top_closed_interval"] == ["0.8573", "0.8659"]
        and data["physical_window_gev"] == [10**13, 10**15]
        and data["absolute_angle_closed_interval_nanoturns"] == ["93.3795", "93.4153"],
        "input and physical windows",
    )
    angle_lo, angle_hi = map(F, data["absolute_angle_closed_interval_nanoturns"])
    width = angle_hi - angle_lo
    whole = data["whole_rectangle"]
    m, upper = (F(tick, scale) for tick in whole["truncated_angle_derivative_ticks"])
    require(SLOPE_LOWER < m < upper < SLOPE_UPPER, "zero-layer derivative")
    require(F(whole["full_window_D12_rate_upper_ticks"], scale) < F("-0.85784"),
            "negative full D12 time derivative")
    require(whole["full_D12_faces_ticks"][0][0] > 0 > whole["full_D12_faces_ticks"][1][1],
            "root face signs")
    require(F(whole["full_root_time_ticks"][1], scale) < ROOT_TIME_UPPER, "late root bound")
    require(12 * F("1e-18") * (1000 - 1) < GLOBAL_ERROR, "global residual error")

    # Stop the Gronwall comparison at the largest possible root time.
    heat = data["heat_tail"]
    norm = max(heat["gauge_row_heat_coefficient_norm_upper"])
    require(heat["top_row_direct_forcing"] == 0 and norm == 3, "all projected rows")
    t = ball(ROOT_TIME_UPPER)
    a = arb((2 * 10**16 // 10**3)**2) * (-2 * t).exp()
    gap = ball(F("0.11999"))
    dirac = ball(F("4.1")) * (-(a - 5) * gap).exp()
    x = (-ball(F("0.99")) * a).exp()
    scalar = 8 * x * (1 + x*x) / (1 - x)**4
    require(a > ball(F("1705.47")) and scalar < dirac < ball(F("1e-88")), "root-time heat tails")
    error = 12 * norm * dirac * ((t / 4).exp() - 1)
    require(error < ball(ROOT_ERROR), "root-time residual error")

    require(2 * GLOBAL_ERROR / SLOPE_LOWER < F("5.63e-12"), "global angular resolution")
    require(2 * ROOT_ERROR / SLOPE_LOWER < F("1.413e-81"), "root-time angular resolution")
    require(4 * NANO * ROOT_ERROR / SLOPE_LOWER < F("2.826e-90"), "root-time Haar upper")
    endpoint_difference_lower = SLOPE_LOWER * width - 2 * ROOT_ERROR
    require(endpoint_difference_lower > F("0.00015264"), "full endpoint separation")

    # Transfer the two named endpoint signs to the entire stable clock box.
    require(data["contrast_initial_g3"] == "1.058303", "common strong input")
    low_ref, high_ref = "1665780304", "2852211511"
    low_angle = data["arithmetic"][low_ref]["signed_angle_nanoturn_ticks"]
    high_angle = data["arithmetic"][high_ref]["signed_angle_nanoturn_ticks"]
    require(low_angle[1] < 0 < high_angle[0], "opposite reference angle signs")
    low_abs_upper = F(-low_angle[0], scale)
    high_abs_lower = F(high_angle[0], scale)
    require(angle_lo < low_abs_upper < high_abs_lower < angle_hi, "interior reference angles")

    def residual_ticks(ordinal, top):
        return data["contrast"][ordinal]["endpoints"][top]["full_residual_ticks"]

    # Use rounded reference x values in the direction that enlarges each loss.
    positive = F(residual_ticks(low_ref, "0.8576")[0], scale) - (
        SLOPE_UPPER * (low_abs_upper - angle_lo) + 2 * GLOBAL_ERROR
    )
    negative = F(residual_ticks(high_ref, "0.8652")[1], scale) + (
        SLOPE_UPPER * (angle_hi - high_abs_lower) + 2 * GLOBAL_ERROR
    )
    require(positive > F("3.28e-6") and negative < F("-3.94e-6"), "uniform tunable-top signs")

    epsilons = tuple(map(F, ("0", "1e-12", "1e-9", "1e-6", "1e-5", "1e-4")))
    print(json.dumps({
        "input_certificate_sha256": SOURCE_SHA256,
        "truncated_angle_derivative_bounds": [str(m), str(upper)],
        "global_full_residual_error_upper": str(GLOBAL_ERROR),
        "root_time_full_residual_error_upper": str(ROOT_ERROR),
        "root_time_upper": str(ROOT_TIME_UPPER),
        "root_time_minimum_heat_parameter_lower": "1705.47",
        "full_residual_angle_endpoint_difference_lower": "0.00015264",
        "global_error_tolerance_bounds": [tolerance_record(e, width, GLOBAL_ERROR) for e in epsilons],
        "root_time_error_tolerance_bounds": [tolerance_record(e, width, ROOT_ERROR) for e in epsilons],
        "tunable_top_at_g3_1_058303": {
            "open_top_bracket": ["0.8576", "0.8652"],
            "uniform_residual_lower_at_left": "3.28e-6",
            "uniform_residual_upper_at_right": "-3.94e-6",
            "stable_angle_box_haar_area": str(2 * NANO * width),
            "eta_1_over_50_angle_box_haar_area": str(F(23, 25) * 2 * NANO * width),
        },
    }, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
