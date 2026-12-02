#!/usr/bin/env python3
"""Compose the certified exact-gauge windows and fixed-kernel flavor arcs."""

import json
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, floor
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
INPUTS = {
    "ch39-fixed-angle-top-exact-gauge-density.json":
        "b1be6ba210ac06a779be036f6d72889afe0261ebb476f9a673584c8f8bb90f9b",
    "ch39-frozen-two-prime-ckm-phase-arcs.json":
        "0188516e93e6ae0a282fa21fd118a9d8c8a553ac653e7bf7f83f460ae475a628",
    "ch39-frozen-kernel-wilson-density.json":
        "17eef961e9e6f8be715cf9a1d48d3b4bda26c859379c5bdc6b68d2da06c29534",
}
HAAR_SCALE = 10**30


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_input(name):
    data = (HERE / name).read_bytes()
    require(sha256(data).hexdigest() == INPUTS[name], f"changed published input: {name}")
    return json.loads(data)


def phase_width_bounds(case, atan_bounds, pi):
    a_in, b_in = map(F, case["inner_arc_rational_t"])
    a_out, b_out = map(F, case["outer_arc_rational_t"])
    require(0 < a_out < a_in < b_in < b_out < 1, "nested first-quadrant arcs")
    # Bound each endpoint separately, independently of the angle subtraction
    # formula used for the old-window density.
    low = atan_bounds(b_in, 24)[0] - atan_bounds(a_in, 24)[1]
    high = atan_bounds(b_out, 24)[1] - atan_bounds(a_out, 24)[0]
    require(0 < low < high, "strictly positive phase width")
    return low / pi[1], high / pi[0]


def ticks(bounds, scale):
    low, high = bounds
    return [floor(low * scale), ceil(high * scale)]


def abs_interval(interval):
    low, high = interval
    require(low <= high, "ordered signed interval")
    if low <= 0 <= high:
        return 0, max(-low, high)
    return sorted(map(abs, interval))


def separation(left, right):
    return max(left[0] - right[1], right[0] - left[1])


def main():
    gauge = read_input("ch39-fixed-angle-top-exact-gauge-density.json")
    arcs = read_input("ch39-frozen-two-prime-ckm-phase-arcs.json")
    density_path = HERE / "ch39-frozen-kernel-wilson-density.json"
    old_density = read_input(density_path.name)
    arithmetic = density_path.with_suffix(".py")
    require(sha256(arithmetic.read_bytes()).hexdigest() == old_density["source_sha256"],
            "published rational arithmetic source")
    rational = run_path(str(arithmetic))
    pi = rational["pi_bounds"]()
    atan_bounds = rational["atan_bounds"]

    top = gauge["top_input_interval"]
    stable = [tuple(map(F, row)) for row in gauge["first_clock_intervals"]]
    stable_length = sum(b - a for a, b in stable)
    require(top == ["0.8573", "0.8659"] and stable_length == F(49, 50),
            "fixed top interval and compact first-clock gate")
    angle_tick_scale = gauge["difference_and_angle_tick_denominator"]
    finite = gauge["ordinal_comparison"]
    prefix = finite["census_signed_nanoturn_ticks"]
    require(len(prefix) == 17, "complete published census candidate table")

    boxes = sorted(gauge["angle_boxes_both_signs"],
                   key=lambda row: F(row["absolute_nanoturns"][0]))
    low, middle = boxes
    windows = [tuple(map(F, row["absolute_nanoturns"])) for row in boxes]
    low_window, middle_window = windows
    require(0 < low_window[0] < low_window[1] < middle_window[0] < middle_window[1]
            < F("57.8"), "distinct boxes inside the census radius")
    reflected_lengths = [2 * (b - a) / 10**9 for a, b in windows]

    prefix_gap = min(
        separation(abs_interval(tuple(F(x, angle_tick_scale) for x in interval)), window)
        for interval in prefix.values()
        for window in windows
    )
    require(prefix_gap > 0, "all indexed census candidates miss both new windows")

    pairs = {(29, 443): ("middle", middle, reflected_lengths[1]),
             (31, 389): ("low", low, reflected_lengths[0])}
    old_cases = {tuple(case["pair"]): case for case in old_density["cases"]}
    require(len(arcs["cases"]) == len(pairs) == len(old_cases), "two fixed kernels")
    native_bounds = []
    output = []
    for case in arcs["cases"]:
        pair = tuple(case["pair"])
        branch, box, length = pairs.pop(pair)
        old = old_cases[pair]
        n = case["ordinal"]
        require(n == old["published_first_return_ordinal"]
                and case["arc_count"] == 1
                and case["inner_arc_rational_t"] == old["phase_inner_half_angle_chart"]
                and case["outer_arc_rational_t"] == old["phase_outer_half_angle_chart"],
                "same published fixed kernel and single flavor arc")

        d23 = box["endpoint_D23_ticks"]
        require(d23[top[0]][0] > 0 > d23[top[1]][1]
                and box["left_D12_ticks"][0] > 0 > box["right_D12_ticks"][1]
                and box["physical_D12_rate_upper_ticks"] < 0,
                "strict endpoint signs and unique D12 crossing")

        d_anchor = finite["published_trial_signed_nanoturn_ticks"][str(n)]
        anchor = abs_interval(tuple(F(x, angle_tick_scale) for x in d_anchor))
        require(all(separation(anchor, window) > 0 for window in windows),
                "calibration ordinal must miss both new windows")
        phase = phase_width_bounds(case, atan_bounds, pi)
        old_phase = old["phase_length_turns_ticks_1e21"]
        require(F(old_phase[0], 10**21) <= phase[0] <= phase[1]
                <= F(old_phase[1], 10**21), "old independent phase-width enclosure")

        native = tuple(stable_length * length * x for x in phase)
        union = tuple(stable_length * sum(reflected_lengths) * x for x in phase)
        native_bounds.append(native)
        output.append({
            "branch": branch,
            "pair": pair,
            "absolute_nanoturns": box["absolute_nanoturns"],
            "reflected_angle_length_turns": str(length),
            "gauge_scale_interval_gev": box["D12_root_scale_gev"],
            "phase_length_ticks_1e21": ticks(phase, 10**21),
            "native_haar_ticks": ticks(native, HAAR_SCALE),
            "both_windows_one_fixed_kernel_haar_ticks": ticks(union, HAAR_SCALE),
            "calibration_ordinal": n,
            "calibration_signed_nanoturn_ticks": d_anchor,
        })

    combined = [sum(row[column] for row in native_bounds) for column in range(2)]
    print(json.dumps({
        "input_sha256": INPUTS,
        "haar_tick_denominator": HAAR_SCALE,
        "top_input_interval": top,
        "first_clock_intervals": gauge["first_clock_intervals"],
        "first_clock_measure": str(stable_length),
        "native_disjoint_union_haar_ticks": ticks(combined, HAAR_SCALE),
        "cases": output,
        "finite_prefix_exclusion": {
            "height_cap": finite["height_cap"],
            "positive_zero_count_with_multiplicity": finite["prefix_count_with_multiplicity"],
            "census_radius_turns": "5.78e-8",
            "number_of_census_candidate_ordinals": len(prefix),
            "both_windows_angle_hit_count": 0,
            "gap_from_census_candidates_to_new_windows_nanoturns_at_least": str(prefix_gap),
            "angle_tick_denominator_per_nanoturn": angle_tick_scale,
        },
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
