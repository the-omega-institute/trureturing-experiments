#!/usr/bin/env python3
"""Certify fixed actual outer Wilson angles in the two-mass gauge flow."""

import json
import sys
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
FLOW = "ch39-fixed-angle-top-exact-gauge-density.py"
WITNESSES = "ch39-six-actual-gauge-flavor-closure.json"
SOURCES = {
    FLOW: "41e4efd3fbcde6a973b2000cd29f83e614a323187b6ce0e5c3a9fd8174465761",
    WITNESSES: "6cd72f20609ae46d88f0e8d23a45348799585b1fcac3a2524bf893ccefffd9f9",
}
ORDINALS = (2852211511, 1665780304)
CENTER = F("26.90320645")
TIGHT_TOP = ("0.86198", "0.86213")
INNER_BAND = ("93.405", "93.423")
HEAT_ERROR = F("1e-17")
TIME_TICKS = 10**9
GAP_TICKS = 10**12
CLOCK_TICKS = 10**15


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def source(name):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], f"source digest: {name}")
    return path


def absolute_angle(flow, lo, hi):
    require(0 < lo and hi < ball("93.45"), "outer absolute angle domain")
    factor = flow.kk // flow.mu0
    return tuple(
        ((arb(m)/flow.mu0)**2 + 2*(q*factor*lo/10**9)**2).union(
         (arb(m)/flow.mu0)**2 + 2*(q*factor*hi/10**9)**2)
        for q, _, _, _, m in flow.fields
    )


def clocks(fixed, row, eta):
    ordinal = row["ordinal"]
    spec = {entry[0]: entry for entry in fixed["ZEROS"]}[ordinal]
    _, lift, endpoints, u_bounds, d_bounds, stability = spec
    recorded = row["zero"]
    outer_left, outer_right = map(arb, endpoints)
    require(outer_left.is_exact() and outer_right.is_exact(), "exact outer dyadics")
    counts = (outer_left.zeta_nzeros(), outer_right.zeta_nzeros())
    require(all(n.is_exact() for n in counts) and counts == (ordinal-1, ordinal),
            f"full strip zero count for {ordinal}")
    left, right = (arb(str(m)) * arb(2)**e for m, e in recorded["inner"])
    require(left.is_exact() and right.is_exact() and outer_left < left < right < outer_right,
            f"inner dyadic containment for {ordinal}")
    signs = [fixed["hardy_sign"](x) for x in (left, right)]
    require(signs == recorded["hardy_signs"] and signs[0] == -signs[1],
            f"inner Hardy sign change for {ordinal}")

    height = left.union(right)
    a, b, c = ((1-arb(j)/1734).acos() for j in (244, 724, 804))
    first = (b-a)*height/(2*arb.pi())
    first_lift = first.floor().unique_fmpz()
    require(first_lift is not None, "unique first-clock integer lift")
    u, d = first-int(first_lift), lift-(c-b)*height/(2*arb.pi())
    require(ball(u_bounds[0]) < u < ball(u_bounds[1]) and
            ball(d_bounds[0]) < d < ball(d_bounds[1]) and abs(d) < ball("0.5"),
            f"directed clocks at {ordinal}")
    require(ball(stability) > eta and all(abs(u-wall) > ball(stability)
                                         for wall in (0, arb(1)/2, 1)),
            f"stable first clock at {ordinal}")
    return height, u, d, {"height_dyadics": recorded["inner"], "strip_counts": [ordinal-1, ordinal],
                          "inner_hardy_signs": signs}


def main():
    ctx.prec, ctx.threads = 160, 1
    prior = run_path(str(source(FLOW)))
    with redirect_stdout(sys.stderr):
        flow, fixed = prior["setup"]()

    # Revalidate the same spectral tail constants on the enlarged angle domain.
    shift = max(abs(q) for q, *_ in flow.fields) * arb(2).sqrt() * ball(F("93.45")/10**9)
    half_gap = ball("0.12").sqrt()
    require(shift < half_gap and (half_gap-shift)**2 > ball("0.11999")
            and shift < 1 and (1-shift)**2 > ball("0.99"), "outer spectral tail domain")
    flow.eps += 1000 * ball(HEAT_ERROR)
    data = json.loads(source(WITNESSES).read_text(encoding="utf-8"))
    witnesses = {r["ordinal"]: r for r in data["outer_rows"]}
    top = prior["TOP"]
    eta = prior["ETA"]
    ticks = prior["ticks"]

    def integrate(masses, low, high=None):
        initial = ball(low) if high is None else ball(low).union(ball(high))
        return prior["evolve"](flow, masses, initial, CENTER)

    def record(result):
        root, gap, left, right, slope = result
        return {
            "D12_root_time_ticks": ticks(root, TIME_TICKS),
            "D12_root_scale_gev": ticks(flow.mu0*root.exp(), 1),
            "D23_at_D12_root_ticks": ticks(gap, GAP_TICKS),
            "left_D12_ticks": ticks(left, GAP_TICKS),
            "right_D12_ticks": ticks(right, GAP_TICKS),
            "physical_D12_rate_upper_ticks": ticks(slope, TIME_TICKS)[1],
        }

    def endpoint_test(masses, bounds, signs):
        endpoints = tuple(integrate(masses, y) for y in bounds)
        require(all(s*r[1] > 0 for s, r in zip(signs, endpoints, strict=True)),
                f"strict endpoint signs {bounds}: {[r[1] for r in endpoints]}")
        return {y: record(r) for y, r in zip(bounds, endpoints, strict=True)}

    actual = {}
    for n in ORDINALS:
        height, u, d, arithmetic = clocks(fixed, witnesses[n], ball(eta))
        absolute = abs(d)*10**9
        masses = absolute_angle(flow, absolute.lower(), absolute.upper())
        arithmetic.update(height_ticks=ticks(height, CLOCK_TICKS),
                          first_clock_ticks=ticks(u, CLOCK_TICKS),
                          signed_nanoturns_ticks=ticks(d*10**9, CLOCK_TICKS))
        actual[n] = {
            "arithmetic": arithmetic,
            "top_endpoints": endpoint_test(masses, top, (1, -1) if n == ORDINALS[0] else (-1, -1)),
        }
        if n == ORDINALS[0]:
            actual[n]["whole_top_box"] = record(integrate(masses, *top))
            actual[n]["isolating_top_endpoints"] = endpoint_test(masses, TIGHT_TOP, (1, -1))
            actual[n]["isolating_top_box"] = record(integrate(masses, *TIGHT_TOP))
        else:
            lo, hi = map(F, top)
            edges = [lo+(hi-lo)*j/4 for j in range(5)]
            cells = []
            for left, right in zip(edges[:-1], edges[1:], strict=True):
                result = integrate(masses, left, right)
                require(result[1] < 0, f"uniform negative residual on [{left}, {right}]: {result[1]}")
                cells.append({"top": [str(left), str(right)], **record(result)})
            actual[n]["negative_top_cells"] = cells
        print(f"certified actual ordinal {n}", file=sys.stderr, flush=True)

    lo, hi = map(F, INNER_BAND)
    angle_edges = [lo+(hi-lo)*j/6 for j in range(7)]
    band_cells = []
    for left, right in zip(angle_edges[:-1], angle_edges[1:], strict=True):
        masses = absolute_angle(flow, ball(left), ball(right))
        band_cells.append({
            "absolute_nanoturns": [str(left), str(right)],
            "whole_top_box": record(integrate(masses, *top)),
            "top_endpoints": endpoint_test(masses, top, (1, -1)),
        })
    print("certified common angle band", file=sys.stderr, flush=True)
    print(json.dumps({
        "sources": SOURCES,
        "clock_and_height_tick_denominator": CLOCK_TICKS,
        "gap_tick_denominator": GAP_TICKS,
        "time_and_rate_tick_denominator": TIME_TICKS,
        "time_center": "26.90320645",
        "time_face_half_width": str(prior["HALF_WIDTH"]),
        "maximum_step": str(prior["STEP"]),
        "top_input_interval": top,
        "first_clock_intervals": [["0.005", "0.495"], ["0.505", "0.995"]],
        "physical_window_gev": prior["MU"],
        "finite_grid_heat_tolerance": str(HEAT_ERROR),
        "actual_zeros": actual,
        "common_angle_band_both_signs": INNER_BAND,
        "common_angle_cells": band_cells,
        "common_band_haar_area": str(2*(hi-lo)*(1-4*eta)/10**9),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
