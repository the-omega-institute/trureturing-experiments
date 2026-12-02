#!/usr/bin/env python3
"""Certify exact matching at fixed Wilson angle by varying the top input."""

import json
import sys
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
FLOW = "ch39-two-fixed-mass-all-scale-low-angle.py"
FLOW_SHA = "d267256f805c36ec84c877605cd223679d4714fb625c38588bb995b00f0a85a3"
CENSUS_REPLAY = "ch39-two-fixed-mass-hundred-million-scale-minimax.py"
CENSUS_REPLAY_SHA = "a856d3aa13a03d85c6fd6e1871e9a2de45979563c64d36f1e4081832632f59ec"
TRIAL = "ch39-routed-actual-zero-trial.json"
TRIAL_SHA = "4c66cd2956ebead7161af20a075bb2e9faff4087c7fdd00e276e6d6b54cd9870"
TOP = ("0.8573", "0.8659")
ANGLE_SCALE = 10**9
STEP = F(1, 256)
ETA = F("0.005")
MU = (10**13, 10**15)
# Absolute angles in nan turns, dyadic subdivision count, common sampling time.
BOXES = (
    (("2.235", "2.236"), 4, "26.62457"),
    (("6.824", "6.826"), 4, "26.65081"),
)
HALF_WIDTH = F("0.0003")


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def source_path(name, digest):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == digest, f"fixed source digest: {name}")
    return path


def setup():
    source = run_path(str(source_path(FLOW, FLOW_SHA)))
    prior, fixed, group = (source["load"](source[key]) for key in ("PRIOR", "FIXED", "GROUP"))
    flow = source["make_flow"](prior, fixed, group)
    require(prior["TOP"] == TOP, "original top band")
    require(fixed["ROWS"][3:] == ((1, -1, 0), (0, 1, -1)), "signed difference rows")
    require(sum(w*c*n for _, w, c, n, _ in flow.fields) == 168, "scalar component count")
    require(flow.end.overlaps((arb(MU[1])/flow.mu0).log()), "physical window end")

    # Extend the inherited untwisted heat bounds to both signs of every box.
    shift = max(abs(q) for q, *_ in flow.fields) * arb(2).sqrt() * ball(F("6.833")/ANGLE_SCALE)
    half_gap = ball("0.12").sqrt()
    require(shift < min(arb(1), half_gap)
            and (half_gap-shift)**2 > ball("0.11999")
            and (1-shift)**2 > ball("0.99"), "spectral bounds for the enlarged angle domain")

    # Directly bound the heat-weight coefficients for the seven scalar rows
    # and five Dirac towers on the same tube A_i > 10.
    dot = prior["dot"]
    pi = arb.pi()
    dirac = tuple(group["dirac_group"]((field[:3],)) for field in flow.fields[:5])
    for row, coefficients in zip(fixed["ROWS"], flow.coeffs, strict=True):
        scalar_norm = sum(abs(beta) + sum(map(abs, matrix))/10
                          for beta, matrix in coefficients[1:])
        dirac_norm = sum(abs(ball(dot(row, beta)))/(2*pi)
                         + sum(abs(ball(dot(row, col))) for col in zip(*matrix, strict=True))/(80*pi**2)
                         for beta, matrix in dirac)
        require(scalar_norm + dirac_norm < 1000, "heat-weight coefficient sum")
    return flow, fixed


def evolve(flow, masses, top, center):
    state = (*flow.initial[:-1], 2*top.log())
    origin, center_time = arb(0), ball(center)
    physical_start = (arb(MU[0])/flow.mu0).log()
    root_lo, root_hi = ball(center-HALF_WIDTH), ball(center+HALF_WIDTH)
    require(physical_start < root_lo < center_time < root_hi < flow.end, "physical root bracket")
    root_window = root_lo.union(root_hi)
    disturbance = arb(0, flow.eps.abs_upper())
    rates = None
    physical_rate12 = None
    step = ball(STEP)

    for start, stop in ((origin, center_time), (center_time, flow.end)):
        count = int(((stop-start)/step).floor().unique_fmpz())
        for index in range(count+1):
            t = start+index*step
            h = step if index < count else stop-t
            require(0 < h <= step, "positive full or final step")
            span = t.union(t+h)
            tube = tuple(x+arb(0, flow.pad) for x in state)
            require(all(a > 10 for a in tube[:3]) and tube[-1] < 0, "physical ODE tube")
            speed, _, third = flow.derivatives(span, tube, masses, 2)
            require(all(h*(abs(v)+flow.eps) < flow.pad for v in speed), "first-exit tube")
            difference_rates = tuple(v+disturbance for v in speed[3:5])
            if not span < physical_start:
                require(difference_rates[0] < 0, "strict full-window D12 monotonicity")
                upper = difference_rates[0].upper()
                physical_rate12 = upper if physical_rate12 is None else max(physical_rate12, upper)
            if span.overlaps(root_window):
                rates = (difference_rates if rates is None else
                         tuple(a.union(b) for a, b in zip(rates, difference_rates, strict=True)))
            first, second = flow.derivatives(t, state, masses, 1)
            remainder = arb(0, (flow.eps*h*(h/4).exp()).abs_upper())
            state = tuple(x+h*(v+h*(a/2+h*j/6))+remainder
                          for x, v, a, j in zip(state, first, second, third, strict=True))
        if start == origin:
            center_d12, center_d23 = state[3:5]

    require(rates is not None and physical_rate12 is not None, "covered root and physical window")
    rate12, rate23 = rates
    require(rate12 < 0, "strict root-window D12 monotonicity")
    half = ball(HALF_WIDTH)
    left, right = center_d12-half*rate12, center_d12+half*rate12
    require(left > 0 > right, f"D12 bracket at {center}: {left}, {right}")
    root = center_time-center_d12/rate12
    gap = center_d23-center_d12*(rate23/rate12)
    return root, gap, left, right, physical_rate12


def merged(left, right):
    return tuple(a.union(b) for a, b in zip(left, right, strict=True))


def certify(flow, bounds, count, center):
    lo, hi = map(F, bounds)
    require(0 < lo < hi <= F("6.833"), "angle domain")
    edges = tuple(lo+(hi-lo)*j/count for j in range(count+1))
    endpoints = tuple(map(ball, TOP))
    top_cases = (endpoints[0].union(endpoints[1]), *endpoints)
    aggregate = [None]*len(top_cases)
    cells = []
    for left, right in zip(edges[:-1], edges[1:], strict=True):
        masses = tuple(
            ball(F(m*m, flow.mu0**2)+2*(q*(flow.kk//flow.mu0)*left/ANGLE_SCALE)**2).union(
                ball(F(m*m, flow.mu0**2)+2*(q*(flow.kk//flow.mu0)*right/ANGLE_SCALE)**2))
            for q, _, _, _, m in flow.fields
        )
        margins = []
        for j, top in enumerate(top_cases):
            result = evolve(flow, masses, top, F(center))
            aggregate[j] = result if aggregate[j] is None else merged(aggregate[j], result)
            margins.append(result[1])
        require(margins[1] > 0 > margins[2], f"strict top endpoint signs in [{left}, {right}]")
        cells.append({
            "absolute_nanoturns": list(map(str, (left, right))),
            "endpoint_D23_ticks": [ticks(gap, 10**10) for gap in margins[1:]],
        })
        print(f"certified cell {left} to {right}", file=sys.stderr, flush=True)

    common, lower_top, upper_top = aggregate
    require(lower_top[1] > 0 > upper_top[1],
            f"strict opposite signs {bounds}: {lower_top[1]}, {upper_top[1]}")
    root, _, time_left, time_right, rate_upper = common
    return {
        "absolute_nanoturns": bounds,
        "sampling_time": center,
        "time_face_half_width": str(HALF_WIDTH),
        "D12_root_time_ticks": ticks(root, 10**8),
        "D12_root_scale_gev": ticks(flow.mu0 * root.exp(), 1),
        "left_D12_ticks": ticks(time_left, 10**10),
        "right_D12_ticks": ticks(time_right, 10**10),
        "physical_D12_rate_upper_ticks": ticks(rate_upper, 10**8)[1],
        "endpoint_D23_ticks": {y: ticks(row[1], 10**10)
                              for y, row in zip(TOP, (lower_top, upper_top), strict=True)},
        "cells": cells,
    }


def ticks(value, scale):
    scaled = value * scale
    return [
        int(scaled.lower().floor().unique_fmpz()),
        int(scaled.upper().ceil().unique_fmpz()),
    ]


def outside_boxes(d):
    angle = abs(d) * ANGLE_SCALE
    return all(angle < ball(lo) or angle > ball(hi) for (lo, hi), *_ in BOXES)


def compare_ordinals(fixed):
    census = run_path(str(source_path(CENSUS_REPLAY, CENSUS_REPLAY_SHA)))
    source_path(census["CENSUS"], census["INPUTS"][census["CENSUS"]])
    require(max(F(hi)/ANGLE_SCALE for (_, hi), *_ in BOXES) < F(census["RADIUS"]),
            "the published full-prefix census covers the new angle boxes")
    prefix_count = arb(10**8).zeta_nzeros()
    require(prefix_count.is_exact() and prefix_count == 248008025, "full-strip count at census end")
    small = {}
    for n, d in census["candidate_boxes"](fixed):
        require(outside_boxes(d), f"census ordinal {n} outside both angle boxes")
        small[n] = ticks(d * ANGLE_SCALE, 10**10)
    trials = json.loads(source_path(TRIAL, TRIAL_SHA).read_text(encoding="utf-8"))
    denominator = trials["d_denominator"]
    published = {}
    for witness in trials["witnesses"]:
        n = witness["ordinal"]
        lo, hi = (ball(F(v, denominator)) for v in witness["d_ticks"])
        d = lo.union(hi)
        require(outside_boxes(d), f"trial ordinal {n} outside both angle boxes")
        published[n] = ticks(d * ANGLE_SCALE, 10**10)
    require(len(small) == 17 and len(published) == 9, "complete published comparison lists")
    return {
        "height_cap": 10**8,
        "prefix_count_with_multiplicity": int(prefix_count.unique_fmpz()),
        "census_signed_nanoturn_ticks": small,
        "published_trial_signed_nanoturn_ticks": published,
    }


def main():
    ctx.prec, ctx.threads = 160, 1
    with redirect_stdout(sys.stderr):
        flow, fixed = setup()
    heat_tolerance = F("1e-17")
    flow.eps += 1000 * ball(heat_tolerance)
    arithmetic = compare_ordinals(fixed)
    records = [certify(flow, *box) for box in BOXES]
    length = 2*sum((F(hi)-F(lo))/ANGLE_SCALE for (lo, hi), *_ in BOXES)
    area = (1-4*ETA)*length
    print(json.dumps({
        "physical_window_gev": MU,
        "top_input_interval": TOP,
        "time_step": str(STEP),
        "time_and_rate_tick_denominator": 10**8,
        "difference_and_angle_tick_denominator": 10**10,
        "finite_grid_heat_tolerance": str(heat_tolerance),
        "signed_angle_length_turns": str(length),
        "first_clock_stability_distance_turns": str(ETA),
        "first_clock_intervals": [["0.005", "0.495"], ["0.505", "0.995"]],
        "first_clock_measure": str(1-4*ETA),
        "haar_area": str(area),
        "angle_boxes_both_signs": records,
        "ordinal_comparison": arithmetic,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
