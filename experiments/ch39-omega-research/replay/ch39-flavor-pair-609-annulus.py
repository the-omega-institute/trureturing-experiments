#!/usr/bin/env python3
"""Replay the fixed-connection 609 annulus and its fixed-scale gauge subset."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
SOURCE = "ch39-flavor-pair-609-vacuum.py"
SOURCE_SHA = "a5a8e9009009e827e3249d0d026753522556ce2f02af21949d37937679b0ff1c"
ORDINAL = 9_246_927_185
PRIMES = (29, 443)
NANOTURN = 10**9
ENERGY_TICKS = 10**24
READING_TICKS = 10**12
ANNULUS = (Fraction("6.718"), Fraction("6.900"))
GAUGE_STOP = "26.6508"
TOP = ("0.8573", "0.8659")
GAUGE_TANGENT = "ch39-c5-wall-angle-all-scale.py"
GAUGE_TANGENT_SHA = "1014a2902d46dc581d229c0875af5df2d7c34e1b921710662c9d77867a088aef"


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def real(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def fixed_inputs():
    path = HERE / SOURCE
    require(sha256(path.read_bytes()).hexdigest() == SOURCE_SHA, "fixed vacuum replay")
    vacuum = run_path(str(path))
    base = vacuum["load"]("ch39-flavor-pair-609.py")
    published = vacuum["load"]("ch39-flavor-pair-609.json")
    row = next(row for row in published["rows"] if row["ordinal"] == ORDINAL)
    require(base["PAIRS"][ORDINAL] == PRIMES, "same natural pair")
    short = base["checked"]("ch39-actual-phase-609-stiffness.py")
    cyclic = base["checked"]("ch39-c5-serre-curvature.py")
    gauge = base["checked"]("ch39-three-scale-reflected-zero-pairs.py")
    outer = gauge["check_source"]()
    record = next(record for record in gauge["WITNESSES"] if record[2] == ORDINAL)
    height, u, d, lift = base["height_and_clocks"](
        {"ordinal": ORDINAL, "zero": row["height_certificate"]},
        {ORDINAL: record}, gauge, outer, arb.pi(),
    )
    require(lift == record[3] and min(abs(u-v) for v in (0, arb(1)/2, 1)) > arb(gauge["ETA"]),
            "same stable first clock and nearest integer lift")
    require(-real(ANNULUS[1])/NANOTURN < d < -real(ANNULUS[0])/NANOTURN,
            "candidate strictly in the negative branch")
    return short, cyclic, gauge, outer, record, height, u, d, row, published["denominators"]["curvature"]


def dynamics(short, cyclic, height, d, row, old_scale):
    trial = short["load_source"](*short["TRIAL"])
    marks, senders, receivers = (trial[key] for key in ("MARKS", "SOURCES_COUNT", "RECEIVERS"))
    require((marks, senders, receivers, trial["LAMBDA"]) ==
            (609, 21, 29, Fraction(1, 20_000_000)), "original 609 routing")
    routed = trial["load_source"](*trial["SOURCES"][0])
    shell = routed["load"]("ch39-berend-c3-all-temperature.py")
    require(shell["shell_multiplicities"]() == (7, 6), "shell weights 7,6,6")
    variation = shell["load_source"](*shell["VARIATION"])["variation"]
    lam, pi = real(trial["LAMBDA"]), arb.pi()
    tau = 2*pi
    n = marks * senders
    b = sum(acb(0, height*arb(p).log()).exp() for p in PRIMES)/2
    amplitude = abs(b).abs_upper()
    require(0 < abs(b) < 1, "fixed nonzero complex charge")
    tilt_second_cap = amplitude*tau**2/lam

    def tilt(angle):
        return b*acb(0, tau*angle).expm1()/lam

    def moments(angle):
        g = acb(0, 1)*b*acb(0, tau*angle).exp()
        trace_value, mean, imag, second = short["enclosed_moments"](
            tilt(angle), g, marks, senders, receivers,
        )
        variance = second-mean**2
        require(variance > 0, "strict Gibbs variance at evaluation point")
        return trace_value, mean, imag, variance

    def trace(angle):
        return trial["log_trace"](marks, arb(1), tilt(angle))

    candidate_log, candidate_mean, candidate_imag, candidate_var = moments(d)
    require(trace(d).overlaps(candidate_log), "independent full polynomial contractions")
    candidate_slope = lam*tau*candidate_mean
    k = candidate_slope/d
    t = -d
    old_lo, old_hi = row["609"]["required_stiffness_ticks"]
    require(k.overlaps(arb(old_lo).union(arb(old_hi))/old_scale), "published stiffness box")
    radius, drift = arb(cyclic["RADIUS"]), arb(cyclic["DRIFT"])
    require(variation(radius, pi, 2214, 40518) < drift, "published uniform drift")
    outer_angle = real(ANNULUS[1])/NANOTURN
    require(outer_angle < radius, "annulus in original drift window")
    at_candidate = variation(t.upper(), pi, 2214, 40518).abs_upper()
    at_edge = variation(outer_angle.upper(), pi, 2214, 40518).abs_upper()
    matter_error = at_candidate + at_edge
    matter_second = k + arb(0, matter_error.abs_upper())

    def statistical_slope(mean):
        return tau*mean/lam

    cells = 4
    step = (ANNULUS[1]-ANNULUS[0])/cells
    grid = tuple(-ANNULUS[1]+j*step for j in range(cells+1))
    endpoints = [moments(real(s)/NANOTURN) for s in grid]
    curvature_floor = None
    certificate_cells = []
    for lo, hi, left, right in zip(grid[:-1], grid[1:], endpoints[:-1], endpoints[1:], strict=True):
        h = real(hi-lo)/NANOTURN
        left_log, left_mean, _, left_var = left
        right_log, right_mean, _, right_var = right
        arc_error = tilt_second_cap*h**2/8
        tangent_error = tilt_second_cap*h/2
        secant = (right_log-left_log)/h
        deficit = h/2*max(
            (secant-statistical_slope(left_mean)+tangent_error).abs_upper(),
            (statistical_slope(right_mean)-secant+tangent_error).abs_upper(),
        )
        center = ((left_mean+right_mean)/2).mid()
        moment_cap = max(
            (left_var+(left_mean-center)**2).upper(),
            ((right_var+(right_mean-center)**2).sqrt()+tau*amplitude*h).upper()**2,
        )
        # The fixed-observable numerator is convex after chord normalization.
        # The log denominator stays above the nearer supporting tangent.
        variance_chord = moment_cap*(n*deficit).exp()
        variance_arc = (variance_chord.sqrt()*(n*arc_error).exp()+tau*amplitude*h)**2
        statistical_second_cap = tau**2*(n*variance_arc+lam*amplitude)
        floor = (matter_second-statistical_second_cap).lower()
        require(floor > 0, f"strict negative-branch curvature on {lo} to {hi}: {floor}")
        curvature_floor = floor if curvature_floor is None else min(curvature_floor, floor)
        certificate_cells.append({
            "nanoturn_endpoints": [str(lo), str(hi)],
            "curvature_lower_ticks": trial["outward"](floor, READING_TICKS)[0],
        })
        print(f"curvature on {lo} to {hi}: > {floor.str(12)}", flush=True)

    mirror_gap = lam**2*(candidate_log-trace(t))
    require(mirror_gap > arb("1.892469e-18"), "published strict mirror gap")
    left, right = (real(s)/NANOTURN for s in ANNULUS)

    def gap(angle):
        error = matter_error*(angle-t)**2/2
        return k*(angle**2-t**2)/2 + lam**2*(candidate_log-trace(angle)) + arb(0, error.abs_upper())

    left_gap, right_gap = gap(left), gap(right)
    h = right-left
    # The gap differs below the line through its endpoint values by at most
    # the matter interpolation error and the arc-to-chord log-trace error.
    positive_floor = min(left_gap.lower(), right_gap.lower()) - (
        matter_second.abs_upper()+lam**2*tilt_second_cap)*h**2/8
    require(positive_floor > 0, f"strict whole positive-branch energy gap: {positive_floor}")
    outward = trial["outward"]
    return {
        "route": {"primes": list(PRIMES), "weights": ["1/2", "1/2"],
                  "marks_senders_receivers": [marks, senders, receivers]},
        "candidate_signed_angle_ticks": outward(d, 10**30),
        "angle_ticks_per_turn": 10**30,
        "conditional_stiffness_ticks": outward(k, READING_TICKS),
        "reading_ticks_per_unit": READING_TICKS,
        "energy_ticks_per_M0_fourth": ENERGY_TICKS,
        "candidate_statistical_slope_ticks": outward(candidate_slope, 10**20),
        "slope_ticks_per_unit": 10**20,
        "candidate_statistical_second_ticks": outward(
            tau**2*(n*candidate_var-lam*candidate_imag), READING_TICKS,
        ),
        "matter_curvature_error_from_k_ticks": outward(matter_error, READING_TICKS)[1],
        "negative_branch_cells": certificate_cells,
        "negative_branch_curvature_lower_ticks": outward(curvature_floor, READING_TICKS)[0],
        "mirror_minus_candidate_energy_ticks": outward(mirror_gap, ENERGY_TICKS),
        "positive_endpoint_gap_ticks": [outward(gap, ENERGY_TICKS) for gap in (left_gap, right_gap)],
        "positive_branch_gap_lower_ticks": outward(positive_floor, ENERGY_TICKS)[0],
    }


def gauge_slope_box(flow, tangent_step, left, right):
    """Enclose zero-layer slopes in s=10^9|d| and log(y_t^2)."""
    angle = real(left).union(real(right))
    s_unit = Fraction(flow.kk, flow.mu0*NANOTURN)
    masses = tuple(
        real(Fraction(m*m, flow.mu0**2)+2*(q*s_unit*left)**2).union(
            real(Fraction(m*m, flow.mu0**2)+2*(q*s_unit*right)**2))
        for q, _, _, _, m in flow.fields
    )
    state = flow.initial
    zero = (arb(0),)*6
    tangents = (zero, (*zero[:-1], arb(1)))
    step = real(Fraction(1, 128))
    end = real(GAUGE_STOP)
    full_steps = int((end/step).floor().unique_fmpz())
    for index in range(full_steps+1):
        time = index*step
        h = step if index < full_steps else end-time
        require(0 < h <= step, "positive fixed-scale Taylor step")
        span = time.union(time+h)
        tube = tuple(value+arb(0, flow.pad) for value in state)
        require(all(value > real("10.01") for value in tube[:3]) and tube[-1] < real("-0.001"),
                "interior physical zero-layer tube for the first-exit comparison")
        speed, _, third = flow.derivatives(span, tube, masses, 2)
        require(all(h*abs(value) < flow.pad for value in speed), "zero-layer first exit")
        local = tuple(x+arb(0).union(h)*v for x, v in zip(state, speed, strict=True))
        tangents, _ = tangent_step(flow, span, h, local, masses, angle, tangents)
        first, second = flow.derivatives(time, state, masses, 1)
        state = tuple(x+h*(v+h*(a/2+h*j/6))
                      for x, v, a, j in zip(state, first, second, third, strict=True))
    return tuple((values[3], values[4], values[3]+values[4]) for values in tangents)


def gauge_setup(fixed, gauge):
    path = HERE / GAUGE_TANGENT
    require(sha256(path.read_bytes()).hexdigest() == GAUGE_TANGENT_SHA, "fixed gauge variational replay")
    tangent = run_path(str(path))
    path = HERE / tangent["SOURCE"]
    require(sha256(path.read_bytes()).hexdigest() == tangent["SOURCE_SHA"], "fixed zero-layer flow")
    low = run_path(str(path))
    prior, original, group = (low["load"](low[key]) for key in ("PRIOR", "FIXED", "GROUP"))
    zero_flow = low["make_flow"](prior, original, group)
    require(original["FIELDS"] == fixed["FIELDS"] and original["ROWS"] == fixed["ROWS"]
            and tuple(prior["TOP"]) == TOP and (zero_flow.kk, zero_flow.mu0) == (fixed["KK"], fixed["M0"]),
            "same gauge model, scales and full initial top band")
    outer_end = arb(fixed["STOP"])
    full_flow, top_band = gauge["heat_flow"](fixed, outer_end)
    return tangent["tangent_step"], zero_flow, full_flow, top_band, outer_end


def gauge_certificate(short, gauge, fixed, record, d):
    tangent_step, zero_flow, full_flow, top_band, outer_end = gauge_setup(fixed, gauge)
    trial = short["load_source"](*short["TRIAL"])
    outward = trial["outward"]
    stop = real(GAUGE_STOP)
    require(record[0] == "middle" and record[1] == GAUGE_STOP
            and real(record[5][0]) < d < real(record[5][1])
            and stop < outer_end, "original middle-branch fixed-scale input")
    require((real("10.5")/NANOTURN) < arb(fixed["RADIUS"]), "trial inside shifted tower bounds")
    slopes_s, slopes_top = gauge_slope_box(zero_flow, tangent_step, *ANNULUS)
    require(slopes_s[0] > 0 and slopes_s[2] > 0
            and slopes_top[0] > 0 and slopes_top[2] < 0,
            f"strict signs of zero-layer fixed-scale sensitivity: {slopes_s}, {slopes_top}")

    # For the two directly integrated differences Gronwall transfers each
    # full-flow endpoint to the zero layer and back. The sum costs twice as much.
    transfer = 4*zero_flow.eps*((stop/4).exp()-1)
    error = 4*transfer
    grid_error = real("4e-8")
    require(error < real("2e-14"), "continuous tower transfer within the physical tube margin")

    def readings(angle, y):
        state = full_flow(angle, y).end_state(stop)
        require(all(value > 10 for value in state[:3]) and state[-1] < 0,
                "physical full-tower endpoint")
        first, second = state[3:5]
        return first, second, first+second

    candidate = readings(d, top_band)
    candidate_cap = max(value.abs_upper() for value in candidate)
    require(candidate_cap < real(record[-1]), "original full-top candidate bound")
    gauge["check_grid_margin"](require, outer_end, record[-1])
    tol = real(gauge["SPREAD_LIMIT"])
    trial_readings = readings(real("10.5")/NANOTURN, top_band)
    trial_floor = (trial_readings[2]-grid_error).lower()
    require(trial_floor > tol, "free Wilson trial outside fixed-scale gauge subset")

    pass_strip = ("6.782", "6.867")
    excluded_inner_faces = ("6.781", "6.868")
    pass_lo, pass_hi = map(real, pass_strip)
    require(pass_lo < -d*NANOTURN < pass_hi, "certified subset contains the candidate")
    low_top, high_top = map(real, TOP)

    def angle_face(angle, top):
        return readings(real(angle)/NANOTURN, top)

    left_low, left_high = (angle_face(pass_strip[0], y) for y in (low_top, high_top))
    right_low, right_high = (angle_face(pass_strip[1], y) for y in (low_top, high_top))
    d12 = (left_low[0].lower()-error).union(right_high[0].upper()+error)
    d13 = (left_high[2].lower()-error).union(right_low[2].upper()+error)
    far = max((pass_lo+d*NANOTURN).abs_upper(), (pass_hi+d*NANOTURN).abs_upper())
    plus_minus = slopes_s[1].abs_upper()*far+error
    d23 = candidate[1]+arb(0, plus_minus.abs_upper())
    pass_cap = max(value.abs_upper() for value in (d12, d23, d13))+grid_error
    require(pass_cap < tol, f"strict certified full-top gauge subset: {pass_cap}")
    fail_left = -angle_face(excluded_inner_faces[0], high_top)[2]-error-grid_error
    fail_right = angle_face(excluded_inner_faces[1], low_top)[2]-error-grid_error
    require(fail_left > tol and fail_right > tol,
            f"exclusions at the two specified top inputs: {fail_left}, {fail_right}")

    return {
        "stop_log_mu_over_1TeV": GAUGE_STOP,
        "gauge_input": ["0.467453", "0.63811", "1.0583"],
        "top_band": list(TOP),
        "limit": gauge["SPREAD_LIMIT"],
        "finite_grid_spread_error_strict_upper": "4e-8",
        "candidate_full_top_spread_upper_ticks_before_grid": outward(candidate_cap, READING_TICKS)[1],
        "trial_signed_nanoturn": "10.5",
        "trial_full_top_spread_lower_ticks_after_grid": outward(trial_floor, READING_TICKS)[0],
        "full_top_pass_abs_nanoturns": list(pass_strip),
        "full_top_pass_spread_upper_ticks_after_grid": outward(pass_cap, READING_TICKS)[1],
        "zero_layer_derivative_rows": ["D12", "D23", "D13"],
        "zero_layer_nanoturn_derivative_ticks": [outward(x, READING_TICKS) for x in slopes_s],
        "zero_layer_log_top_squared_derivative_ticks": [outward(x, READING_TICKS) for x in slopes_top],
        "excluded_from_full_top_subset": [
            {"abs_nanoturns": ["6.718", excluded_inner_faces[0]],
             "failing_top": TOP[1], "spread_lower_ticks_after_grid": outward(fail_left, READING_TICKS)[0]},
            {"abs_nanoturns": [excluded_inner_faces[1], "6.900"],
             "failing_top": TOP[0], "spread_lower_ticks_after_grid": outward(fail_right, READING_TICKS)[0]},
        ],
        "reading_ticks_per_unit": READING_TICKS,
    }


def certificate():
    ctx.prec, ctx.threads = 256, 1
    short, cyclic, gauge, fixed, record, height, u, d, row, old_scale = fixed_inputs()
    trial = short["load_source"](*short["TRIAL"])
    return {
        "ordinal": ORDINAL,
        "arb_bits": ctx.prec,
        "source_sha256": {SOURCE: SOURCE_SHA, GAUGE_TANGENT: GAUGE_TANGENT_SHA},
        "first_clock_ticks_per_turn": 10**30,
        "first_clock_ticks": trial["outward"](u, 10**30),
        "dynamics_if_stationary": dynamics(short, cyclic, height, d, row, old_scale),
        "fixed_scale_gauge": gauge_certificate(short, gauge, fixed, record, d),
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    with redirect_stdout(sys.stderr):
        result = certificate()
    if args.compare:
        require(result == json.loads(args.compare.read_text()), "published certificate comparison")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
