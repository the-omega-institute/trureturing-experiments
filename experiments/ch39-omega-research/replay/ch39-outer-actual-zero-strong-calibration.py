#!/usr/bin/env python3
"""Certify the 1 TeV strong input for each fixed actual outer Wilson angle."""

import json
import sys
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
OUTER = "ch39-outer-actual-zero-exact-gauge.py"
OUTER_SHA = "d7bb1df1514b3441820859ecd08380d30524cf5d4feb330502957dec4fe278c4"
TOP = "0.8616"
GAUGE = ("0.467453", "0.63811", "1.0583")
G_CENTER = F(GAUGE[2])
G_BAND = (G_CENTER-F("0.0030"), G_CENTER+F("0.0030"))
HEAT_TOLERANCE = F("1e-17")
JACOBIAN_TAIL = F("1.01e-15")
CENTERS = {2852211511: F("26.90320"), 1665780304: F("26.90330")}
BAND_HALF_TIME = F("0.01")
LOCAL_HALF_TIME = F("0.00003")
BAND_STEP = F(1, 256)
LOCAL_STEP = F(1, 512)
TICKS = {"gauge": 10**12, "gap": 10**12, "time": 10**12, "rate": 10**9, "arithmetic": 10**15}


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def ball(value):
    value = F(value)
    return arb(value.numerator)/value.denominator


def ticks(value, scale):
    scaled = value*scale
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def check_heat_domain(flow):
    # Shifted tails use the bounds proved and replayed by the fixed flow.
    shift = 6*arb(2).sqrt()*ball(F("93.45")/10**9)
    gap = ball("0.12").sqrt()
    require((gap-shift)**2 > ball("0.11999") and shift < gap
            and (1-shift)**2 > ball("0.99") and shift < 1, "outer heat domain")
    # setup() bounds the projected matter sum of |beta| + sum |M_j|/10 by 1000.
    # A_j > 10 implies sum |M_j|/A_j**2 < 100. Only these matrix terms
    # enter the gauge-column Jacobian of the perturbed heat terms.
    weight_error = ball("1.1e-20")+ball(HEAT_TOLERANCE)
    require(100*weight_error < ball(JACOBIAN_TAIL), "heat Jacobian error")
    flow.eps += 1000*ball(HEAT_TOLERANCE)


def full_jacobian(flow, time, tube, masses):
    inverse_squares = tuple(1/a**2 for a in tube[:3])
    z = tube[-1].exp()
    weights, = flow.weights(time, masses, 0)
    tail = arb(0, ball(JACOBIAN_TAIL).abs_upper())
    rows = []
    for coefficients, top in zip(flow.coeffs, flow.c, strict=True):
        columns = tuple(inverse_squares[j]*sum(w*matrix[j] for w, (_, matrix)
                                               in zip(weights, coefficients, strict=True))+tail
                        for j in range(3))
        rows.append((*columns, top*z))
    rows.append((*(d*r for d, r in zip(flow.d, inverse_squares, strict=True)), flow.self_top*z))
    return rows


def evolve(flow, masses, g3, center, half_width, max_step, physical_start, track=False):
    a1, a2, a3 = (4*arb.pi()/g**2 for g in (*map(ball, GAUGE[:2]), g3))
    state = (a1, a2, a3, a1-a2, a2-a3, 2*ball(TOP).log())
    # Derivatives with respect to the initial inverse strong coupling A3(0).
    sensitivity = tuple(map(arb, (0, 0, 1, 0, -1, 0)))
    sensitivity_pad = ball(F(1, 128))
    origin, center_time = arb(0), ball(center)
    half, step = ball(half_width), ball(max_step)
    window = ball(center-half_width).union(ball(center+half_width))
    require(physical_start < window < flow.end, "root window lies in the physical window")
    disturbance = arb(0, flow.eps.abs_upper())
    root_ranges = None
    physical_rate12 = None

    for start, stop in ((origin, center_time), (center_time, flow.end)):
        count = int(((stop-start)/step).floor().unique_fmpz())
        for index in range(count+1):
            t = start+index*step
            h = step if index < count else stop-t
            require(0 < h <= step, "time steps cover the domain")
            span = t.union(t+h)
            tube = tuple(value+arb(0, flow.pad) for value in state)
            require(all(a > 10 for a in tube[:3]) and tube[-1] < 0, "state first-exit domain")
            speed, _, third = flow.derivatives(span, tube, masses, 2)
            require(all(h*(abs(v)+flow.eps) < flow.pad for v in speed), "state first-exit bound")
            rates = tuple(v+disturbance for v in speed[3:5])
            if not span < physical_start:
                require(rates[0] < 0, "D12 strictly decreasing throughout the physical window")
                upper = rates[0].upper()
                physical_rate12 = upper if physical_rate12 is None else max(upper, physical_rate12)

            in_root_window = span.overlaps(window)
            if track and not window < span:
                variation_tube = tuple(v+arb(0, sensitivity_pad) for v in sensitivity)
                independent = (*variation_tube[:3], variation_tube[-1])
                derivative = tuple(dot(row, independent) for row in full_jacobian(flow, span, tube, masses))
                require(all(h*abs(v) < sensitivity_pad for v in derivative), "variation first-exit bound")
                sensitivity = tuple(v+h*dv for v, dv in zip(sensitivity, derivative, strict=True))

            if in_root_window:
                covered = (*rates, *variation_tube[3:5]) if track else rates
                root_ranges = (covered if root_ranges is None else
                               tuple(x.union(y) for x, y in zip(root_ranges, covered, strict=True)))

            first, second = flow.derivatives(t, state, masses, 1)
            remainder = arb(0, (flow.eps*h*(h/4).exp()).abs_upper())
            state = tuple(x+h*(v+h*(a/2+h*j/6))+remainder
                          for x, v, a, j in zip(state, first, second, third, strict=True))
        if start == origin:
            center12, center23 = state[3:5]

    require(root_ranges is not None and physical_rate12 is not None, "covered time windows")
    rate12, rate23, *variation = root_ranges
    face12 = (center12-half*rate12, center12+half*rate12)
    require(face12[0] > 0 > face12[1], f"strict D12 time faces at {center}: {face12}")
    root_time = center_time-center12/rate12
    root_gap = center23-center12*rate23/rate12
    record = {
        "D12_at_time_faces_ticks": [ticks(face, TICKS["gap"]) for face in face12],
        "D12_root_time_ticks": ticks(root_time, TICKS["time"]),
        "D12_root_scale_gev": ticks(flow.mu0*root_time.exp(), 1),
        "D23_at_D12_root_ticks": ticks(root_gap, TICKS["gap"]),
        "physical_D12_time_derivative_upper_ticks": ticks(physical_rate12, TICKS["rate"])[1],
        "root_time_derivative_ticks": [ticks(rate, TICKS["rate"]) for rate in (rate12, rate23)],
    }
    if not track:
        return root_gap, record

    s12, s23 = variation
    initial_derivative = -8*arb.pi()/g3**3
    slope = initial_derivative*(s23-rate23/rate12*s12)
    require(slope > 0, f"strict full-band residual derivative: {slope}")
    record["D12_D23_variation_wrt_initial_A3_ticks"] = [ticks(s, TICKS["rate"]) for s in variation]
    record["residual_derivative_wrt_g3_ticks"] = ticks(slope, TICKS["rate"])
    return slope, record


def certify(flow, masses, ordinal, physical_start):
    center = CENTERS[ordinal]
    g_low, g_high = map(ball, G_BAND)
    slope, band_record = evolve(flow, masses, g_low.union(g_high), center, BAND_HALF_TIME,
                               BAND_STEP, physical_start, track=True)
    residual, center_record = evolve(flow, masses, ball(G_CENTER), center, LOCAL_HALF_TIME,
                                     LOCAL_STEP, physical_start)
    require((residual if ordinal == 2852211511 else -residual) > 0, "strict center residual")
    band_residuals = tuple(residual+(g-ball(G_CENTER))*slope for g in (g_low, g_high))
    require(band_residuals[0] < 0 < band_residuals[1], "opposing strong-band endpoint signs")
    # Apply the mean value theorem to the unique root, first from the center
    # and again from a rational point near that first root enclosure.
    scale = TICKS["gauge"]
    coarse_ticks = ticks(ball(G_CENTER)-residual/slope, scale)
    probe = F(sum(coarse_ticks), 2*scale)
    require(G_BAND[0] < probe < G_BAND[1], "interior strong input probe")
    probe_residual, probe_record = evolve(flow, masses, ball(probe), center, LOCAL_HALF_TIME,
                                         LOCAL_STEP, physical_start)
    root_ticks = ticks(ball(probe)-probe_residual/slope, scale)
    root_lo, root_hi = (F(k, scale) for k in root_ticks)
    require(G_BAND[0] < root_lo < root_hi < G_BAND[1], "strictly interior root enclosure")
    _, calibrated = evolve(flow, masses, ball(root_lo).union(ball(root_hi)), center,
                           LOCAL_HALF_TIME, LOCAL_STEP, physical_start)
    return {
        "sampling_time": str(center),
        "whole_strong_band": band_record,
        "central_strong_input": center_record,
        "strong_band_endpoint_residual_ticks": [ticks(r, TICKS["gap"]) for r in band_residuals],
        "first_g3_root_ticks": coarse_ticks,
        "probe_g3": str(probe),
        "probe": probe_record,
        "unique_g3_root_ticks": root_ticks,
        "g3_shift_from_center_ticks": [int((g-G_CENTER)*scale) for g in (root_lo, root_hi)],
        "calibrated": calibrated,
    }


def main():
    ctx.prec, ctx.threads = 160, 1
    outer_path = HERE/OUTER
    require(sha256(outer_path.read_bytes()).hexdigest() == OUTER_SHA, "fixed outer source digest")
    outer = run_path(str(outer_path))
    base = run_path(str(outer["source"](outer["FLOW"])))
    with redirect_stdout(sys.stderr):
        flow, fixed = base["setup"]()
    check_heat_domain(flow)

    physical_start = (arb(base["MU"][0])/flow.mu0).log()
    witnesses = json.loads(outer["source"](outer["WITNESSES"]).read_text(encoding="utf-8"))
    rows = {row["ordinal"]: row for row in witnesses["outer_rows"]}
    results = {}
    for ordinal in outer["ORDINALS"]:
        height, u, d, arithmetic = outer["clocks"](fixed, rows[ordinal], ball(base["ETA"]))
        clock_ticks = TICKS["arithmetic"]
        arithmetic.update(height_ticks=ticks(height, clock_ticks),
                          first_clock_ticks=ticks(u, clock_ticks),
                          signed_nanoturns_ticks=ticks(d*10**9, clock_ticks))
        angle = abs(d)*10**9
        masses = outer["absolute_angle"](flow, angle.lower(), angle.upper())
        results[ordinal] = {"arithmetic": arithmetic, **certify(flow, masses, ordinal, physical_start)}
        print(f"certified ordinal {ordinal}: {results[ordinal]['unique_g3_root_ticks']}",
              file=sys.stderr, flush=True)

    p, n = (results[ordinal]["unique_g3_root_ticks"] for ordinal in outer["ORDINALS"])
    separation = [n[0]-p[1], n[1]-p[0]]
    require(separation[0] > 0, "disjoint unique strong input enclosures")
    print(json.dumps({
        "source_sha256": {OUTER: OUTER_SHA, **outer["SOURCES"]},
        "boundary_reference": "https://arxiv.org/html/2510.01312v2#Sx1.T2",
        "initial_scale_gev": flow.mu0,
        "physical_window_gev": base["MU"],
        "fixed_top": TOP,
        "central_gauge": GAUGE,
        "g3_marginal_band": list(map(str, G_BAND)),
        "tick_denominators": TICKS,
        "maximum_time_steps": {"whole_band": str(BAND_STEP), "local": str(LOCAL_STEP)},
        "time_face_half_widths": {"whole_band": str(BAND_HALF_TIME), "local": str(LOCAL_HALF_TIME)},
        "state_derivative_error": "1e-18 + 1000*1e-17",
        "gauge_jacobian_entry_error": str(JACOBIAN_TAIL),
        "finite_grid_heat_tolerance": str(HEAT_TOLERANCE),
        "actual_zeros": results,
        "g3_negative_angle_minus_positive_angle_ticks": separation,
        "common_g3_in_band": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
