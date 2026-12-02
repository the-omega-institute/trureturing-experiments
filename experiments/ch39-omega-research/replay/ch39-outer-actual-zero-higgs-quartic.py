#!/usr/bin/env python3
"""Enclose the Higgs quartic at the named exact three-gauge crossing."""

import argparse
import json
import sys
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
ANCHOR = "ch39-outer-actual-zero-exact-gauge"
UNIQUE = "ch39-outer-actual-zero-gauge-uniqueness.json"
PORTALS = "ch39-two-fixed-mass-gauge-induced-higgs-portals.py"
SOURCES = {
    ANCHOR + ".py": "d7bb1df1514b3441820859ecd08380d30524cf5d4feb330502957dec4fe278c4",
    ANCHOR + ".json": "d50f9b739ce9639d077b33c7df8a29b3417e14b66af232e894e89e9dbe940616",
    UNIQUE: "794daeb8344f77a8ad2ae2b2cfe2c0bea4645c4def8b5a362ffa8e8f432c3b2c",
    PORTALS: "b190ece1ce9fa88eb0557c820938540356bfcbc7fedbee52b19af8927c1bda23",
}
ORDINAL = 2852211511
WEAK_SCALE = F("173.34")
MID_QUARTIC = F("0.1265")
TICKS = 10**12


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def source(name):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], f"source digest: {name}")
    return path


def gauge_cells(flow, masses, initial, start, stop, steps, floor, *, above, at_root=False):
    """Reuse the named-root flow and enclose its full gauge/top trajectory."""
    # The gauge/top perturbation bound applies to either time direction.
    lip = arb(1) / 4
    for row, top in zip(flow.coeffs, flow.c, strict=True):
        norm = sum(sum(map(abs, matrix)) for _, matrix in row) / floor**2
        require(norm + abs(top) < lip, "gauge row Lipschitz bound")
    require(flow.self_top + sum(flow.d) / floor**2 < lip, "top row Lipschitz bound")
    h = (stop - start) / steps
    duration = abs(h)
    disturbance = arb(0, flow.eps.abs_upper())
    endpoint = initial
    for j in range(steps):
        t = start + j*h
        span = t.union(t+h)
        coarse = tuple(x + arb(0, flow.pad) for x in endpoint)
        require(all(a > floor for a in coarse[:3]) and coarse[-1] < 0,
                f"gauge/top tube on cell {j}")
        speed, = flow.derivatives(span, coarse, masses, 0)
        require(all(duration*(abs(v)+flow.eps) < flow.pad for v in speed),
                f"gauge/top first exit on cell {j}")
        tube = tuple(x + arb(0).union(h)*(v+disturbance)
                     for x, v in zip(endpoint, speed, strict=True))
        # Keep the comparison of perturbed and truncated trajectories inside the
        # coarse, convex tube, including any rounding of the refined tube.
        require(all(outer.contains(inner) for outer, inner in zip(coarse, tube, strict=True)),
                f"gauge/top refined tube on cell {j}")
        yield duration, span, tube, above, at_root
        first, second = flow.derivatives(t, endpoint, masses, 1)
        _, _, third = flow.derivatives(span, tube, masses, 2)
        error = arb(0, (flow.eps*duration*(lip*duration).exp()).abs_upper())
        endpoint = tuple(x+h*(v+h*(a/2+h*b/6))+error
                         for x, v, a, b in zip(endpoint, first, second, third, strict=True))
    return endpoint


def full_tail_check(flow, legacy, prior, d, stop):
    """Check the original bounds at the named angle and the local integration floors."""
    shift = 6*arb(2).sqrt()*abs(d)
    require(shift < arb(1) and (1-shift)**2 > ball(".99")
            and shift < ball(".12").sqrt()
            and (ball(".12").sqrt()-shift)**2 > ball(".11999"), "shifted tower gaps")
    tau = (arb(flow.kk)/flow.mu0)**2 * (-2*stop).exp()
    require(tau > 1714, "heat parameter at right root face")
    scalar_tail = legacy["flat_tail"](ball(".99")*tau)
    dirac_tail = ball("4.1")*(-ball(".11999")*(tau-5)).exp()
    require(scalar_tail < ball("4e-737") and dirac_tail < ball("3.3e-89"),
            "thermal tail caps")
    pi = arb.pi()
    groups = legacy["group_terms"]
    scalar = [groups(q, w, c, n) for q, w, c, n, _ in flow.fields]
    dirac = [groups(q, w, c, 1, dirac=True) for q, w, c, _, _ in flow.fields[:5]]
    coefficients = legacy["gauge_coefficients"]
    bound = legacy["gauge_row_bound"]
    dot = legacy["dot"]
    for row, live in zip(prior["ROWS"], flow.coeffs, strict=True):
        projected_one = (legacy["SM_B"], *(one for one, _ in scalar))
        projected_two = (legacy["SM_B2"], *(two for _, two in scalar))
        for one, two, (beta, matrix) in zip(projected_one, projected_two, live, strict=True):
            require((ball(dot(row, one))/(2*pi)).overlaps(beta)
                    and all((ball(dot(row, col))/(8*pi*pi)).overlaps(entry)
                            for col, entry in zip(zip(*two, strict=True), matrix, strict=True)),
                    "identical gauge group factors")
        sectors = []
        for one, two in (*scalar, *dirac):
            factors = ((dot(row, one),), (tuple(dot(row, col) for col in zip(*two, strict=True)),))
            sectors.append(coefficients(*factors, pi))
        require(bound(sectors, [scalar_tail]*7 + [dirac_tail]*5, 8, 0) < flow.eps,
                "uniform thermal gauge perturbation")
    return tau, scalar_tail


def advance(endpoint, duration, linear, free, loop, side):
    # Advance a bounding initial value on the side of its comparison solution.
    # This limits interval wrapping and preserves the scalar comparison order.
    pad = duration / 8
    tube = endpoint + arb(0, pad.upper())
    speed = (24/loop*tube + linear)*tube + free
    require(duration*abs(speed) < pad, "quartic first-exit tube")
    span = arb(0).union(duration)
    tube = endpoint + span*speed
    speed = (24/loop*tube + linear)*tube + free
    end = endpoint + duration*speed
    path = endpoint + span*speed
    return (end.lower(), path.lower()) if side < 0 else (end.upper(), path.upper())


def quartic_cells(flow, masses, legacy, cells, weak, tau_tail):
    pi = arb.pi()
    loop = 16*pi*pi
    portal_rows = [
        (n*c, legacy["portal_terms"](q, w))
        for q, w, c, n, _ in flow.fields
    ]
    portal_sums = [[arb(0)]*len(terms) for _, terms in portal_rows]
    output = {
        "all_allowed_heat_weights": weak,
        "saturated_heat_weights": weak,
        "saturated_heat_weights_at_weak_midpoint": (ball(MID_QUARTIC), ball(MID_QUARTIC)),
    }
    integrated = arb(0)
    for duration, span, tube, above, at_root in cells:
        a, b = ball(F(3, 5))*4*pi/tube[0], 4*pi/tube[1]
        y2 = tube[-1].exp()
        linear = (12*y2-9*b-3*a)/loop
        free = (ball(F(3, 8))*(2*b*b+(a+b)**2)-6*y2**2)/loop
        source_lower, source_upper = arb(0), arb(0)
        if above:
            scale = (-2*span).exp()
            powers = (a*a, a*b, b*b)
            for mass, (copies, terms), sums in zip(masses, portal_rows, portal_sums, strict=True):
                exponent = mass*scale
                low = (-exponent.upper()).exp().lower()
                high = ((-max(arb(0), exponent.lower())).exp()+tau_tail).upper()
                for i, coeff in enumerate(terms):
                    beta = legacy["dot"](tuple(map(ball, coeff)), powers)/loop
                    require(beta > 0, "pure gauge portal source is positive on the tube")
                    # Every portal is monotone, so the step's beginning and end
                    # enclose it throughout the step, including the root cell.
                    source_lower += copies*low*max(arb(0), sums[i].lower())**2/loop
                    sums[i] += duration*(low*beta.lower()).lower().union((high*beta.upper()).upper())
                    source_upper += copies*high*sums[i].upper()**2/loop
            require(source_lower <= source_upper, "ordered feedback bounds")
        next_output, path = {}, {}
        for name, (lower, upper) in output.items():
            chosen_lower = arb(0) if name == "all_allowed_heat_weights" else source_lower.lower()
            next_lower, path_lower = advance(lower.lower(), duration, linear, free+chosen_lower, loop, -1)
            next_upper, path_upper = advance(upper.upper(), duration, linear, free+source_upper.upper(), loop, 1)
            next_output[name] = next_lower, next_upper
            path[name] = path_lower.union(path_upper)
        if at_root:
            # Include every possible root time, with no choice of a sampling time.
            root_integral = (integrated.lower().union((integrated+duration*source_upper).upper()))
            return path, root_integral
        integrated += duration*source_lower.lower().union(source_upper.upper())
        output = next_output
    raise ArithmeticError("no final root cell")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, choices=(16384, 32768), default=32768)
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    anchor = run_path(str(source(ANCHOR + ".py")))
    legacy = run_path(str(source(PORTALS)))
    gauge = run_path(str(anchor["source"](anchor["FLOW"])))
    with redirect_stdout(sys.stderr):
        flow, group = gauge["setup"]()
    frozen = json.loads(source(ANCHOR + ".json").read_text(encoding="utf-8"))
    row = frozen["actual_zeros"][str(ORDINAL)]
    witnesses = json.loads(anchor["source"](anchor["WITNESSES"]).read_text(encoding="utf-8"))
    witness, = (x for x in witnesses["outer_rows"] if x["ordinal"] == ORDINAL)
    _, _, d, arithmetic = anchor["clocks"](group, witness, ball(gauge["ETA"]))
    require(arithmetic["strip_counts"] == row["arithmetic"]["strip_counts"]
            and arithmetic["height_dyadics"] == row["arithmetic"]["height_dyadics"]
            and arithmetic["inner_hardy_signs"] == row["arithmetic"]["inner_hardy_signs"],
            "same numbered critical-line zero")
    require(flow.fields == legacy["FIELDS"] and sum(w*c*n for _, w, c, n, _ in flow.fields) == 168,
            "same full matter table")
    unique = json.loads(source(UNIQUE).read_text(encoding="utf-8"))
    require(unique["ordinal"] == ORDINAL and unique["arithmetic"] == arithmetic
            and unique["signed_nanoturns_ticks"] == gauge["ticks"](d*10**9, anchor["CLOCK_TICKS"]),
            "unique root belongs to the same arithmetic input")
    root = unique["continuum_unique_crossing"]
    top = root["top_interval"]
    require(F(anchor["TIGHT_TOP"][0]) < F(top[0]) < F(top[1]) < F(anchor["TIGHT_TOP"][1])
            and unique["continuum_endpoints"][top[0]]["D23_ticks"][0] > 0 >
            unique["continuum_endpoints"][top[1]]["D23_ticks"][1], "isolating top endpoints")
    elapsed = root["time_ticks"]
    time_ticks = unique["tick_denominator"]
    old_left, old_right = (F(tick, anchor["TIME_TICKS"])
                           for tick in row["isolating_top_box"]["D12_root_time_ticks"])
    exact_left, exact_right = (F(tick, time_ticks) for tick in elapsed)
    require(old_left < exact_left < exact_right < old_right, "root time agrees with existence box")
    root_left, root_right = ball(exact_left), ball(exact_right)
    require(0 < root_left < root_right < flow.end, "positive root time bracket")
    masses = anchor["absolute_angle"](flow, (d*10**9).lower(), (d*10**9).upper())
    tau, scalar_tail = full_tail_check(flow, legacy, group, d, root_right)
    initial = (*flow.initial[:-1], 2*ball(top[0]).union(ball(top[1])).log())
    low_steps = args.steps // 16
    low = list(gauge_cells(flow, masses, initial, arb(0),
                           (ball(WEAK_SCALE)/flow.mu0).log(), low_steps, 8, above=False))

    def cells():
        yield from reversed(low)
        endpoint = yield from gauge_cells(flow, masses, initial, arb(0),
                                          root_left, args.steps, 10, above=True)
        yield from gauge_cells(flow, masses, endpoint, root_left, root_right, 1, 10,
                               above=True, at_root=True)

    values, feedback = quartic_cells(flow, masses, legacy, cells(), tuple(map(ball, legacy["LAMBDA"])),
                                     scalar_tail.upper())
    require(all(value < 0 for value in values.values()), "strict negative quartic at exact match")
    ticks = gauge["ticks"]
    record = {
        "ordinal": ORDINAL,
        "source_sha256": SOURCES,
        "gauge_inputs_at_1_tev": ["0.467453", "0.63811", "1.0583"],
        "top_input_interval_at_1_tev": top,
        "weak_scale_gev": "173.34",
        "weak_quartic_interval": legacy["LAMBDA"],
        "weak_quartic_midpoint": "0.1265",
        "root_time_ticks": elapsed,
        "root_time_tick_denominator": time_ticks,
        "root_scale_gev": root["scale_gev"],
        "signed_nanoturns_ticks": ticks(d*10**9, anchor["CLOCK_TICKS"]),
        "signed_nanoturns_tick_denominator": anchor["CLOCK_TICKS"],
        "root_heat_parameter_floor": ticks(tau, 1)[0],
        "steps_below_and_above_1_tev_and_in_root_box": [low_steps, args.steps, 1],
        "quartic_tick_denominator": TICKS,
        "saturated_direct_feedback_integral_ticks": ticks(feedback, TICKS),
        "results_at_every_exact_gauge_root_in_box": {
            key: {"lambda_ticks": ticks(value, TICKS), "jump_to_zero_ticks": ticks(-value, TICKS)}
            for key, value in values.items()
        },
    }
    print(json.dumps(record, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
