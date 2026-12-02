#!/usr/bin/env python3
"""Certify the outer-zero crossing after restoring bottom and tau running."""

import json
import sys
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
ORIGINAL = "ch39-outer-actual-zero-exact-gauge"
COEFFICIENTS = "ch39-rank-five-top-yukawa-threshold-obstruction.py"
SOURCES = {
    ORIGINAL + ".py": "d7bb1df1514b3441820859ecd08380d30524cf5d4feb330502957dec4fe278c4",
    ORIGINAL + ".json": "d50f9b739ce9639d077b33c7df8a29b3417e14b66af232e894e89e9dbe940616",
    COEFFICIENTS: "cf9ba382c7d48dd1640fa34dddec7454c7014bb8704a8d2e46cece20fcc5b1da",
}
TOP = ("0.8573", "0.8659")
BOTTOM = ("0.01392", "0.01410")
TAU = ("0.010099", "0.010103")
CENTRAL = ("0.01401", "0.010101")
CENTER = F("26.90320645")
COARSE_STEP = F(1, 256)
FINE_STEP = F(1, 512)
FULL_BOX_TOP = ("0.86207", "0.86210")
TOP_ONLY_BRACKET = ("0.862100", "0.862113")
CENTRAL_BRACKET = ("0.862081", "0.862095")
GAP_TICKS = 10**12
TIME_TICKS = 10**10


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def ball(value):
    value = F(value)
    return arb(value.numerator)/value.denominator


def box(bounds):
    lo, hi = map(ball, bounds)
    return lo.union(hi)


def dot(left, right):
    return sum(a*b for a, b in zip(left, right, strict=True))


def source(name):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], f"source digest: {name}")
    return path


class ThirdGenerationFlow:
    def __init__(self, reference, rows, data, flavors):
        self.reference = reference
        pi = arb.pi()
        norm = 8*pi**2
        self.count = flavors
        columns = data["GAUGE_YUKAWA"][:flavors]
        self.gauge_yukawa = tuple(tuple(ball(dot(row, col))/(32*pi**3) for col in columns)
                                  for row in rows)
        self.yukawa_self = tuple(tuple(ball(c)/norm for c in row[:flavors])
                                 for row in data["YUKAWA_SELF"][:flavors])
        self.yukawa_gauge = tuple(tuple(ball(g)/(2*pi) for g in row)
                                  for row in data["YUKAWA_GAUGE"][:flavors])
        require(all(c.overlaps(original) for (c, *_), original in
                    zip(self.gauge_yukawa, reference.c, strict=True)), "top gauge coefficients")
        require(self.yukawa_self[0][0].overlaps(reference.self_top)
                and all(a.overlaps(b) for a,b in zip(self.yukawa_gauge[0], reference.d, strict=True)),
                "top running coefficients")
        for sectors, row in zip(reference.coeffs, self.gauge_yukawa, strict=True):
            require(sum(sum(map(abs, matrix)) for _, matrix in sectors)/100
                    + sum(map(abs, row)) + reference.eps < ball("0.25"), "Lipschitz gauge row")
        for self_row, gauge_row in zip(self.yukawa_self, self.yukawa_gauge, strict=True):
            require(sum(map(abs, self_row)) + sum(map(abs, gauge_row))/100 < ball("0.25"),
                    "Lipschitz Yukawa row")
        # Each exact omitted weight is independent of the Yukawa initial data.
        # On A > 10, the inverse-A derivative row sum is bounded by the
        # same absolute coefficient sum that bounds the omitted forcing.
        self.disturbance = arb(0, reference.eps.abs_upper())

    def derivatives(self, time, state, masses, order):
        inv = tuple(1/a for a in state[:3])
        x = tuple(z.exp() for z in state[5:])
        weights = self.reference.weights(time, masses, order)

        def rows(level, inv_level, x_level, cross=None):
            gauge = []
            for sectors, yukawa in zip(self.reference.coeffs, self.gauge_yukawa, strict=True):
                readout = sum(w * (beta + dot(matrix, inv))
                              for w, (beta, matrix) in zip(weights[level], sectors, strict=True))
                if level:
                    readout += sum(w * dot(matrix, inv_level)
                                   for w, (_, matrix) in zip(weights[0], sectors, strict=True))
                if cross is not None:
                    readout += 2*sum(w * dot(matrix, cross)
                                     for w, (_, matrix) in zip(weights[1], sectors, strict=True))
                gauge.append(-readout + dot(yukawa, x_level))
            yukawa = tuple(dot(y, x_level) - dot(g, inv_level)
                           for y, g in zip(self.yukawa_self, self.yukawa_gauge, strict=True))
            return (*gauge, *yukawa)

        first = rows(0, inv, x)
        inv1 = tuple(-v*r**2 for v, r in zip(first[:3], inv, strict=True))
        second = rows(1, inv1, tuple(a*b for a,b in zip(x, first[5:], strict=True)))
        if order == 1:
            return first, second
        inv2 = tuple(2*v**2*r**3-a*r**2 for v, a, r in zip(first[:3], second[:3], inv, strict=True))
        x2 = tuple(a*(v**2+w) for a,v,w in zip(x, first[5:], second[5:], strict=True))
        return first, second, rows(2, inv2, x2, inv1)

    def tangent_rate(self, time, tube, tangent, masses):
        weights, = self.reference.weights(time, masses, 0)
        inverse_change = tuple(s/a**2 for a, s in zip(tube[:3], tangent[:3], strict=True))
        square_change = tuple(z.exp()*s for z, s in zip(tube[5:], tangent[5:], strict=True))
        error = self.disturbance*max(abs(v).abs_upper() for v in tangent[:3])
        gauge = []
        for sectors, row in zip(self.reference.coeffs, self.gauge_yukawa, strict=True):
            running = sum(w*dot(matrix, inverse_change)
                          for w, (_, matrix) in zip(weights, sectors, strict=True))
            gauge.append(running + dot(row, square_change) + error)
        yukawa = tuple(dot(g, inverse_change) + dot(y, square_change)
                       for y, g in zip(self.yukawa_self, self.yukawa_gauge, strict=True))
        return (*gauge, *yukawa)


def evolve(flow, masses, inputs, prior, *, check_tangent=False, time_step=COARSE_STEP):
    reference = flow.reference
    state = (*reference.initial[:5], *(2*y.log() for y in inputs))
    center_time = ball(CENTER)
    physical_start = (arb(prior["MU"][0])/reference.mu0).log()
    half_width = ball(prior["HALF_WIDTH"])
    window = (center_time-half_width).union(center_time+half_width)
    require(physical_start < window < reference.end, "root bracket lies in physical window")
    step = ball(time_step)
    sign_rates = None
    projected_sensitivities = []
    clock_sensitivities = []
    d12_upper = None
    tangent = (*((arb(0),)*5), arb(1), *((arb(0),)*(flow.count-1)))
    final_time = reference.end if check_tangent else center_time+half_width
    for start, stop in ((arb(0), center_time), (center_time, final_time)):
        count = int(((stop-start)/step).floor().unique_fmpz())
        for n in range(count+1):
            time = start+n*step
            h = step if n < count else stop-time
            require(0 < h <= step, "positive Taylor step")
            span = time.union(time+h)
            pad = (2*h,)*5 + (h/4,)*flow.count
            tube = tuple(v+arb(0,r) for v,r in zip(state,pad,strict=True))
            require(all(a > 10 for a in tube[:3]) and all(z < 0 for z in tube[5:]),
                    f"positive gauge and subunit Yukawa tube at {time}")
            speed, _, third = flow.derivatives(span, tube, masses, 2)
            full_speed = tuple(v+flow.disturbance for v in speed[:5])+speed[5:]
            require(all(h*abs(v) < r for v,r in zip(full_speed,pad,strict=True)),
                    f"first-exit tube at {time}")
            if not span < physical_start:
                require(full_speed[3] < 0, "strict physical-window D12 decrease")
                current = full_speed[3].upper()
                d12_upper = current if d12_upper is None else max(d12_upper, current)
            if check_tangent and not span > window:
                tangent_pad = h/2
                tangent_tube = tuple(s+arb(0,tangent_pad) for s in tangent)
                tangent_speed = flow.tangent_rate(span, tube, tangent_tube, masses)
                require(all(abs(v)*h < tangent_pad for v in tangent_speed), "tangent first-exit")
                tangent = tuple(s+h*v for s,v in zip(tangent,tangent_speed,strict=True))
            if span.overlaps(window):
                rates = full_speed[3:5]
                sign_rates = (rates if sign_rates is None else
                              tuple(a.union(b) for a,b in zip(sign_rates,rates,strict=True)))
                if check_tangent:
                    s12, s23 = tangent_tube[3:5]
                    clock_sensitivities.append(s12)
                    projected_sensitivities.append(s23-s12*rates[1]/rates[0])
            first, second = flow.derivatives(time, state, masses, 1)
            force_error = arb(0, (reference.eps*h*(h/4).exp()).abs_upper())
            state = tuple(v+h*(f+h*(a/2+h*j/6))+force_error
                          for v,f,a,j in zip(state,first,second,third,strict=True))
        if start == 0:
            center_state = state

    require(sign_rates is not None and d12_upper is not None, "root window fully covered")
    p, q = sign_rates
    d12, d23 = center_state[3:5]
    left, right = d12-half_width*p, d12+half_width*p
    require(left > 0 > right, f"D12 signs: {left}, {right}")
    root = center_time-d12/p
    gap = d23-d12*q/p
    sensitivity = clock_sensitivity = None
    if check_tangent:
        require(projected_sensitivities, "root sensitivity evaluated")
        sensitivity = max(v.upper() for v in projected_sensitivities)
        clock_sensitivity = min(v.lower() for v in clock_sensitivities)
        require(sensitivity < 0 < clock_sensitivity,
                f"strict projected and D12 top derivatives: {sensitivity}, {clock_sensitivity}")
    return root, gap, left, right, d12_upper, sensitivity, clock_sensitivity


def setup():
    original = run_path(str(source(ORIGINAL + ".py")))
    prior = run_path(str(original["source"](original["FLOW"])))
    with redirect_stdout(sys.stderr):
        reference, fixed = prior["setup"]()
    data = run_path(str(source(COEFFICIENTS)))
    require(data["YUKAWA_BOX"] == tuple(tuple(map(F, b)) for b in (TOP, BOTTOM, TAU)),
            "same literature input box as the third-generation coefficient source")
    # Match the inherited heat forcing for continuous towers and sufficient fine grids.
    shift = 6*arb(2).sqrt()*ball("93.45e-9")
    half_gap = ball("0.12").sqrt()
    require(shift < half_gap and (half_gap-shift)**2 > ball("0.11999")
            and shift < 1 and (1-shift)**2 > ball("0.99"), "outer spectral tail domain")
    reference.eps += 1000*ball(original["HEAT_ERROR"])
    witness_data = json.loads(original["source"](original["WITNESSES"]).read_text(encoding="utf-8"))
    published = json.loads(source(ORIGINAL + ".json").read_text(encoding="utf-8"))
    witnesses = {row["ordinal"]: row for row in witness_data["outer_rows"]}
    flows = tuple(ThirdGenerationFlow(reference,fixed["ROWS"],data,n) for n in (1,3))
    return original, prior, flows, fixed, witnesses, published


def record(result, ticks, mu0):
    root, gap, left, right, rate, sensitivity, clock_sensitivity = result
    output = {
        "D12_root_time_ticks": ticks(root, TIME_TICKS),
        "D12_root_scale_gev": ticks(mu0*root.exp(), 1),
        "D23_at_D12_root_ticks": ticks(gap, GAP_TICKS),
        "left_D12_ticks": ticks(left, GAP_TICKS),
        "right_D12_ticks": ticks(right, GAP_TICKS),
    }
    if sensitivity is not None:
        output.update(
            physical_D12_rate_upper_ticks=ticks(rate, TIME_TICKS)[1],
            D23_root_top_log_square_derivative_upper_ticks=ticks(sensitivity, TIME_TICKS)[1],
            D12_top_log_square_derivative_lower_ticks=ticks(clock_sensitivity, TIME_TICKS)[0],
        )
    return output


def main():
    ctx.prec, ctx.threads = 160, 1
    original, prior, (top_only, full), fixed, witnesses, published = setup()
    ticks = prior["ticks"]
    mu0 = full.reference.mu0
    other_box = (box(BOTTOM), box(TAU))
    other_central = tuple(map(ball, CENTRAL))

    def bounds(flow, masses, top, other=(), *, tangent=False, fine=False):
        initial = ball(top) if isinstance(top, str) else box(top)
        result = evolve(flow, masses, (initial, *other), prior,
                        check_tangent=tangent, time_step=FINE_STEP if fine or tangent else COARSE_STEP)
        print(f"{flow.count} flavors, top {top}, D23 {result[1].str(12)}", file=sys.stderr, flush=True)
        return result

    def endpoints(flow, masses, top, other, signs, *, fine=False):
        rows = tuple(bounds(flow, masses, y, other, fine=fine) for y in top)
        for y, sign, result in zip(top, signs, rows, strict=True):
            require(sign*result[1] > 0, f"strict D23 sign at {y}: {result[1]}")
        return rows

    def root_record(bounds, rows):
        root = rows[0][0].union(rows[1][0])
        return root, {
            "top_open_bracket": bounds,
            "time_ticks": ticks(root, TIME_TICKS),
            "scale_gev": ticks(mu0*root.exp(), 1),
            "endpoints": {y: record(row, ticks, mu0) for y, row in zip(bounds, rows, strict=True)},
        }

    actual = {}
    for n, signs in ((2852211511, (1, -1)), (1665780304, (-1, -1))):
        height, u, d, arithmetic = original["clocks"](fixed, witnesses[n], ball(prior["ETA"]))
        arithmetic.update(height_ticks=ticks(height, original["CLOCK_TICKS"]),
                          first_clock_ticks=ticks(u, original["CLOCK_TICKS"]),
                          signed_nanoturns_ticks=ticks(d*10**9, original["CLOCK_TICKS"]))
        require(arithmetic == published["actual_zeros"][str(n)]["arithmetic"],
                f"same finite arithmetic certificate at {n}")
        absolute = abs(d)*10**9
        masses = original["absolute_angle"](full.reference, absolute.lower(), absolute.upper())
        full_band = bounds(full, masses, TOP, other_box, tangent=True)
        rows = endpoints(full, masses, TOP, other_box, signs)
        actual[n] = {
            "arithmetic": arithmetic,
            "full_input_box": record(full_band, ticks, mu0),
            "top_endpoints": {y: record(row, ticks, mu0) for y, row in zip(TOP, rows, strict=True)},
        }
        if n == 1665780304:
            # The residual is decreasing, so its upper bound at the lower
            # top face covers the *entire* top band at fixed bottom and tau.
            actual[n]["uniform_D23_upper_ticks"] = ticks(rows[0][1], GAP_TICKS)[1]
            continue
        full_box_rows = endpoints(full, masses, FULL_BOX_TOP, other_box, (1, -1), fine=True)
        central_rows = endpoints(full, masses, CENTRAL_BRACKET, other_central, (1, -1), fine=True)
        baseline = bounds(top_only, masses, TOP, tangent=True)
        baseline_rows = endpoints(top_only, masses, TOP_ONLY_BRACKET, (), (1, -1), fine=True)
        central_time, central = root_record(CENTRAL_BRACKET, central_rows)
        old_time, old = root_record(TOP_ONLY_BRACKET, baseline_rows)
        delta_time = central_time-old_time
        delta_scale = mu0*(central_time.exp()-old_time.exp())
        delta_top = box(CENTRAL_BRACKET)-box(TOP_ONLY_BRACKET)
        require(F(FULL_BOX_TOP[1]) <= F(TOP_ONLY_BRACKET[0]), "full box lowers the top root")
        require(delta_time > 0 and delta_scale > 0 and delta_top < 0, "strict central shifts")
        actual[n].update(
            full_box_top_open_bracket=FULL_BOX_TOP,
            full_box_bracket_endpoints={
                y: record(row, ticks, mu0) for y, row in zip(FULL_BOX_TOP, full_box_rows, strict=True)
            },
            central_bottom_tau=central,
            top_only=old,
            top_only_full_top_band=record(baseline, ticks, mu0),
            central_minus_top_only={
                "top_ticks": ticks(delta_top, TIME_TICKS),
                "time_ticks": ticks(delta_time, TIME_TICKS),
                "scale_gev": ticks(delta_scale, 1),
            },
        )
    print(json.dumps({
        "source_sha256": SOURCES,
        "input_scale_gev": mu0,
        "physical_window_gev": prior["MU"],
        "y_top_input": TOP,
        "y_bottom_input": BOTTOM,
        "y_tau_input": TAU,
        "central_bottom_tau_input": CENTRAL,
        "coarse_maximum_time_step": str(COARSE_STEP),
        "fine_maximum_time_step": str(FINE_STEP),
        "clock_and_height_tick_denominator": original["CLOCK_TICKS"],
        "gap_tick_denominator": GAP_TICKS,
        "time_rate_and_top_shift_tick_denominator": TIME_TICKS,
        "finite_grid_heat_tolerance": str(original["HEAT_ERROR"]),
        "actual_zeros": actual,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
