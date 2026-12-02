#!/usr/bin/env python3
"""Compare exact gauge residuals at the two named outer zeta zeros."""

import json
import sys
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, arb_series, ctx

HERE = Path(__file__).resolve().parent
OUTER = "ch39-outer-actual-zero-exact-gauge.py"
GROUP = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
SOURCES = {
    OUTER: "d7bb1df1514b3441820859ecd08380d30524cf5d4feb330502957dec4fe278c4",
    GROUP: "1eb4217abf64e6b6be38a20cf39a8ce4355d8a4163844f3d20b2d48e8dd4d883",
}
GAUGE = ("0.467453", "0.63811")
COLOR = ("1.0553", "1.0613")
TOP = ("0.8573", "0.8659")
ANGLE = ("93.3795", "93.4153")  # Absolute angle in nan turns.
MU = (10**13, 10**15)
CENTER = Fraction("26.90320645")
HALF_WIDTH = Fraction("0.015625")
STEP = Fraction(1, 16)
ORDER = 5
TICKS = 10**15
CONTRAST_G3 = "1.058303"
CONTRAST = {2852211511: ("0.8649", "0.8652"), 1665780304: ("0.8576", "0.8579")}


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def ball(value):
    q = Fraction(value)
    return arb(q.numerator)/q.denominator


def box(lo, hi):
    return ball(lo).union(ball(hi))


def symmetric(x):
    return arb(0, x.abs_upper())


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def load(name):
    path = HERE/name
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], f"source digest: {name}")
    return run_path(str(path))


def ticks(x, denominator=TICKS):
    return [int((x*denominator).lower().floor().unique_fmpz()),
            int((x*denominator).upper().ceil().unique_fmpz())]


def tail_bounds(flow, fixed):
    shift = 6*arb(2).sqrt()*ball(ANGLE[1])/10**9
    require(max(abs(q) for q, *_ in flow.fields) == 6, "largest charge")
    half_gap = ball("0.12").sqrt()
    require(shift < half_gap < 1 and (half_gap-shift)**2 > ball("0.11999")
            and (1-shift)**2 > ball("0.99"), "shifted tower gaps")
    a = (arb(flow.kk)/MU[1])**2
    require(a == 400, "whole-window heat parameter")
    x = (-ball("0.99")*a).exp()
    scalar = 8*x*(1+x*x)/(1-x)**4
    dirac = ball("4.1")*(-ball("0.11999")*(a-5)).exp()
    require(scalar < ball("8.4e-172") and dirac < ball("1.1e-20"), "heat weight bounds")
    group = load(GROUP)
    fermions = [group["dirac_group"]((field[:3],)) for field in flow.fields[:5]]
    pi = arb.pi()
    eps = ball("1e-18")
    row_bounds = []
    for row, coeffs, top_coefficient in zip(fixed["ROWS"], flow.coeffs, flow.c, strict=True):
        fermion_coeffs = [
            (ball(dot(row, b))/(2*pi), tuple(ball(dot(row, column))/(8*pi**2)
                                           for column in zip(*matrix, strict=True)))
            for b, matrix in fermions
        ]
        def value_norm(coefficient):
            beta, matrix = coefficient
            return abs(beta)+sum(map(abs, matrix))/10

        scalar_norm = sum(map(value_norm, coeffs[1:]))
        fermion_norm = sum(map(value_norm, fermion_coeffs))
        forcing = scalar*scalar_norm+dirac*fermion_norm
        require(forcing < eps and scalar_norm+fermion_norm < 1000, "projected forcing")
        state_derivative = sum(sum(map(abs, matrix)) for _, matrix in coeffs)/100
        require(state_derivative+abs(top_coefficient) < ball("0.25"), "zero-layer gauge Lipschitz bound")
        row_bounds.append((forcing, scalar_norm+fermion_norm))
    require(sum(flow.d)/100+flow.self_top < ball("0.25"), "zero-layer top Lipschitz bound")
    return eps, {
        "minimum_heat_parameter": 400,
        "scalar_heat_tail_upper": "8.4e-172",
        "dirac_heat_tail_upper": "1.1e-20",
        "gauge_row_forcing_in_1e-24_ticks": [ticks(x, 10**24)[1] for x, _ in row_bounds],
        "gauge_row_heat_coefficient_norm_upper": [ticks(x, 1)[1] for _, x in row_bounds],
        "top_row_direct_forcing": 0,
    }


def initial_state(rows, g3, top):
    require(rows == ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -1, 0), (0, 1, -1)),
            "initial projection rows")
    inverse = tuple(4*arb.pi()/(g*g) for g in (*map(ball, GAUGE), g3))
    return (*(dot(row, inverse) for row in rows), 2*top.log())


def mass_data(flow, angle):
    # M^2(d)/mu0^2 and its derivative with respect to 10^9 |d|.
    rows = []
    for q, _, _, _, mass in flow.fields:
        coefficient = 2*ball(Fraction(q*flow.kk, flow.mu0*10**9))**2
        rows.append((ball(Fraction(mass, flow.mu0))**2+coefficient*angle**2,
                     2*coefficient*angle))
    return tuple(rows)


def heat_series(flow, t, masses, order, varied):
    masses_only = tuple(m for m, _ in masses)
    weights, = flow.weights(t, masses_only, 0)
    time_factor = (-2*t).exp()
    shifted_time = arb_series([0, -2], prec=order).exp()
    weight_series = [arb_series([1], prec=order)]
    variation_series = [arb_series([], prec=order)] if varied else []
    for (mass, derivative), weight in zip(masses, weights[1:], strict=True):
        x = mass*time_factor
        x_series = arb_series([0, *(-x*shifted_time).coeffs()[1:]], prec=order)
        series = weight*x_series.exp()
        weight_series.append(series)
        if varied:
            variation_series.append(-derivative*time_factor*shifted_time*series)
    return weight_series, variation_series


def jets(flow, t, state, masses, degree, varied):
    """Taylor coefficients of the zero-layer flow and its absolute-angle derivative."""
    weights, weights_angle = heat_series(flow, t, masses, degree, varied)
    series = [[v] for v in state]
    for order in range(degree):
        precision = order+1
        inverse = [1/arb_series(a, prec=precision) for a in series[:3]]
        top = arb_series(series[5], prec=precision).exp()
        if varied:
            inverse_angle = [-arb_series(a, prec=precision)*inv*inv
                             for a, inv in zip(series[6:9], inverse, strict=True)]
            top_angle = arb_series(series[11], prec=precision)*top
        next_terms, next_angles = [], []
        for i, row in enumerate(flow.coeffs):
            slope = flow.c[i]*top
            if varied:
                slope_angle = flow.c[i]*top_angle
            for j, (beta, matrix) in enumerate(row):
                rate = beta+dot(matrix, inverse)
                slope -= weights[j]*rate
                if varied:
                    slope_angle -= weights_angle[j]*rate+weights[j]*dot(matrix, inverse_angle)
            next_terms.append(slope[order]/precision)
            if varied:
                next_angles.append(slope_angle[order]/precision)
        next_terms.append((flow.self_top*top-dot(flow.d, inverse))[order]/precision)
        if varied:
            next_angles.append((flow.self_top*top_angle-dot(flow.d, inverse_angle))[order]/precision)
        for coefficients, term in zip(series, (*next_terms, *next_angles), strict=True):
            coefficients.append(term)
    return series


def evaluate(coefficients, remainder, h):
    value = remainder
    for coefficient in reversed(coefficients):
        value = coefficient+h*value
    return value


def physical(state):
    return all(a > 10 for a in state[:3]) and state[5] < 0


def evolve(flow, masses, initial, eps, varied):
    # Exact-time Taylor steps enclose the truncated flow and its variational IVP.
    # The state tubes also contain the full flow, by the global comparison bound.
    comparison = 4*eps*((flow.end/4).exp()-1)
    state = initial+((arb(0),)*6 if varied else ())
    pads = (ball("0.25"),)*5+(ball("0.10"),)+((ball("0.05"),)*6 if varied else ())
    physical_start = (arb(MU[0])/flow.mu0).log()
    center = ball(CENTER)
    window = box(CENTER-HALF_WIDTH, CENTER+HALF_WIDTH)
    require(physical_start < window < flow.end, "physical root bracket")
    physical_slope = None
    segments = ((Fraction(0), center), (CENTER, flow.end)) if varied else ((Fraction(0), center),)
    step = STEP if varied else STEP/2
    for start, stop in segments:
        count = int(((stop-ball(start))/ball(step)).floor().unique_fmpz())
        for j in range(count+1):
            t = ball(start+j*step)
            h = ball(step) if j < count else stop-t
            require(0 < h <= ball(step), "strict positive step")
            span = t.union(t+h)
            tube = tuple(x+symmetric(p) for x, p in zip(state, pads, strict=True))
            require(physical(tube), "physical first-exit tube")
            remainder = jets(flow, span, tube, masses, ORDER+1, varied)
            require(all(h*abs(row[1])+comparison < pad
                        for row, pad in zip(remainder, pads, strict=True)), "strict first-exit margins")
            if varied and not span < physical_start:
                slope = remainder[3][1]+symmetric(eps)
                require(slope < 0, "strict whole-window D12 time slope")
                upper = slope.upper()
                physical_slope = upper if physical_slope is None else max(physical_slope, upper)
            polynomial = jets(flow, t, state, masses, ORDER, varied)
            state = tuple(evaluate(coef, bound[-1], h)
                          for coef, bound in zip(polynomial, remainder, strict=True))
        if start == 0:
            at_center = state

    tube = tuple(x+symmetric(p) for x, p in zip(at_center, pads, strict=True))
    require(physical(tube), "physical two-sided root tube")
    speed = tuple(row[1] for row in jets(flow, window, tube, masses, 1, varied))
    half = ball(HALF_WIDTH)
    require(all(half*abs(v)+comparison < pad for v, pad in zip(speed, pads, strict=True)),
            "strict two-sided first-exit test")
    d12, d23 = at_center[3:5]
    left, right = d12-half*speed[3], d12+half*speed[3]
    require(left > comparison and right < -comparison and speed[3]+eps < 0,
            f"D12 root face signs for both flows: {left}, {right}")
    disturbance = symmetric(comparison)
    full_root = center-(d12+disturbance)/(speed[3]+symmetric(eps))
    root = center-d12/speed[3]
    require(window.contains(root) and window.contains(full_root), "initial root enclosures")
    # Refine the shared local tube around both root times before taking the ratio.
    for _ in range(3):
        span = center.union(root).union(full_root)
        improved_tube = tuple(x+(span-center)*v+(disturbance if i < 6 else arb(0))
                              for i, (x, v) in enumerate(zip(at_center, speed, strict=True)))
        require(physical(improved_tube), "physical refined root tube")
        local_speed = tuple(row[1] for row in jets(flow, span, improved_tube, masses, 1, varied))
        speed = tuple(a.intersection(b) for a, b in zip(speed, local_speed, strict=True))
        root = center-d12/speed[3]
        full_root = center-(d12+disturbance)/(speed[3]+symmetric(eps))
        require(window.contains(root) and window.contains(full_root), "refined root enclosures")
    ratio = speed[4]/speed[3]
    full_ratio = (speed[4]+symmetric(eps))/(speed[3]+symmetric(eps))
    require(abs(ratio) < 2 and abs(full_ratio) < 2, "bound on the local time-slope ratios")
    full_gap = d23+disturbance-(d12+disturbance)*full_ratio
    result = {
        "full_root_time_ticks": ticks(full_root),
        "full_root_scale_gev": ticks(flow.mu0*full_root.exp(), 1),
        "full_D12_faces_ticks": [ticks(left+disturbance), ticks(right+disturbance)],
        "full_residual_ticks": ticks(full_gap),
    }
    if varied:
        require(physical_slope is not None, "physical window covered")
        # These derivatives are for the zero-layer flow. Full roots are compared
        # in value using the independently verified, uniform forcing bound.
        derivative = improved_tube[10]-ratio*improved_tube[9]
        result.update(
            truncated_angle_derivative_ticks=ticks(derivative),
            truncated_D12_angle_ticks=ticks(improved_tube[9]),
            truncated_D23_angle_ticks=ticks(improved_tube[10]),
            full_window_D12_rate_upper_ticks=ticks(physical_slope)[1],
            full_residual_error_upper_ticks=ticks(3*comparison)[1],
        )
        return result, derivative, comparison
    return result, full_gap


def main():
    ctx.prec, ctx.threads = 160, 1
    outer = load(OUTER)
    prior = run_path(str(outer["source"](outer["FLOW"])))
    with redirect_stdout(sys.stderr):
        flow, fixed = prior["setup"]()
    require(prior["TOP"] == TOP and prior["MU"] == MU, "inherited input and physical windows")
    gauge_init = initial_state(fixed["ROWS"], ball("1.0583"), box(*TOP))
    require(all(a.overlaps(b) for a, b in zip(gauge_init, flow.initial, strict=True)),
            "all six inherited initial coordinates")
    eps, tails = tail_bounds(flow, fixed)
    raw = json.loads(outer["source"](outer["WITNESSES"]).read_text(encoding="utf-8"))
    data = {}
    angles = {}
    for row in raw["outer_rows"]:
        n = row["ordinal"]
        if n not in CONTRAST:
            continue
        height, u, d, arithmetic = outer["clocks"](fixed, row, ball(prior["ETA"]))
        angle = abs(d)*10**9
        require(ball(ANGLE[0]) < angle < ball(ANGLE[1]), "named angles inside variation interval")
        angles[n] = angle
        data[n] = dict(arithmetic, height_ticks=ticks(height), first_clock_ticks=ticks(u),
                       signed_angle_nanoturn_ticks=ticks(d*10**9))
    high, low = 2852211511, 1665780304
    angle_gap = angles[high]-angles[low]
    require(angle_gap > 0, "ordered absolute angles")
    print("rechecked both numbered zero isolates", file=sys.stderr, flush=True)

    state = initial_state(fixed["ROWS"], box(*COLOR), box(*TOP))
    whole, derivative, error = evolve(flow, mass_data(flow, box(*ANGLE)), state, eps, True)
    print("whole box angle derivative", derivative, file=sys.stderr, flush=True)
    require(derivative > 0, f"positive angle derivative: {derivative}")
    difference = angle_gap*derivative+symmetric(6*error)
    require(difference > 0, f"strict separation of the full residuals: {difference}")

    contrast = {}
    for n, bracket in CONTRAST.items():
        require(Fraction(TOP[0]) < Fraction(bracket[0]) < Fraction(bracket[1]) < Fraction(TOP[1]),
                "internal top bracket")
        endpoints = {}
        for y, sign in zip(bracket, (1, -1), strict=True):
            state = initial_state(fixed["ROWS"], ball(CONTRAST_G3), ball(y))
            record, residual = evolve(flow, mass_data(flow, angles[n]), state, eps, False)
            require(residual*sign > 0, f"opposite signs at {n}, y={y}: {residual}")
            endpoints[y] = record
        contrast[n] = {"open_top_bracket": bracket, "endpoints": endpoints}
        print(f"certified opposite contrast endpoint signs for {n}", file=sys.stderr, flush=True)

    print(json.dumps({
        "sources": SOURCES,
        "tick_denominator": TICKS,
        "physical_window_gev": MU,
        "initial_g1_g2": GAUGE,
        "initial_g3_closed_interval": COLOR,
        "initial_y_top_closed_interval": TOP,
        "absolute_angle_closed_interval_nanoturns": ANGLE,
        "ordinals_in_difference_order": [high, low],
        "angle_difference_nanoturn_ticks": ticks(angle_gap),
        "arithmetic": data,
        "heat_tail": tails,
        "time_center": str(CENTER),
        "time_face_half_width": str(HALF_WIDTH),
        "whole_rectangle_maximum_step": str(STEP),
        "contrast_maximum_step": str(STEP/2),
        "taylor_order": ORDER,
        "whole_rectangle": whole,
        "full_residual_difference_ticks": ticks(difference),
        "contrast_initial_g3": CONTRAST_G3,
        "contrast": contrast,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
