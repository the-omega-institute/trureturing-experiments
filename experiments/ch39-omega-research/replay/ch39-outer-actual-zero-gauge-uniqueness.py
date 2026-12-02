#!/usr/bin/env python3
"""Enclose the variational flow and unique top input for zeta zero 2852211511."""

import json
import sys
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
EXISTENCE = "ch39-outer-actual-zero-exact-gauge.py"
GROUP = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
SOURCES = {
    EXISTENCE: "d7bb1df1514b3441820859ecd08380d30524cf5d4feb330502957dec4fe278c4",
    GROUP: "1eb4217abf64e6b6be38a20cf39a8ce4355d8a4163844f3d20b2d48e8dd4d883",
}
ORDINAL = 2852211511
STEP = F(1, 64)
VARIATION_ORDER = 5
POINT_ORDER = 8
CENTER = F("26.903202989601")
HALF_WIDTH = F("0.0003")
SENS_PAD = F(1, 16)
SENS_CAP = 8
LIPSCHITZ = 2
TOP_CENTER = "0.8616"
TOP_CENTER_TIME = F("26.903199703147")
TOP_BRACKET = ("0.8621062783", "0.8621062787")
TICKS = 10**15


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def ball(value):
    value = F(value)
    return arb(value.numerator)/value.denominator


def box(lo, hi):
    return ball(lo).union(ball(hi))


def symmetric(value):
    return arb(0, value.abs_upper())


def load(name):
    path = HERE/name
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], f"source digest: {name}")
    return run_path(str(path))


def dot(left, right):
    return sum(a*b for a, b in zip(left, right, strict=True))


def heat_series(flow, t, masses, degree):
    # At each base time, x(t+v)=x(t) exp(-2v) and w'=2xw.
    x = tuple(m*(-2*t).exp() for m in masses)
    weights, = flow.weights(t, masses, 0)
    coefficients = [(arb(1), *([arb(0)]*degree))]
    for initial, w in zip(x, weights[1:], strict=True):
        series = [w]
        two_x = [2*initial]
        for k in range(1, degree):
            two_x.append(-2*two_x[-1]/k)
        for k in range(degree):
            series.append(sum(two_x[j]*series[k-j] for j in range(k+1))/(k+1))
        coefficients.append(tuple(series))
    return tuple(zip(*coefficients, strict=True))


def reciprocal_term(series, reciprocal, n):
    return -reciprocal[0]*sum(series[k]*reciprocal[n-k] for k in range(1, n+1))


def jets(flow, t, state, masses, degree, varied):
    """Taylor coefficients of the truncated state and its directional derivative."""
    coefficients = [[value] for value in state]
    gauge = coefficients[:3]
    top = coefficients[5]
    inverse = [[1/a[0]] for a in gauge]
    exponential = [top[0].exp()]
    if varied:
        gauge_s = coefficients[6:9]
        top_s = coefficients[11]
        inverse_s = [[] for _ in gauge_s]
        exponential_s = []
    weights = heat_series(flow, t, masses, degree-1)
    matrices = []
    betas = []

    for n, weight in enumerate(weights):
        matrices.append(tuple(tuple(dot(weight, column) for column in zip(
            *(matrix for _, matrix in row), strict=True)) for row in flow.coeffs))
        betas.append(tuple(dot(weight, (beta for beta, _ in row)) for row in flow.coeffs))

        if n:
            for series, reciprocal in zip(gauge, inverse, strict=True):
                reciprocal.append(reciprocal_term(series, reciprocal, n))
            exponential.append(sum(k*top[k]*exponential[n-k] for k in range(1, n+1))/n)
        if varied:
            for series, reciprocal, tangent, result in zip(gauge, inverse, gauge_s, inverse_s, strict=True):
                product_at_n = sum(tangent[k]*reciprocal[n-k] for k in range(n+1))
                result.append(-reciprocal[0]*(product_at_n + sum(
                    series[k]*result[n-k] for k in range(1, n+1))))
            exponential_s.append(sum(top_s[k]*exponential[n-k] for k in range(n+1)))

        def gauge_coefficient(row, reciprocal, exp_series):
            return (-sum(dot(matrices[k][row], (series[n-k] for series in reciprocal))
                         for k in range(n+1)) + flow.c[row]*exp_series[n])

        for j in range(5):
            coefficients[j].append((gauge_coefficient(j, inverse, exponential)-betas[n][j])/(n+1))
        top.append((flow.self_top*exponential[n]-dot(flow.d, (r[n] for r in inverse)))/(n+1))
        if varied:
            for j in range(5):
                coefficients[6+j].append(gauge_coefficient(j, inverse_s, exponential_s)/(n+1))
            top_s.append((flow.self_top*exponential_s[n]-dot(flow.d, (r[n] for r in inverse_s)))/(n+1))
    return coefficients


def bounds(flow, fixed, existence):
    group = load(GROUP)
    abs_angle = ball("93.45")/10**9
    shift = max(abs(q) for q, *_ in flow.fields)*arb(2).sqrt()*abs_angle
    gap = ball("0.12").sqrt()
    require(shift < gap < 1 and (gap-shift)**2 > ball("0.11999")
            and (1-shift)**2 > ball("0.99"), "tail bounds extend to the named angle")

    # The inherited setup checks the full-tower forcing at these two spectral gaps.
    # Recompute the projected matrix norms to bound the separate Jacobian tail.
    tails = (ball("8.4e-172"),)*len(flow.fields)+(ball("1.1e-20"),)*5
    finite_grid = ball(existence["HEAT_ERROR"])
    value_eps, jac_eps = ball("1e-18")+1000*finite_grid, ball("1e-19")+100*finite_grid
    pi = arb.pi()
    dirac = [group["dirac_group"]((field[:3],)) for field in flow.fields[:5]]
    for i, row in enumerate(fixed["ROWS"]):
        light = flow.coeffs[i][1:]
        heavy = tuple((ball(dot(row, beta))/(2*pi),
                       tuple(ball(dot(row, col))/(8*pi**2) for col in zip(*mat, strict=True)))
                      for beta, mat in dirac)
        coefficients = (*light, *heavy)
        value_norms = [abs(beta)+sum(map(abs, mat))/10 for beta, mat in coefficients]
        jac_norms = [sum(map(abs, mat))/100 for _, mat in coefficients]
        require(dot(tails, value_norms) < ball("1e-18") and dot(tails, jac_norms) < ball("1e-19"),
                "separate uniform continuous heat forcing and Jacobian bounds")
        require(sum(value_norms) < 1000 and sum(jac_norms) < 100,
                "separate finite-grid heat forcing and Jacobian bounds")
        matrix_norm = sum(sum(map(abs, mat)) for _, mat in flow.coeffs[i])
        require(matrix_norm/100+abs(flow.c[i]) < ball("0.25")
                and ball("0.25")+SENS_CAP*(matrix_norm/500+abs(flow.c[i])) < LIPSCHITZ,
                "truncated augmented gauge row Lipschitz bound")
    top_matrix_norm = sum(flow.d)
    require(top_matrix_norm/100+flow.self_top < ball("0.25")
            and ball("0.25")+SENS_CAP*(top_matrix_norm/500+flow.self_top) < LIPSCHITZ,
            "truncated augmented top row Lipschitz bound")
    return value_eps, jac_eps


def evolve(flow, masses, errors, y, center, varied):
    order = VARIATION_ORDER if varied else POINT_ORDER
    state = (*flow.initial[:5], 2*y.log())
    if varied:
        # Differentiate with respect to z(0)=2 log(y), then rescale by 2/y.
        state += (*(arb(0) for _ in range(5)), arb(1))
    pads = (flow.pad,)*6 + ((ball(SENS_PAD),)*6 if varied else ())
    value_eps, jac_eps = errors
    direct = (value_eps,)*6 + ((SENS_CAP*jac_eps,)*6 if varied else ())
    eps = max(d.abs_upper() for d in direct)
    physical_start = (arb(10**13)/flow.mu0).log()
    time_face = box(center-HALF_WIDTH, center+HALF_WIDTH)
    physical_slope = None
    c = ball(center)
    require(physical_start < time_face < flow.end, "strictly interior root window")
    segments = [(arb(0), c)]
    if varied:
        segments.append((c, flow.end))
    for start, end in segments:
        step = ball(STEP)
        count = int(((end-start)/step).floor().unique_fmpz())
        for j in range(count+1):
            t = start+j*step
            h = step if j < count else end-t
            require(0 < h <= step, "positive full or final step")
            span = t.union(t+h)
            tube = tuple(x+symmetric(pad) for x, pad in zip(state, pads, strict=True))
            require(physical_tube(tube), "physical flow and variation tube")
            remainder = jets(flow, span, tube, masses, order+1, varied)
            require(all(h*(abs(row[1])+error) < pad
                        for row, error, pad in zip(remainder, direct, pads, strict=True)),
                    "first-exit check for both full and truncated flows")
            if varied and not span < physical_start:
                slope = remainder[3][1]+symmetric(value_eps)
                require(slope < 0, "strict full-window D12 time slope")
                upper = slope.upper()
                physical_slope = upper if physical_slope is None else max(upper, physical_slope)
            polynomial = jets(flow, t, state, masses, order, varied)
            perturbation = symmetric(eps*h*(LIPSCHITZ*h).exp())
            state = tuple(
                evaluate(row, r[-1], h)+perturbation for row, r in zip(polynomial, remainder, strict=True))
        if start.is_zero():
            at_center = state

    gap, root, tube, rates, faces = locate(flow, masses, direct, at_center, c, time_face, pads, varied)
    result = {"scale_gev": ticks(flow.mu0*root.exp(), 1), "time_ticks": ticks(root, TICKS),
              "D23_ticks": ticks(gap, TICKS), "D12_faces_ticks": [ticks(v, TICKS) for v in faces]}
    if varied:
        require(physical_slope is not None, "covered full physical time window")
        s12, s23 = (tube[k]*2/y for k in (9, 10))
        rate12, rate23 = rates[3:5]
        residual_derivative = s23-rate23/rate12*s12
        require(residual_derivative < 0 and s12 > 0,
                f"strict negative reduced derivative and increasing t12: {residual_derivative}, {s12}")
        result.update(
            D12_y_ticks=ticks(s12, TICKS), D23_y_ticks=ticks(s23, TICKS),
            D12_time_ticks=ticks(rate12, TICKS), D23_time_ticks=ticks(rate23, TICKS),
            D12_physical_time_slope_upper_ticks=ticks(physical_slope, TICKS)[1],
            reduced_derivative_ticks=ticks(residual_derivative, TICKS),
        )
    return result, gap, root


def physical_tube(tube):
    return (all(a > 10 for a in tube[:3]) and tube[5] < 0
            and all(abs(s) < SENS_CAP for s in tube[6:]))


def locate(flow, masses, direct, state, center, window, pads, varied):
    # A separate two-sided time tube keeps the rate at a point evaluation tight.
    tube = tuple(x+symmetric(pad) for x, pad in zip(state, pads, strict=True))
    require(physical_tube(tube), "physical local root tube")

    def rates(span, tube):
        return tuple(row[1]+symmetric(error) for row, error in zip(
            jets(flow, span, tube, masses, 1, varied), direct, strict=True))

    speed = rates(window, tube)
    half = ball(HALF_WIDTH)
    require(all(half*abs(v) < pad for v, pad in zip(speed, pads, strict=True)),
            "two-sided first-exit root tube")
    d12, d23 = state[3:5]
    faces = d12-half*speed[3], d12+half*speed[3]
    require(faces[0] > 0 > faces[1] and speed[3] < 0, "bracket the unique D12 root")
    for _ in range(3):
        root = center-d12/speed[3]
        require(window.contains(root), "root lies inside the checked time faces")
        span = center.union(root)
        tube = tuple(x+(span-center)*v for x, v in zip(state, speed, strict=True))
        require(physical_tube(tube), "physical refined root tube")
        speed = rates(span, tube)
        require(speed[3] < 0, "root interval time slope")
    root = center-d12/speed[3]
    gap = d23-d12*(speed[4]/speed[3])
    return gap, root, tube, speed, faces


def evaluate(coefficients, remainder, h):
    result = remainder
    for coefficient in reversed(coefficients):
        result = coefficient+h*result
    return result


def ticks(value, scale):
    scaled = value*scale
    return [int(scaled.lower().floor().unique_fmpz()), int(scaled.upper().ceil().unique_fmpz())]


def main():
    ctx.prec, ctx.threads = 160, 1
    existence = load(EXISTENCE)
    prior = run_path(str(existence["source"](existence["FLOW"])))
    with redirect_stdout(sys.stderr):
        flow, fixed = prior["setup"]()
    data = json.loads(existence["source"](existence["WITNESSES"]).read_text(encoding="utf-8"))
    row, = (r for r in data["outer_rows"] if r["ordinal"] == ORDINAL)
    height, u, d, arithmetic = existence["clocks"](fixed, row, ball(prior["ETA"]))
    absolute = abs(d)*10**9
    masses = existence["absolute_angle"](flow, absolute.lower(), absolute.upper())
    full_errors = bounds(flow, fixed, existence)
    continuous_errors = (ball("1e-18"), ball("1e-19"))
    require(F(prior["TOP"][0]) < F(TOP_CENTER) < F(TOP_BRACKET[0])
            < F(TOP_BRACKET[1]) < F(prior["TOP"][1]), "strictly interior top bracket")
    whole, _, _ = evolve(flow, masses, full_errors, box(*prior["TOP"]), CENTER, True)
    print("certified full-window D12 slope and reduced derivative", file=sys.stderr, flush=True)

    nominal, nominal_gap, _ = evolve(
        flow, masses, continuous_errors, ball(TOP_CENTER), TOP_CENTER_TIME, False)
    require(nominal_gap > 0, "strictly positive residual at nominal top input")
    print("certified nominal residual", file=sys.stderr, flush=True)

    endpoints = {}
    for y, sign in zip(TOP_BRACKET, (1, -1), strict=True):
        result, gap, _ = evolve(flow, masses, continuous_errors, ball(y), CENTER, False)
        require(sign*gap > 0, f"strict opposite top endpoint sign at {y}: {gap}")
        endpoints[y] = result
        print(f"certified top bracket endpoint {y}", file=sys.stderr, flush=True)

    lo, hi = (endpoints[y] for y in TOP_BRACKET)
    print(json.dumps({
        "sources": SOURCES, "ordinal": ORDINAL, "arithmetic": arithmetic,
        "first_clock_ticks": ticks(u, TICKS), "signed_nanoturns_ticks": ticks(d*10**9, TICKS),
        "top_input_interval": prior["TOP"], "physical_window_gev": prior["MU"],
        "step": str(STEP), "variation_taylor_order": VARIATION_ORDER,
        "point_taylor_order": POINT_ORDER, "tick_denominator": TICKS,
        "continuum_value_and_jacobian_error": ["1e-18", "1e-19"],
        "grid_heat_tolerance": str(existence["HEAT_ERROR"]),
        "whole_top_interval": whole,
        "continuum_nominal_top": {"top": TOP_CENTER, **nominal},
        "continuum_endpoints": endpoints,
        "continuum_unique_crossing": {
            "top_interval": TOP_BRACKET,
            "top_correction_ticks": [int((F(y)-F(TOP_CENTER))*TICKS) for y in TOP_BRACKET],
            "scale_gev": [lo["scale_gev"][0], hi["scale_gev"][1]],
            "time_ticks": [lo["time_ticks"][0], hi["time_ticks"][1]],
        },
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
