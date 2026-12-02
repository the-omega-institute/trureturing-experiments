#!/usr/bin/env python3
"""Certify signed D23 on the only D12 zero for two fixed zeta ordinals."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
ANGLE_SOURCE = "ch39-three-scale-reflected-zero-pairs.py"
ANGLE_SHA = "9b2a8ed01d3855e841b8c79a0f9aa55bb5cef98a2ab6a3b333d6f5dc39171473"
FLOW_SOURCE = "ch39-two-fixed-mass-all-scale-low-angle.py"
FLOW_SHA = "d267256f805c36ec84c877605cd223679d4714fb625c38588bb995b00f0a85a3"
MU_LO, MU_HI = 10**13, 10**15
TOP = ("0.8573", "0.8659")
STEP = F(1, 128)
RADIUS = F("6.816e-9")
HALF_WIDTH = F("0.001")
SLOPE_RATIO = F("1.02")
GRID_ERROR = F("4.01e-11")
# Ordinal, time center, outward bounds for t, energy in GeV, signed D23,
# and a common lower bound on the continuous and sufficiently-fine-grid spread.
CASES = {
    17407131733: (
        F("26.62457383"), ("26.625016", "26.625112"),
        ("3.65676e14", "3.65713e14"), ("-0.000700", "-0.000450"), F("0.000220"),
    ),
    9246927185: (
        F("26.6508"), ("26.650530", "26.650626"),
        ("3.75126e14", "3.75164e14"), ("0.000056", "0.000300"), F("0.000027"),
    ),
}


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def ball(value):
    value = F(value)
    return arb(value.numerator)/value.denominator


def load(name, digest):
    path = HERE/name
    require(sha256(path.read_bytes()).hexdigest() == digest, f"source digest: {name}")
    return run_path(str(path))


def verify_model(flow, fixed):
    require(flow.fields == fixed["FIELDS"] and (flow.kk, flow.mu0) == (2*10**16, 1000),
            "original scalar rows and scales")
    require(fixed["ROWS"][3:] == ((1, -1, 0), (0, 1, -1)), "original difference rows")
    require(sum(w*c*n for _, w, c, n, _ in flow.fields) == 168, "scalar component count")
    require(flow.end.overlaps((arb(MU_HI)/flow.mu0).log()), "physical window end")
    # The inherited tower bound uses only these two gap inequalities after
    # verifying the untwisted constants. Recheck them for the larger angle.
    shift = max(abs(field[0]) for field in flow.fields)*arb(2).sqrt()*ball(RADIUS)
    half_gap = ball("0.12").sqrt()
    require(shift < min(arb(1), half_gap)
            and (half_gap-shift)**2 > ball("0.11999")
            and (1-shift)**2 > ball("0.99"), "spectral bounds on the enlarged angle domain")
    grid_error = 4*(1000*ball("1e-17")+2*flow.eps)*((flow.end/4).exp()-1)
    require(grid_error < ball(GRID_ERROR), "full-window finite-grid comparison")


def evolve(flow, angle, center, top):
    masses = tuple(ball(F(m*m, flow.mu0**2))+2*(q*(flow.kk//flow.mu0)*angle)**2
                   for q, _, _, _, m in flow.fields)
    state = (*flow.initial[:-1], 2*top.log())
    disturbance = arb(0, flow.eps.abs_upper())
    center_time = ball(center)
    root_lo, root_hi = (ball(center-HALF_WIDTH), ball(center+HALF_WIDTH))
    root_window = root_lo.union(root_hi)
    physical_start = (arb(MU_LO)/flow.mu0).log()
    physical_window = physical_start.union(flow.end)
    require(physical_start < root_lo < center_time < root_hi < flow.end, "physical root bracket")
    gauge_min, top_max = arb(100), arb(-1)
    rates = None
    for start, stop in ((F(0), center_time), (center, flow.end)):
        step = ball(STEP)
        count = int(((stop-ball(start))/step).floor().unique_fmpz())
        for index in range(count+1):
            t = ball(start+index*STEP)
            h = step if index < count else stop-t
            require(0 < h <= step, "positive full or final time step")
            span = t.union(t+h)
            tube = tuple(x+arb(0, flow.pad) for x in state)
            require(all(a > 10 for a in tube[:3]) and tube[-1] < 0, "physical ODE tube")
            gauge_min = min(gauge_min, *(a.lower() for a in tube[:3]))
            top_max = max(top_max, tube[-1].upper())
            speed, _, third = flow.derivatives(span, tube, masses, 2)
            require(all(h*(abs(v)+flow.eps) < flow.pad for v in speed), "first-exit tube")
            difference_rates = tuple(v+disturbance for v in speed[3:5])
            if span.overlaps(physical_window):
                require(all(v < 0 for v in difference_rates), "both differences strictly decrease")
            if span.overlaps(root_window):
                rates = (difference_rates if rates is None else
                         tuple(a.union(b) for a, b in zip(rates, difference_rates, strict=True)))
            first, second = flow.derivatives(t, state, masses, 1)
            remainder = arb(0, (flow.eps*h*(h/4).exp()).abs_upper())
            state = tuple(x+h*(v+h*(a/2+h*j/6))+remainder
                          for x, v, a, j in zip(state, first, second, third, strict=True))
        if start == 0:
            center_d12, center_d23 = state[3:5]
    require(gauge_min > 10+ball(GRID_ERROR) and top_max < -ball(GRID_ERROR),
            "first-exit margin for finite-grid comparison")
    print("  minimum A_i / maximum z in all time tubes:",
          gauge_min.str(14), top_max.str(14), flush=True)
    return center_d12, center_d23, rates


def certify(flow, n, angle, top):
    center, time_bounds, mu_bounds, gap_bounds, spread_floor = CASES[n]
    d12, d23, (rate12, rate23) = evolve(flow, angle, center, top)
    ratio = rate23/rate12
    require(rate12 < 0 and 0 < ratio < ball(SLOPE_RATIO), "local average slope ratio")
    faces = (d12-ball(HALF_WIDTH)*rate12, d12+ball(HALF_WIDTH)*rate12)
    face_margin = ball(spread_floor+2*GRID_ERROR)
    require(faces[0] > face_margin and faces[1] < -face_margin, "D12 time-face signs and margins")

    # Integrate from the common center to the unique D12 root. Each average
    # derivative lies in the stepwise enclosure, including the full tower tail.
    root_time = ball(center)-d12/rate12
    root_mu = flow.mu0*root_time.exp()
    gap = d23-d12*ratio
    for name, value, bounds in (("t12", root_time, time_bounds),
                                ("mu12/GeV", root_mu, mu_bounds),
                                ("D23(t12)", gap, gap_bounds)):
        print(f"  {name} ({value.lower().str(17)}, {value.upper().str(17)})", flush=True)
        require(ball(bounds[0]) < value < ball(bounds[1]), f"{n}: strict {name} enclosure")

    residual_floor = min(abs(F(bound)) for bound in gap_bounds)
    require(abs(gap) > ball(residual_floor), "nonzero D23 at the only D12 root")
    # Anywhere in the local bracket, |D23(t12)| <= (1+SLOPE_RATIO)*Delta(t).
    # Outside it, monotonic D12 and the face margins alone already suffice.
    require(ball(residual_floor/(1+SLOPE_RATIO)) > face_margin,
            "spread floor over the full window even after finite-grid perturbation")
    print("  full-window continuous and sufficiently fine finite-grid Delta >", float(spread_floor),
          flush=True)


def main():
    ctx.prec, ctx.threads = 192, 1
    clock = load(ANGLE_SOURCE, ANGLE_SHA)
    cert = clock["check_source"]()
    source = load(FLOW_SOURCE, FLOW_SHA)
    prior, fixed, group = (source["load"](source[key]) for key in ("PRIOR", "FIXED", "GROUP"))
    require(prior["TOP"] == TOP, "original full top band")
    flow = source["make_flow"](prior, fixed, group)
    verify_model(flow, fixed)
    top = ball(TOP[0]).union(ball(TOP[1]))
    print(f"physical window = [{MU_LO}, {MU_HI}] GeV, top input = {TOP}", flush=True)
    for _, _, n, k, endpoints, bounds, _ in clock["WITNESSES"]:
        if n in CASES:
            angle = clock["isolate_angle"](cert, n, k, endpoints, bounds)
            require(-ball(RADIUS) < angle < 0, "actual signed angle")
            certify(flow, n, angle, top)


if __name__ == "__main__":
    main()
