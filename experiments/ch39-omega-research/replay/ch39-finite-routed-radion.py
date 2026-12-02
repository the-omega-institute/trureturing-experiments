"""Replay the finite routed Wilson/radion Hessian and common gauge scale."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCES = {
    "ch39-finite-routed-wilson-trace.py":
        "172df6849f70abccbaf823113bfd0e31db5d6df22e68b6914c7eeaf5e3f218d9",
    "ch39-positive-winding-vacuum.py":
        "50a5fdc35e491af2349d6b45f5a7f067eb9785d999327ce6485cace2d6a3c548",
}
VACUUM = F("1e-8")
SCALE_DRIFT = F("5e-5")


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def load(name):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], f"source digest: {name}")
    return run_path(str(path))


def check_hessian(trace, positive, radion, fields):
    ball, box = trace["ball"], trace["box"]
    stiffness = trace["matter_bounds"]()
    tilt = trace["tilt"]
    lo, hi = trace["ANGLES"]
    lam = ball(F(radion["MASS"], radion["M0"]))
    require(F(radion["MASS"], radion["M0"]) == trace["LAMBDA"],
            "same reference coupling")
    senders, receivers = trace["SENDERS"], trace["RECEIVERS"]
    marks = senders * receivers
    require((senders, receivers, marks) == (21, 29, 609), "finite route sizes")
    n = senders * marks
    left, right = trace["at_609"](lo, True), trace["at_609"](hi, True)
    la, ra, va = left
    lb, rb, vb = right
    endpoints = ((lo, ra, "-7.4e-13", "-7.1e-13"), (hi, rb, "6.1e-13", "6.5e-13"))
    for angle, response, lower, upper in endpoints:
        derivative = trace["derivative"](angle, response, stiffness)
        require(ball(lower) < derivative < ball(upper), f"strict angular face at {angle}")
    require(0 < la < lb and 0 < ra < rb and va > 0 and vb > 0, "positive finite trace data")

    # The same log-convex centered numerator and endpoint tangents as bf4922.
    response_change = rb - ra
    variance_ceiling = (max(va.upper(), vb.upper()) + n*response_change**2/4) * (
        n*(tilt(hi)-tilt(lo))*response_change/4).exp()
    # Pair representation of the variance. For any two tilts in the box, each
    # normalized weight ratio is at least exp(-N * range(Y) * box-width).
    variance_floor = va * (-3*n*(tilt(hi)-tilt(lo))).exp()
    x, log_z, response = tilt(lo).union(tilt(hi)), la.union(lb), ra.union(rb)
    slope = variance_floor.lower().union(variance_ceiling.upper())
    pi = arb.pi()
    hprime = 2*pi*(pi*box(lo/10**9, hi/10**9)).cos()
    angular = ball(trace["STIFFNESS"][0]) - (2*pi)**2*variance_ceiling
    require(angular > ball("2.7134"), "strict normalized angular Hessian")
    thermal_radial = lam**2 * (12*log_z - 5*x*response - x**2*slope)
    thermal_mixed = lam*hprime*(response-x*slope)
    require(ball(".39") < response < ball(".41") and 0 < slope < ball(".393"),
            "whole-box finite thermal response and variance")
    require(0 < thermal_radial < ball("1.5e-15"), "strict whole-box thermal radial term")
    phase = lam**2*x/19
    require(x > ball(".86695") and phase > ball("1.14e-16"), "strict weighted phase Hessian")

    winding = 160*(1+F(1)) + 80*(1+F(1, 3))
    require(winding < 500, "diameter-shell winding sum")
    massive = tuple((abs(q), w*c*k) for q, w, c, k, mass in fields if mass)
    require(sum(k for _, k in massive) == 153 and
            sum(w*c*k for _, w, c, k, _ in fields) == 168, "massive and total scalar counts")
    integral_norm = 2*ball(winding)/(16*arb(5).sqrt()*pi**6)
    scalar_slope = 2*lam**2*integral_norm*sum(k for _, k in massive)
    scalar_radial = 6*scalar_slope
    scalar_mix = 4*pi*lam**2*integral_norm*sum(q*k for q, k in massive)
    require(scalar_radial < ball("1.139e-13"), "absolute positive-mass radial contribution")
    mixed = abs(thermal_mixed).upper() + scalar_mix
    require(mixed < ball("1.17e-7"), "strict total mixed bound")
    log_coeff = 2/(320*arb(5).sqrt()*pi**4)
    beta = log_coeff/4
    slope_error = abs(lam**2*(2*log_z-x*response)).upper() + scalar_slope
    require(slope_error < ball("1e-13"), "absolute calibration correction")
    radial = 12*log_coeff - 48*ball(VACUUM) + thermal_radial.lower() - scalar_radial
    schur = radial - mixed**2/ball("2.7134")
    require(schur > ball(".00034385"), "positive-energy radion Schur complement")
    g4_squared = 3/(8*pi**2*beta)
    max_beta = log_coeff + (abs(thermal_radial).upper()+scalar_radial)/16
    require(3/(8*pi**2*max_beta) > 1300, "unit-charge flux budget at a stable positive vacuum")
    positive["load"]("ch39-neutral-short-line-half-character.py")["main"]()
    print(f"reference wall V/Q0 = {float(VACUUM):g}, M_marks={marks}, M_KK={radion['M0']} GeV")
    for label, value in (
        ("x on root box", x), ("L on root box", log_z), ("R on root box", response),
        ("R' on root box", slope), ("angular Hessian lower", angular.lower()),
        ("P W/Q", thermal_radial), ("(D-12) W_d/Q, positive sign", thermal_mixed),
        ("total mixed absolute upper", mixed.upper()), ("radial Schur lower", schur.lower()),
        ("phase Hessian floor per unit weighted squared speed", phase.lower()),
        ("unit charge auxiliary g4^2 at beta=B/4", g4_squared),
    ):
        print(f"{label}: {value.str(14, radius=True)}", flush=True)
    return {
        "root_box_nanoturns": [float(lo), float(hi)],
        "faces": [{"angle": float(t), "derivative": [float(a), float(b)]}
                  for t, _, a, b in endpoints],
        "x_floor": 0.86695,
        "angular_floor": 2.7134,
        "phase_weights": "q_p > 0; sum q_p = 1",
    }


def check_flow(trace, radion, wall, wall_flow):
    ball = trace["ball"]
    lo, hi = trace["ANGLES"]
    require(wall["DOMAIN"][0] < lo/(1+SCALE_DRIFT) < hi/(1-SCALE_DRIFT) < wall["DOMAIN"][1],
            "actual angular domain over drifting mass")
    # As in ef674ad, the zero layer uses the scaled angle and the heavy
    # scalar and Dirac estimates use the minimum displaced heat time.
    reference_time = F(wall_flow.kk, 10**15)**2
    minimum_time = reference_time*(1-SCALE_DRIFT)**2
    require(reference_time == 400 and minimum_time > 5, "heat-time domain")

    def scalar_tail(time):
        exponential = (-ball(F(".99")*time)).exp()
        return 8*exponential*(1+exponential**2)/(1-exponential)**4

    require(scalar_tail(minimum_time) < 2*scalar_tail(reference_time), "scalar tail doubling")
    require((ball(F(".11999")*(reference_time-minimum_time))).exp() < 2, "Dirac tail doubling")
    previous = trace["load"]("ch39-berend-c3-minimum-count-temperature.py")
    count = trace["load"](previous["SOURCE"])
    _, low_flow = count["sources"]()
    flow = count["make_flow"](low_flow)
    require(flow.kk == radion["M0"] and flow.fields == wall_flow.fields,
            "matching zero-layer fields and reference KK scale")
    flow.eps *= 2
    top_lo, top_hi = trace["TOP"]
    edges = [top_lo + i*(top_hi-top_lo)/8 for i in range(9)]
    upper = arb(0)
    for left, right in zip(edges[:-1], edges[1:], strict=True):
        _, _, spread = previous["integrate"](
            flow, (lo, hi), (left, right), find_root=True, fixed_time=trace["COMMON"])
        require(spread is not None and spread < ball(".000736"), "common-time gauge spread")
        upper = max(upper, spread)
    print(f"drift |M_KK/M0 - 1| <= {float(SCALE_DRIFT):g}; "
          f"common gauge log time {float(trace['COMMON']):.5f}; spread <= {upper.str(14)}")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--plot-data", type=Path, help="write the outward certificate inputs for the figure")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 192, 1
    trace = load("ch39-finite-routed-wilson-trace.py")
    positive = load("ch39-positive-winding-vacuum.py")
    radion = positive["load"]("ch39-c3-neutral-magnetic-radion.py")
    wall = trace["load"]("ch39-c5-wall-angle-all-scale.py")
    flow = wall["make_flow"]()
    require(flow.kk == radion["M0"] and wall["TOP"] == trace["TOP"] and
            {row[-1] for row in flow.fields} == {0, radion["MASS"]}, "reference matter and flow")
    data = check_hessian(trace, positive, radion, flow.fields)
    check_flow(trace, radion, wall, flow)
    if args.plot_data is not None:
        args.plot_data.write_text(json.dumps(data, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
