#!/usr/bin/env python3
"""Certify a two-level ordinary-trace control for the finite 609 Wilson model."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


SOURCE = Path(__file__).with_name("ch39-finite-routed-wilson-trace.py")
SOURCE_SHA = "172df6849f70abccbaf823113bfd0e31db5d6df22e68b6914c7eeaf5e3f218d9"
LOW, HIGH = F(".2257"), F(".399")
N, MARKS = 12789, 609
ROOT = (F("6.882575"), F("6.882577"))
READINGS = (F(".2248746906"), F(".3999544771"))
FORCE_TOL = F(".001")


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def main():
    ctx.prec, ctx.threads = 160, 1
    require(sha256(SOURCE.read_bytes()).hexdigest() == SOURCE_SHA, "bf4922b2 trace source")
    model = run_path(str(SOURCE))
    ball, box, tilt = (model[name] for name in ("ball", "box", "tilt"))
    require(N == model["SENDERS"] * MARKS and MARKS == model["SENDERS"] * model["RECEIVERS"],
            "finite 609 source count")
    wide = model["GAUGE_WINDOW"]
    narrow = model["ANGLES"]
    require(wide[0] < ROOT[0] < ROOT[1] < narrow[0] < narrow[1] < wide[1],
            "rational angle box inclusion and disjointness")
    pi, coupling = arb.pi(), ball(model["LAMBDA"])
    gap, log_multiplicity = ball(HIGH - LOW), 421 * arb(10).log()

    def low_to_high(tilt_parameter):
        return (log_multiplicity - N * gap * tilt_parameter).exp()

    def control(tilt_parameter):
        odds_inverse = low_to_high(tilt_parameter)
        return ball(HIGH) - gap * odds_inverse / (1 + odds_inverse)

    x = tilt(narrow[0])
    y = x / 2
    routed = tuple(model["trace"](MARKS, point)[1] for point in (y, x))
    alternate = control(y), control(x)
    for label, original, candidate, reading in zip(("y", "x"), routed, alternate, READINGS, strict=True):
        require(abs(original - ball(reading)) < ball("5e-11"), f"rounded routed reading at {label}")
        require(abs(candidate - original) < ball(FORCE_TOL) and
                abs(candidate - ball(reading)) < ball(FORCE_TOL), f"two-force tolerance at {label}")
        print(f"{label}: R_609={original.str(25)}, R_alt={candidate.str(25)}, "
              f"|difference|={abs(candidate - original).str(16)}", flush=True)
    require(ball(".22573008009989") < alternate[0] < ball(".22573008009990"),
            "outward low-force interval")
    require(gap * low_to_high(x) < ball("1e-413"), "high-force deficit from .399")

    # S_x >= 0 and K(x) <= y R(y) + (x-y) R(x) for K(0)=0, K'=R.
    # Both round-to-decimal and unrounded target conventions give the same floor.
    factor = N * y / arb(10).log()
    rounded_floor = factor * ball(READINGS[1] - READINGS[0] - 2 * FORCE_TOL)
    exact_floor = factor * (routed[1] - routed[0] - 2 * ball(FORCE_TOL))
    require(min(rounded_floor.lower(), exact_floor.lower()) > ball("416.70936"),
            "entropy dimension floor under either target convention")
    print(f"log10(D) lower bounds: decimal targets {rounded_floor.str(19)}, "
          f"routed targets {exact_floor.str(19)}", flush=True)

    # The route trace has R_609(0)=1/19 from its uniform untilted shell.
    # Subtracting the zero-tilt force cancels any common energy offset.
    centered_separation = (routed[0] - ball(F(1, 19))) - (alternate[0] - control(arb(0)))
    require(ball(".1722") < centered_separation < ball(".1723"), "zero-offset invariant separation")
    print(f"centered y-force separation: {centered_separation.str(20)}", flush=True)

    stiffness = model["matter_bounds"]()
    require(wide[1] / 10**9 < model["INNER"], "physical angle window inside stiffness enclosure")
    odds_inverse = low_to_high(tilt(wide[0]))
    require(odds_inverse < ball("1e-391"), "high-state dominance on the complete wide window")
    # On this window tilt increases, hence the inverse odds decrease.
    # R'_alt <= N * gap^2 * inverse_odds. The sine correction is nonnegative.
    curvature_lower = ball(model["STIFFNESS"][0]) - (2 * pi)**2 * N * gap**2 * odds_inverse
    curvature_upper = ball(model["STIFFNESS"][1]) + 2 * pi**2 * coupling * (
        pi * ball(wide[1]) / 10**9).sin() * ball(HIGH)
    require(ball("18.21259157") < curvature_lower and curvature_upper < ball("18.21259364"),
            "two-sided angular curvature on the complete wide window")

    def potential_slope(nanoturns):
        angle = pi * nanoturns / 10**9
        response = control(2 * angle.sin() / coupling)
        return stiffness * nanoturns / 10**9 - 2 * pi * coupling * angle.cos() * response

    for endpoint, lo, hi in (
        (ROOT[0], "-1.95e-14", "-5.2e-15"),
        (ROOT[1], "1.70e-14", "3.13e-14"),
        (narrow[0], "2.9912e-10", "2.9914e-10"),
        (narrow[1], "3.0822e-10", "3.0825e-10"),
    ):
        slope = potential_slope(ball(endpoint))
        require(ball(lo) < slope < ball(hi), f"strict derivative enclosure at {endpoint}: {slope}")
        print(f"angle {float(endpoint):.7f} nanocycles: H' in ({lo}, {hi})", flush=True)
    narrow_slope = potential_slope(box(*narrow))
    require(ball("2.9912e-10") < narrow_slope < ball("3.0825e-10"),
            f"direct closed-box slope enclosure: {narrow_slope}")
    print("entire narrow box: H' in (2.9912e-10, 3.0825e-10); "
          "entire wide box: H'' in (18.21259157, 18.21259364)", flush=True)

    previous = model["load"]("ch39-berend-c3-minimum-count-temperature.py")
    count = model["load"](previous["SOURCE"])
    wall = model["load"]("ch39-c5-wall-angle-all-scale.py")
    wall["make_flow"]()  # Verify the flat-wall and stable-connection tower gaps.
    _, low_flow = count["sources"]()
    flow = count["make_flow"](low_flow)
    top, common = model["TOP"], model["COMMON"]
    require(top == previous["TOP"] == wall["TOP"] and FORCE_TOL == wall["THRESHOLD"],
            "original top interval and numerical gauge tolerance")
    require((arb(10**13) / flow.mu0).log() < ball(common) < flow.end,
            "common scale inside the physical window")
    edges = [top[0] + k * (top[1] - top[0]) / 8 for k in range(9)]
    common_spreads = []
    for bounds in zip(edges[:-1], edges[1:], strict=True):
        _, signed_gap, spread = previous["integrate"](flow, ROOT, bounds,
                                                      find_root=True, fixed_time=common)
        require(abs(signed_gap) < ball(".001"), f"per-top optimum at {bounds}")
        require(spread is not None and spread < ball(".00076"), f"common scale at {bounds}: {spread}")
        common_spreads.append(spread)
    print(f"eight closed top cells at log(mu/1 TeV)={float(common):.5f}: "
          f"spread <= {max(common_spreads).str(19)} < .00076", flush=True)


if __name__ == "__main__":
    main()
