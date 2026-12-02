#!/usr/bin/env python3
"""Extend the natural two-prime scan to the two outer gauge witnesses."""
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCES = {
    "ch39-natural-coherent-two-prime-five-zeros.py": "7c4ae58a80ea48fe793a88141cab61993d6f6d5102fce2e79036f0674c81022d",
    "ch39-natural-coherent-two-prime-five-zeros.json": "1bbef722d770a9c0b2fea903873a204b32b2af9d665e9940a4933cc4ea34f0b3",
    "ch39-two-fixed-mass-actual-zeros.py": "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6",
    "ch39-three-scale-reflected-zero-pairs.py": "9b2a8ed01d3855e841b8c79a0f9aa55bb5cef98a2ab6a3b333d6f5dc39171473",
    "ch39-c5-winding-toeplitz.py": "de8956e0f85b0117468413b12ff7dfa36041db9a7a62bec242703edceb7572d7",
    "ch39-c5-winding-toeplitz.md": "9f83cbffa44262f3561619838504d4208f9b8b583200ca14d670381e8dd8b7d4",
}
CURVATURE = Fraction("7.18118")
LAMBDA = Fraction(1, 20000000)
PI_UPPER = Fraction(355, 113)
TICKS = 10**26


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def checked(name):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], name)
    return run_path(str(path)) if path.suffix == ".py" else path


def outward(value, denominator=TICKS):
    return [int((value * denominator).lower().floor().unique_fmpz()),
            int((value * denominator).upper().ceil().unique_fmpz())]


def certify_last_exclusion(candidate, flavor, axes):
    # The three closed rectangles form the same exhaustive cover used by the
    # original bisection routine for this pair.
    require((candidate["p"], candidate["q"], candidate["permutation"])
            == (31, 379, (2, 1, 0)), "last outer candidate")
    t23_lo, t23_hi = flavor["ANGLE_BOX"][1]
    t13_lo, t13_hi = flavor["ANGLE_BOX"][2]
    t23_cut, t13_cut = "0.04275", "0.00377"
    rectangles = (
        ((t23_lo, t23_cut), (t13_lo, t13_hi)),
        ((t23_cut, t23_hi), (t13_lo, t13_cut)),
        ((t23_cut, t23_hi), (t13_cut, t13_hi)),
    )
    light = tuple(flavor["interval"]([Fraction(x, flavor["SCALE"]) for x in bounds])
                  for bounds in candidate["light_moduli_squared"])
    permitted = axes[3].cos()
    certificate = []
    for rectangle in rectangles:
        _, cosine = flavor["eliminated_angles"](*map(flavor["interval"], rectangle), light)
        require(cosine < permitted, "entire cell implies delta above the allowed box")
        certificate.append({
            "theta23_theta13": rectangle,
            "cos_delta_upper_ticks": outward(cosine)[1],
        })
    return {"allowed_cos_delta_lower_ticks": outward(permitted)[0], "cells": certificate}


def main():
    ctx.prec, ctx.threads = 192, 1
    flavor = checked("ch39-natural-coherent-two-prime-five-zeros.py")
    prior = json.loads(checked("ch39-natural-coherent-two-prime-five-zeros.json").read_text())
    outer = checked("ch39-two-fixed-mass-actual-zeros.py")
    gauge = checked("ch39-three-scale-reflected-zero-pairs.py")
    checked("ch39-c5-winding-toeplitz.md")
    checked("ch39-c5-winding-toeplitz.py")
    rational = flavor["rational"]
    require(arb.pi() < rational(PI_UPPER), "rational pi upper bound")
    threshold = 2 * PI_UPPER * LAMBDA / CURVATURE
    require(threshold < Fraction("43.75e-9"), "strict rational stationary radius cap")
    axes = tuple(map(flavor["interval"], flavor["ANGLE_BOX"]))
    target = flavor["light_squared"](axes)
    require(all(value > arb(1)/40000 for value in target), "complete prime-product bound")
    primes, pairs = flavor["prime_pairs"]()
    survivors = flavor["endpoint_filter"](pairs, target)
    require(len(primes) == 2262 and len(pairs) == 9744 and len(survivors) == 480,
            "complete original prime domain")
    require(json.loads(json.dumps(survivors)) == prior["endpoint_survivors"],
            "same endpoint survivors as 7e56b2ba")
    ckm = flavor["source"](*flavor["SOURCES"][1])
    stop = arb(outer["STOP"])
    with redirect_stdout(sys.stderr):
        flow, top = gauge["heat_flow"](outer, stop)
    rows = []
    a, b, c = ((1-arb(j)/1734).acos() for j in (244,724,804))
    denominator = gauge["DYADIC_DENOMINATOR"]
    for n, lift, endpoints, u_bounds, d_bounds, stability in outer["ZEROS"]:
        print(f"isolating {n}", file=sys.stderr, flush=True)
        numerators = tuple(Fraction(endpoint) * denominator for endpoint in endpoints)
        require(all(value.denominator == 1 for value in numerators), "published exact count endpoints")
        records = {n: tuple(int(value) for value in numerators)}
        height, evidence = flavor["height_for"](n, outer["hardy_sign"], records, denominator)
        # The original outer certificate used 86 bisections. Refine the same
        # isolated interval through 86 total steps for tight common clock boxes.
        lo, hi = (arb(m) * arb(2)**e for m,e in evidence["inner"])
        sign = outer["hardy_sign"](lo)
        for _ in range(38):
            mid = (lo+hi)/2
            require(mid.is_exact(), "exact dyadic midpoint")
            if outer["hardy_sign"](mid) == sign:
                lo = mid
            else:
                hi = mid
        require(outer["hardy_sign"](lo) == -outer["hardy_sign"](hi), "refined Hardy signs")
        height = lo.union(hi)
        evidence.update(inner=[flavor["dyadic"](lo),flavor["dyadic"](hi)],
                        height=flavor["dyadic_bounds"](height),height_decimal=height.str(40),
                        count_source="32a07d2270399ed20447eff0fbadfecd4c3d6b36")
        first = height*(b-a)/(2*arb.pi())
        first_lift = first.floor().unique_fmpz()
        require(first_lift is not None, "stable first-clock lift")
        u = first-int(first_lift)
        d = lift-height*(c-b)/(2*arb.pi())
        t = abs(d)
        require(arb(u_bounds[0]) < u < arb(u_bounds[1]), "original first clock")
        require(arb(d_bounds[0]) < d < arb(d_bounds[1]), "original signed difference clock")
        require(all(abs(u-wall) > arb(stability) for wall in (0,arb(1)/2,1)), "stable first clock")
        require(0 < t < arb("93.49e-9") and t < arb(outer["RADIUS"]), "drift and flow domains")
        print(f"screening {n}", file=sys.stderr, flush=True)
        row = flavor["scan"](n,height,evidence,survivors,target,axes,ckm["matrix"])
        require(all(x["status"] != "unresolved" for x in row["component_survivors"]),
                "no unresolved CKM boxes")
        require(row["status"] == "outside", "complete outer flavor exclusion")
        if n == 1665780304:
            candidate, = row["component_survivors"]
            require(candidate["boxes_excluded"] == 3, "three cells exhaust the final pair")
            candidate["cos_delta_exclusion"] = certify_last_exclusion(candidate, flavor, axes)
        else:
            require(row["phase_excluded"] == len(survivors), "phase screen exhausted")
        print(f"natural flavor excluded at {n}", file=sys.stderr, flush=True)
        # Universal bound uses the rational upper bound for 2*pi*lambda.
        required_abs_upper = rational(2*PI_UPPER*LAMBDA)/t
        slope_lower = rational(CURVATURE)*t-rational(2*PI_UPPER*LAMBDA)
        require(slope_lower > arb("3.56e-7"), "strict inward energy descent")
        row["clocks"] = {"u":outward(u),"d":outward(d),"lift":lift}
        row["dynamics"] = {
            "K_req_absolute_upper_ticks":outward(required_abs_upper)[1],
            "outward_slope_strict_lower_ticks":outward(slope_lower)[0],
            "signed_derivative": "negative" if d < 0 else "positive",
            "descent_direction": "increase d" if d < 0 else "decrease d",
        }
        print(f"full-top flow {n}", file=sys.stderr, flush=True)
        state = flow(d,top).end_state(stop)
        require(all(x > arb("27.65") for x in state[:3]) and state[-1] < 0, "positive physical flow")
        d12,d23 = state[3:5]
        spread = max(abs(x).abs_upper() for x in (d12,d23,d12+d23))
        cap = outer["CERTIFIED_CAPS"][n][-1]
        require(spread < arb(cap) < arb("0.001"), "original full-top bound")
        gauge["check_grid_margin"](require,stop,cap)
        row["gauge"] = {
            "log_scale":outer["STOP"],"top_band":["0.8573","0.8659"],
            "D12":outward(d12),"D23":outward(d23),
            "spread_upper_ticks":outward(spread)[1],"published_spread_cap":cap,
            "grid_spread_error_strict_upper":"4e-8",
        }
        print(f"completed {n}", file=sys.stderr, flush=True)
        rows.append(row)
    print(json.dumps({
        "sources":SOURCES,"precision_bits":192,
        "clock_force_gauge_denominator":TICKS,
        "flavor_bounds_denominator":flavor["SCALE"],
        "prime_pairs":len(pairs),"permutations":6,"endpoint_survivors":len(survivors),
        "endpoint_excluded":6*len(pairs)-len(survivors),
        "angle_box":flavor["ANGLE_BOX"],"rho":"1/2500",
        "matter_stiffness_strict_lower":str(CURVATURE),
        "pi_strict_upper":str(PI_UPPER),"lambda":str(LAMBDA),
        "stationary_radius_strict_upper_rational_turns":str(threshold),
        "outer_rows":rows,
    },indent=2))


if __name__ == "__main__":
    main()
