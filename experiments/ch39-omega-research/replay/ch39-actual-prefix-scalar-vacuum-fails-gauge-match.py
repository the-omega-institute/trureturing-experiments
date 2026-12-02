#!/usr/bin/env python3
"""Verify the scalar vacuum selection and fixed-scale gauge obstruction."""

import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

REFERENCE = "ch39-two-fixed-mass-actual-zeros.py"
REFERENCE_HASH = "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6"
HEIGHT_LIMIT = 10**8
PREFIX_COUNT = 248008025
WINNER = 138053051
PHASES = (
    # Ordinal, nearest integer, left endpoint numerator (denominator 2**72).
    (WINNER, 511300, 272484994476216823188820224579),
    (72129444, 278400, 148366560653588811494805945041),
)
FIELDS = (
    # 6Y, weak dimension, color dimension, copies, bare mass in GeV.
    (1, 2, 3, 10, 10**9), (-4, 1, 3, 9, 10**9), (2, 1, 3, 9, 10**9),
    (-3, 2, 1, 15, 10**9), (6, 1, 1, 9, 10**9), (1, 2, 3, 2, 0),
    (-4, 1, 3, 1, 0),
)


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def enclosing_box(value, lower, upper):
    return arb(lower) < value < arb(upper)


def prefix_angles(hardy_sign):
    cutoff = arb(HEIGHT_LIMIT)
    guard = arb(2)**-72
    for endpoint in (cutoff-guard, cutoff, cutoff+guard):
        count = endpoint.zeta_nzeros()
        require(count.is_exact() and count == PREFIX_COUNT, "complete prefix count")
    print(f"prefix count through height {HEIGHT_LIMIT}: {PREFIX_COUNT}", flush=True)
    theta244, theta724, theta804 = ((1-arb(s)/1734).acos() for s in (244, 724, 804))
    first = (theta724-theta244)/(2*arb.pi())
    difference = (theta804-theta724)/(2*arb.pi())
    results = {}
    for ordinal, nearest_integer, numerator in PHASES:
        left, right = arb(numerator)*guard, arb(numerator+3)*guard
        require(0 < left < right < cutoff and left.is_exact() and right.is_exact(),
                f"exact height bracket for {ordinal}")
        counts = (left.zeta_nzeros(), right.zeta_nzeros())
        require(all(count.is_exact() for count in counts) and counts == (ordinal-1, ordinal),
                f"zero counts for {ordinal}")
        signs = hardy_sign(left), hardy_sign(right)
        require(signs[0] != signs[1], f"Hardy sign change for {ordinal}")
        height = left.union(right)
        first_phase = first*height
        lift = first_phase.floor().unique_fmpz()
        require(lift is not None, f"first clock lift for {ordinal}")
        u = first_phase-int(lift)
        d = nearest_integer-difference*height
        require(abs(d) < arb(1)/2 and all(abs(u-wall) > arb(".02")
                for wall in (arb(0), arb(1)/2, arb(1))), f"stable lifts for {ordinal}")
        print(f"{ordinal}: counts=({ordinal-1}, {ordinal}), Hardy signs={signs}, "
              f"gamma={height.str(33)}, u={u.str(23)}, d={d.str(20)}", flush=True)
        results[ordinal] = d
    best, second = (results[row[0]] for row in PHASES)
    require(enclosing_box(best, "-1.8733403566e-9", "-1.8733403563e-9"),
            "winner's rational signed angle box")
    require(abs(best) < abs(second) < arb("5.78e-8"), "nearest two angle boxes")
    return best


def scalar_bounds(winner_angle):
    copies = sum(weak*color*count for _, weak, color, count, _ in FIELDS)
    moment = sum(q*q*weak*color*count for q, weak, color, count, _ in FIELDS)
    massless_q = sum(weak*color*count for q, weak, color, count, mass in FIELDS
                     if q == 1 and mass == 0)
    require(copies == 168 and massless_q == 12, "scalar multiplicities")
    pi = arb.pi()
    # Diameter j gives q_*(w) >= j**2/2 and 20*j**3+10*j windings.
    # For zeta(p), keep j=1,2 and use the integral past 2 for the tail.
    zeta3_upper = 1+Fraction(1, 2**3)+Fraction(1, 2*2**2)
    zeta5_upper = 1+Fraction(1, 2**5)+Fraction(1, 4*2**4)
    shell_upper = 160*zeta3_upper+80*zeta5_upper
    # (w.e)**2 <= 2*q_*(w), since e=(0,0,1,-1) and Q[e]=2.
    coefficient = 3*moment*arb(str(shell_upper))/(2*arb(5).sqrt()*pi**6)
    winner_upper = 1060*winner_angle**2
    require(coefficient < 1060 and winner_upper < arb("4e-15"), "small-angle energy upper bound")
    shell_length = arb(4)/5
    far_lower = 2*massless_q * (6/(16*arb(5).sqrt()*pi**8)) * shell_length**-4
    far_lower *= 1-(pi/6).cos()
    require(far_lower > arb("1e-5"), "large-angle energy lower bound")
    print(f"complex components={copies}, charge-square moment={moment}, "
          f"quadratic coefficient <= {coefficient.str(12)}")
    print(f"winner energy < {winner_upper.upper().str(13)}, "
          f"far energy >= {far_lower.lower().str(13)} in KK units")


def propagate(flow, top, end):
    # Change the dyadic mesh from the published 1/512 for the new input.
    step = arb(1)/1024
    time = arb(0)
    gauge = flow.initial_gauge
    rows = (*top["UNIT"], (1, -1, 0), (0, 1, -1))
    state = (*(top["dot"](row, gauge) for row in rows), flow.initial_top)
    steps = int(((end/step).lower().floor()).unique_fmpz())
    for _ in range(steps):
        state = flow.advance(time, step, state)
        time += step
    require(0 < end-time < step, "positive final step")
    return flow.advance(time, end-time, state)


def gauge_check(reference, winner_angle):
    body = run_path(str(Path(reference["HERE"])/reference["BODY"]))
    top = body["top"]
    name = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
    source = body["checked_source"](name, top["prior"]["SOURCES"][name])
    require(reference["FIELDS"] == FIELDS and reference["KK"] == 2*10**16
            and reference["M0"] == 1000 and reference["STOP"] == "26.90320645",
            "fixed masses, KK scale and endpoint")
    require(top["GAUGE_INPUT"] == ("0.467453", "0.63811", "1.0583")
            and top["Y_TOP"] == ("0.8573", "0.8616", "0.8659"), "fixed low-energy inputs")
    sectors = (
        (source["SM_BETA"], source["SM_MATRIX"]),
        *(body["scalar_coefficients"](row[:3], row[3], source) for row in FIELDS),
        *(source["dirac_group"]((row[:3],)) for row in FIELDS[:5]),
    )
    end = arb(reference["STOP"])
    scale = reference["M0"]*end.exp()
    require(482963273787050 < scale < 482963273787051, "common scale in GeV")
    top_c, top_d = top["top_coefficients"](source)
    flow_class = reference["make_flow_class"](
        top, sectors, top_c, top_d, *reference["spectral_tails"](body, top, end)
    )
    top_band = top["box"]("0.8573", "0.8659")
    require(abs(winner_angle) < arb(reference["RADIUS"]), "winner within full-tower bounds")
    rivals = tuple(reference["angles"]())
    require(tuple(n for n, _ in rivals) == (1665780304, 2852211511), "fixed rival ordinals")
    for ordinal, angle in ((WINNER, winner_angle), *rivals):
        flow = flow_class(angle, top_band)
        state = propagate(flow, top, end) if ordinal == WINNER else flow.end_state(end)
        require(all(a > 10 for a in state[:3]), f"positive inverse couplings for {ordinal}")
        d12, d23 = state[3:5]
        d13 = d12+d23
        bounds = tuple((diff.lower().str(13), diff.upper().str(13))
                       for diff in (d12, d23, d13))
        print(f"{ordinal}: D12, D23, D13 bounds at t={reference['STOP']}: {bounds}",
              flush=True)
        if ordinal == WINNER:
            require(enclosing_box(d12, "-.225050", "-.224980")
                    and enclosing_box(d23, "-.240862", "-.240712")
                    and -d13 > arb(".46569"), "winner fails at the fixed matching scale")
        else:
            require(ordinal > PREFIX_COUNT
                    and abs(winner_angle) < abs(angle) < arb(1)/12, "rival energy ordering")
            require(all(abs(diff) < arb(".000465") for diff in (d12, d23, d13)),
                    f"rival {ordinal} matches at the fixed scale")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=Path(__file__).resolve().parent,
                        help="directory containing the pinned 32a07d22 replay inputs")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 192, 1
    path = args.inputs.resolve()/REFERENCE
    require(sha256(path.read_bytes()).hexdigest() == REFERENCE_HASH, "reference replay hash")
    reference = run_path(str(path))
    for name, digest in reference["DIGESTS"].items():
        reference["check_source"](name, digest)
    winner_angle = prefix_angles(reference["hardy_sign"])
    scalar_bounds(winner_angle)
    gauge_check(reference, winner_angle)


if __name__ == "__main__":
    main()
