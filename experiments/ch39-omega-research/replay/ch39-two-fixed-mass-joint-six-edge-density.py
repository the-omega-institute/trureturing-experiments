#!/usr/bin/env python3
"""Enclose the full-top band at one scale and compute exact arc measures."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
FLOW_SOURCE = "ch39-two-fixed-mass-actual-zeros.py"
FLOW_SHA = "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6"
SEGMENTS_SOURCE = "ch39-fixed-mass-split-wilson-crossings.py"
SEGMENTS_SHA = "af7d0647a1341c7393604e7c78f7051736253e58630ebf691ae381d81a640a36"
FULL_TOP = ("93.38", "93.45", "26.90320645")
CELLS = 16
NANOTURN = 10**9
FLAVOR_RADIUS = Fraction("1e-7")


def check_measures(segments, require):
    """The source table uses s=10^9 d with exact decimal endpoints."""
    families = (
        ("pure gauge", segments["gauge"], "1.74e-10"),
        ("central top", segments["top"], "1.58e-10"),
        ("full top", (FULL_TOP,), "1.4e-10"),
    )
    for label, rows, expected in families:
        measure = Fraction(0)
        previous = Fraction(0)
        for start, stop, time in rows:
            lo = Fraction(start)/NANOTURN
            hi = Fraction(stop)/NANOTURN
            require(previous < lo < hi <= FLAVOR_RADIUS,
                    f"{label}: disjoint arc within flavor window")
            width = 2*(hi-lo)
            measure += width
            previous = hi
            print(f"{label}: |d| in [{start}, {stop}]e-9 at t={time}, measure={width}")
        require(measure == Fraction(expected), f"{label}: total arc measure")
        print(f"{label}: total arc measure={measure} ({expected})")


def certify_full_top(cert, split):
    require = cert["require"]
    for name, digest in cert["DIGESTS"].items():
        cert["check_source"](name, digest)
    body = run_path(str(HERE/cert["BODY"]))
    top = body["top"]
    group_name = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
    group = body["checked_source"](group_name, top["prior"]["SOURCES"][group_name])
    fields, kk, m0 = (cert[key] for key in ("FIELDS", "KK", "M0"))
    require(fields == split["FIELDS"] and (kk, m0) == (2*10**16, 1000),
            "same fixed scalar table and scales")
    require(top["GAUGE_INPUT"] == ("0.467453", "0.63811", "1.0583")
            and top["Y_TOP"] == ("0.8573", "0.8616", "0.8659"),
            "same fixed gauge input and measured top band")
    require(FULL_TOP[2] == cert["STOP"], "same shared time as the ordinal certificate")

    sectors = (
        (group["SM_BETA"], group["SM_MATRIX"]),
        *(body["scalar_coefficients"](row[:3], row[3], group) for row in fields),
        *(group["dirac_group"]((row[:3],)) for row in fields[:5]),
    )
    c, d = top["top_coefficients"](group)
    end = arb(FULL_TOP[2])
    require(482963273787050 < m0*end.exp() < 482963273787051, "scale in GeV")
    flow = cert["make_flow_class"](top, sectors, c, d, *cert["spectral_tails"](body, top, end))
    y_min, _, y_max = top["Y_TOP"]
    y_band = top["box"](y_min, y_max)
    lo, hi = (Fraction(edge)/NANOTURN for edge in FULL_TOP[:2])
    endpoints = [lo+(hi-lo)*k/CELLS for k in range(CELLS+1)]
    radius = arb(cert["RADIUS"])
    minimum = arb("27.65")
    certified_cap = arb("0.000193")
    worst_spread = arb(0)
    for k, (left, right) in enumerate(zip(endpoints[:-1], endpoints[1:], strict=True), 1):
        angle = top["ball"](left).union(top["ball"](right))
        require(0 < angle < radius, f"cell {k}: angle within spectral radius")
        # The retained squared masses are even, and the same omitted-tower
        # bounds hold for either sign and every stable first-clock connection.
        state = flow(angle, y_band).end_state(end)
        require(all(a > minimum for a in state[:3]), f"cell {k}: positive inverse couplings")
        d12, d23 = state[3:5]
        spread = max(abs(pair).abs_upper() for pair in (d12, d23, d12+d23))
        print(f"cell {k:2d}/{CELLS}: spread upper bound {spread.str(12)}", flush=True)
        require(spread < certified_cap, f"cell {k}: strict full-top spread")
        worst_spread = max(worst_spread, spread)
    print(f"all cells: A_i > {minimum.str(8)}, spread upper bound {worst_spread.str(12)}")


def main():
    if sha256((HERE/FLOW_SOURCE).read_bytes()).hexdigest() != FLOW_SHA:
        raise RuntimeError(f"source digest: {FLOW_SOURCE}")
    cert = run_path(str(HERE/FLOW_SOURCE))
    cert["check_source"](SEGMENTS_SOURCE, SEGMENTS_SHA)
    split = run_path(str(HERE/SEGMENTS_SOURCE))
    ctx.prec, ctx.threads = 192, 1
    check_measures(split["SUBSEGMENTS"], cert["require"])
    certify_full_top(cert, split)


if __name__ == "__main__":
    main()
