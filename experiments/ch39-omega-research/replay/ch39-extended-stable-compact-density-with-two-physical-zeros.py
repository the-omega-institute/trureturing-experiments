#!/usr/bin/env python3
"""Replay one full-top closed cell and the exact compact two-clock box."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


LEGACY = "ch39-two-fixed-mass-full-top-extended-joint-box.py"
LEGACY_SHA = "a1c30f7b0ff6285967a2e835fa1bc6ad61246213bf87e6198f555a339bea984b"
NEW_CELL = ("93.325", "93.34")
MARGIN = Fraction(1, 50)
SPREAD_CAP = "0.000384190397436"
INVERSE_FLOOR = "27.65602544"


def check_box(legacy, prior, cert):
    require = cert["require"]
    scale = prior["NANOTURN"]
    (old_left, inner_left, left_cap), (inner_right, old_right, right_cap) = legacy["EXTENSIONS"]
    require((old_left, old_right) == ("93.34", "93.49") and
            prior["FULL_TOP"] == (inner_left, inner_right, cert["STOP"]) and
            cert["STOP"] == "26.90320645", "fixed-scale published box")
    require(NEW_CELL[1] == old_left and
            Fraction(NEW_CELL[0]) < Fraction(old_left) < Fraction(inner_left)
            < Fraction(inner_right) < Fraction(old_right), "joined closed intervals")
    require(max(map(Fraction, (SPREAD_CAP, left_cap, "0.000193", right_cap)))
            == Fraction("0.000465"), "strict spread bound across the union")

    lo, join = (Fraction(s)/scale for s in NEW_CELL)
    hi = Fraction(old_right)/scale
    require(0 < lo < hi < Fraction(cert["RADIUS"]) <= prior["FLAVOR_RADIUS"]
            < Fraction(1, 2), "disjoint reflected arcs inside the spectral and flavor windows")
    require(0 < MARGIN < Fraction(1, 4), "nonempty compact first-clock intervals")
    compact_measure = 1-4*MARGIN
    full_measure = 2*(hi-lo)
    compact_density = compact_measure*full_measure
    require(compact_measure == Fraction(23, 25), "compact first-clock length")
    require(full_measure == Fraction("3.30e-10"), "reflected arc length")
    require(compact_density == Fraction(759, 2500000000000) > Fraction("3e-10"),
            "exact compact box area strictly above the target")

    for n, _, _, u_bounds, d_bounds, stability in cert["ZEROS"]:
        u_lo, u_hi = map(Fraction, u_bounds)
        d_lo, d_hi = map(Fraction, d_bounds)
        distance = Fraction(stability)
        require(0 < u_lo < u_hi < 1 and distance > MARGIN and
                all(u_hi < wall-distance or wall+distance < u_lo
                    for wall in (Fraction(0), Fraction(1, 2), Fraction(1))),
                f"strict first-clock margin at ordinal {n}")
        abs_lo, abs_hi = sorted((abs(d_lo), abs(d_hi)))
        require(d_lo < d_hi and d_lo*d_hi > 0 and lo < abs_lo <= abs_hi < hi,
                f"strict signed-arc membership at ordinal {n}")
        print(f"ordinal {n}: distance to the stability walls > {stability}; "
              f"signed arc {'negative' if d_hi < 0 else 'positive'}")
    print(f"first-clock measure={compact_measure}; compact box={compact_density}; "
          f"full stable box={full_measure}")
    return lo, join


def certify_cell(legacy, prior, cert, lo, hi):
    require = cert["require"]
    checked_source = legacy["checked_source"]
    for name, digest in cert["DIGESTS"].items():
        cert["check_source"](name, digest)
    split = checked_source(prior["SEGMENTS_SOURCE"], prior["SEGMENTS_SHA"])
    body = checked_source(cert["BODY"], cert["DIGESTS"][cert["BODY"]])
    top = body["top"]
    group_name = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
    group = body["checked_source"](group_name, top["prior"]["SOURCES"][group_name])
    fields, kk, m0 = (cert[key] for key in ("FIELDS", "KK", "M0"))
    require(fields == split["FIELDS"] and (kk, m0) == (2*10**16, 1000),
            "same fixed scalar table and scales")
    require(top["GAUGE_INPUT"] == ("0.467453", "0.63811", "1.0583") and
            top["Y_TOP"] == ("0.8573", "0.8616", "0.8659"), "same gauge and top inputs")
    end = arb(cert["STOP"])
    require(482963273787050 < m0*end.exp() < 482963273787051, "same fixed scale in GeV")
    sectors = (
        (group["SM_BETA"], group["SM_MATRIX"]),
        *(body["scalar_coefficients"](row[:3], row[3], group) for row in fields),
        *(group["dirac_group"]((row[:3],)) for row in fields[:5]),
    )
    c, d = top["top_coefficients"](group)
    flow = cert["make_flow_class"](top, sectors, c, d, *cert["spectral_tails"](body, top, end))
    y_min, _, y_max = top["Y_TOP"]
    y_band = top["box"](y_min, y_max)
    angle = top["ball"](lo).union(top["ball"](hi))
    require(0 < angle < arb(cert["RADIUS"]), "closed Arb cell inside spectral radius")
    state = flow(angle, y_band).end_state(end)
    minimum = min(a.lower() for a in state[:3])
    d12, d23 = state[3:5]
    spread = max(abs(diff).abs_upper() for diff in (d12, d23, d12+d23))
    require(minimum > arb(INVERSE_FLOOR), "strict inverse-coupling lower bound")
    require(spread < arb(SPREAD_CAP), f"strict full-top spread bound: {spread.str(24)}")
    print(f"Arb bounds: min A_i >= {minimum.str(24)}, Delta <= {spread.str(24)}")
    print(f"s in [{NEW_CELL[0]}, {NEW_CELL[1]}]: "
          f"min A_i > {INVERSE_FLOOR}, Delta < {SPREAD_CAP}")


def main():
    ctx.prec, ctx.threads = 192, 1
    path = Path(__file__).resolve().with_name(LEGACY)
    if sha256(path.read_bytes()).hexdigest() != LEGACY_SHA:
        raise RuntimeError(f"source digest: {LEGACY}")
    legacy = run_path(str(path))
    prior = legacy["checked_source"](legacy["PRIOR"], legacy["PRIOR_SHA"])
    cert = legacy["checked_source"](prior["FLOW_SOURCE"], prior["FLOW_SHA"])
    lo, hi = check_box(legacy, prior, cert)
    certify_cell(legacy, prior, cert, lo, hi)


if __name__ == "__main__":
    main()
