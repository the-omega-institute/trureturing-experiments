#!/usr/bin/env python3
"""Extend the fixed-scale full-top joint box using four new closed cells."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
PRIOR = "ch39-two-fixed-mass-joint-six-edge-density.py"
PRIOR_SHA = "ca83ed56eebb842eb4c237d5b35a4bf068b026baee0862a413854990f78d3836"
EXTENSIONS = (("93.34", "93.38", "0.000463"),
              ("93.45", "93.49", "0.000465"))
PARTS = 2


def checked_source(name, digest):
    if sha256((HERE/name).read_bytes()).hexdigest() != digest:
        raise RuntimeError(f"source digest: {name}")
    return run_path(str(HERE/name))


def check_boxes(prior, cert):
    require = cert["require"]
    nanoturn = prior["NANOTURN"]
    inner_lo, inner_hi, time = prior["FULL_TOP"]
    require(time == cert["STOP"] == "26.90320645" and prior["CELLS"] == 16,
            "same certified inner box and time")
    edges = [(Fraction(lo)/nanoturn, Fraction(hi)/nanoturn)
             for lo, hi in (EXTENSIONS[0][:2], (inner_lo, inner_hi), EXTENSIONS[1][:2])]
    require(edges[0][1] == edges[1][0] and edges[1][1] == edges[2][0],
            "closed cells join without gaps")
    lo, hi = edges[0][0], edges[-1][1]
    require(0 < lo < hi < Fraction(cert["RADIUS"]) <= prior["FLAVOR_RADIUS"] < Fraction(1, 2),
            "spectral remainder and thirteen-observable radii")
    density = 2*(hi-lo)
    require(density == Fraction("3e-10"), "exact reflected arc measure")
    print(f"closed union [{lo}, {hi}] and its reflection; measure={density}")
    for n, _, _, u_bounds, d_bounds, stability in cert["ZEROS"]:
        abs_lo, abs_hi = sorted(abs(Fraction(d)) for d in d_bounds)
        require(lo < abs_lo <= abs_hi < hi, f"strict membership of ordinal {n}")
        u_lo, u_hi = map(Fraction, u_bounds)
        require(u_lo < u_hi and
                all(u_hi < wall-Fraction(stability) or wall+Fraction(stability) < u_lo
                    for wall in (Fraction(0), Fraction(1, 2), Fraction(1))),
                f"stable first-clock enclosure for ordinal {n}")
        print(f"ordinal {n}: |d| in ({abs_lo}, {abs_hi}), strictly inside union")
    return edges


def main():
    ctx.prec, ctx.threads = 192, 1
    prior = checked_source(PRIOR, PRIOR_SHA)
    cert = checked_source(prior["FLOW_SOURCE"], prior["FLOW_SHA"])
    require = cert["require"]
    edges = check_boxes(prior, cert)
    for name, digest in cert["DIGESTS"].items():
        cert["check_source"](name, digest)
    split = checked_source(prior["SEGMENTS_SOURCE"], prior["SEGMENTS_SHA"])
    body = run_path(str(HERE/cert["BODY"]))
    top = body["top"]
    group_name = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
    group = body["checked_source"](group_name, top["prior"]["SOURCES"][group_name])
    fields, kk, m0 = (cert[key] for key in ("FIELDS", "KK", "M0"))
    require(fields == split["FIELDS"] and (kk, m0) == (2*10**16, 1000),
            "same fixed scalar table and scales")
    require(top["GAUGE_INPUT"] == ("0.467453", "0.63811", "1.0583")
            and top["Y_TOP"] == ("0.8573", "0.8616", "0.8659"), "same low-energy inputs")
    end = arb(cert["STOP"])
    require(482963273787050 < m0*end.exp() < 482963273787051, "same fixed scale in GeV")
    sectors = ((group["SM_BETA"], group["SM_MATRIX"]),
               *(body["scalar_coefficients"](row[:3], row[3], group) for row in fields),
               *(group["dirac_group"]((row[:3],)) for row in fields[:5]))
    c, d = top["top_coefficients"](group)
    flow = cert["make_flow_class"](top, sectors, c, d, *cert["spectral_tails"](body, top, end))
    y_min, _, y_max = top["Y_TOP"]
    y_band = top["box"](y_min, y_max)
    for (left, right), (s_lo, s_hi, cap) in zip((edges[0], edges[2]), EXTENSIONS, strict=True):
        endpoints = [left+(right-left)*k/PARTS for k in range(PARTS+1)]
        worst_spread = arb(0)
        minimum = None
        for k, (a, b) in enumerate(zip(endpoints[:-1], endpoints[1:], strict=True), 1):
            angle = top["ball"](a).union(top["ball"](b))
            require(0 < angle < arb(cert["RADIUS"]), "enclosed angle inside spectral radius")
            state = flow(angle, y_band).end_state(end)
            require(all(v > arb("27.65") for v in state[:3]), "positive inverse couplings >27.65")
            cell_minimum = min(v.lower() for v in state[:3])
            minimum = cell_minimum if minimum is None else min(minimum, cell_minimum)
            d12, d23 = state[3:5]
            spread = max(abs(v).abs_upper() for v in (d12, d23, d12+d23))
            require(spread < arb(cap), f"strict full-top spread for [{s_lo}, {s_hi}], cell {k}")
            worst_spread = max(worst_spread, spread)
            print(f"[{s_lo}, {s_hi}] cell {k}/{PARTS}: A_i lower {cell_minimum.str(12)}, "
                  f"spread upper {spread.str(12)}", flush=True)
        print(f"[{s_lo}, {s_hi}]: A_i lower {minimum.str(12)}, "
              f"spread upper {worst_spread.str(12)} < {cap}", flush=True)


if __name__ == "__main__":
    main()
