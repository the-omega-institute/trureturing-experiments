#!/usr/bin/env python3
"""Replay the actual low/middle Wilson-angle pairs and the common-grid margins."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCE = "ch39-two-fixed-mass-actual-zeros.py"
SOURCE_SHA256 = "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6"
DYADIC_DENOMINATOR = 2**44
ETA = "0.005"
SPREAD_LIMIT = "0.001"
# Branch, t, ordinal n, nearest lift k, outer height numerators, d bounds, spread cap.
WITNESSES = (
    ("low", "26.62457383", 11261467729, 32672857,
     (64865539072772435363584, 64865539072772435524394),
     ("2.210681e-9", "2.210682e-9"), "0.000788444"),
    ("low", "26.62457383", 17407131733, 49436372,
     (98146204954838003659757, 98146204954838003820567),
     ("-2.221625e-9", "-2.221624e-9"), "0.000452556"),
    ("middle", "26.6508", 8533062591, 25101755,
     (49834603375751943190948, 49834603375751943595951),
     ("6.812833e-9", "6.812835e-9"), "0.000360069"),
    ("middle", "26.6508", 9246927185, 27092488,
     (53786812672752152966864, 53786812672752153371867),
     ("-6.815135e-9", "-6.815133e-9"), "0.000309079"),
)


def check_source():
    if sha256((HERE/SOURCE).read_bytes()).hexdigest() != SOURCE_SHA256:
        raise RuntimeError(f"source digest: {SOURCE}")
    return run_path(str(HERE/SOURCE))


def isolate_angle(cert, n, k, numerators, bounds):
    require, hardy_sign = cert["require"], cert["hardy_sign"]
    left, right = (arb(v)/DYADIC_DENOMINATOR for v in numerators)
    require(left.is_exact() and right.is_exact(), f"exact height endpoints for {n}")
    counts = left.zeta_nzeros(), right.zeta_nzeros()
    require(all(count.is_exact() for count in counts) and counts == (n-1, n),
            f"full-strip count for {n}")
    sign_left, sign_right = hardy_sign(left), hardy_sign(right)
    require(sign_left == -sign_right, f"Hardy sign change for {n}")
    for _ in range(30):
        midpoint = (left+right)/2
        require(midpoint.is_exact(), f"exact bisection midpoint for {n}")
        if hardy_sign(midpoint) == sign_left:
            left = midpoint
        else:
            right = midpoint
    height = left.union(right)
    theta244, theta724, theta804 = ((1-arb(s)/1734).acos() for s in (244, 724, 804))
    first_clock = (theta724-theta244)*height/(2*arb.pi())
    lift = first_clock.floor().unique_fmpz()
    require(lift is not None, f"integer first-clock lift for {n}")
    u = first_clock-int(lift)
    d = k-(theta804-theta724)*height/(2*arb.pi())
    require(arb(bounds[0]) < d < arb(bounds[1]), f"strict signed angle interval for {n}")
    require(abs(d) < arb(cert["RADIUS"]), f"nearest lift and heat-tail domain for {n}")
    require(all(abs(u-wall) > arb(ETA) for wall in (0, arb(1)/2, 1)),
            f"strict first-clock stability for {n}")
    print(f"{n}: N=({n-1}, {n}), Hardy Z signs=({sign_left}, {sign_right}), k={k}")
    print(f"  gamma={height.str(29)}, u={u.str(20)}, d={d.str(14)}", flush=True)
    return d


def heat_flow(cert, end):
    for name, digest in cert["DIGESTS"].items():
        cert["check_source"](name, digest)
    body = run_path(str(HERE/cert["BODY"]))
    top = body["top"]
    name = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
    source = body["checked_source"](name, top["prior"]["SOURCES"][name])
    fields = cert["FIELDS"]
    family = tuple(row[:3] for row in fields[:5])
    sectors = (
        (source["SM_BETA"], source["SM_MATRIX"]),
        *(body["scalar_coefficients"](row[:3], row[3], source) for row in fields),
        *(source["dirac_group"]((rep,)) for rep in family),
    )
    c, d = top["top_coefficients"](source)
    flow = cert["make_flow_class"](top, sectors, c, d, *cert["spectral_tails"](body, top, end))
    cert["require"](top["GAUGE_INPUT"] == ("0.467453", "0.63811", "1.0583"), "1 TeV gauge input")
    cert["require"](top["Y_TOP"] == ("0.8573", "0.8616", "0.8659"), "1 TeV top input band")
    return flow, top["box"](top["Y_TOP"][0], top["Y_TOP"][-1])


def check_grid_margin(require, outer_end, cap):
    # From 10a381df, on the enlarged tube and with sup heat error <= 1e-17.
    error = 2*(1000*arb("1e-17")+2*arb("1e-80"))*((outer_end/2).exp()-1)
    require(error < arb("2e-8"), "common flow perturbation bound")
    require(arb(cap)+2*error < arb(SPREAD_LIMIT), "finite grid spread margin")


def check_cross_background_cost(require):
    # From 8c908aef, F_A'' lies between these two constants for |d| <= 93.49e-9.
    lower, upper = arb("4.2566196"), arb("33.888472")
    outer_floor = lower*arb("93.325e-9")**2
    for angle, ratio_cap in (("2.210682e-9", "0.004468"), ("2.221625e-9", "0.004512")):
        inner_ceiling = upper*arb(angle)**2
        require(inner_ceiling/outer_floor < arb(ratio_cap), "relative angle cost ratio")
        require(arb(2*10**16)**4*(outer_floor-inner_ceiling)/2 > arb("2.9524e51"),
                "strict dimensionful relative angle cost gap")
        print(f"  |d|<{angle}: cost ratio<{ratio_cap}, cost saving>2.9524e51 GeV^4")


def main():
    ctx.prec, ctx.threads = 192, 1
    cert = check_source()
    require = cert["require"]
    outer_end = arb(cert["STOP"])
    flow, top_band = heat_flow(cert, outer_end)
    for branch, stop, n, k, endpoints, bounds, cap in WITNESSES:
        end = arb(stop)
        require(0 < end < outer_end, f"{branch} lies within the common time window")
        angle = isolate_angle(cert, n, k, endpoints, bounds)
        state = flow(angle, top_band).end_state(end)
        require(all(a > 10 for a in state[:3]) and state[-1] < 0, f"physical endpoint for {n}")
        d12, d23 = state[3:5]
        spread = max(abs(pair).abs_upper() for pair in (d12, d23, d12+d23))
        print(f"  {branch} t={stop}, mu/GeV={(cert['M0']*end.exp()).str(18)}, "
              f"Delta upper={spread.str(15)} < {cap}", flush=True)
        require(spread < arb(cap), f"continuous full-top spread for {n}")
        check_grid_margin(require, outer_end, cap)
    for n, _, _, _, _, stability in cert["ZEROS"]:
        require(arb(stability) > arb(ETA), f"outer first-clock stability for {n}")
        check_grid_margin(require, outer_end, cert["CERTIFIED_CAPS"][n][-1])
    check_cross_background_cost(require)
    print("All six witnesses: eta=0.005, |Delta_L-Delta|<4e-8, Delta_L<0.001 "
          "whenever L exceeds the common chirality and heat-convergence thresholds.")


if __name__ == "__main__":
    main()
