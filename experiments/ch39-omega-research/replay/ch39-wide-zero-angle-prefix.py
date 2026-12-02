#!/usr/bin/env python3
"""Certify the closed 1e-7-turn prefix and test its survivor at fixed flow scales."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
HEIGHT = 10**7
EPS = "1e-7"
FLOW = "ch39-two-fixed-mass-actual-zeros.py"
FLOW_SHA256 = "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6"
FIXED_SCALES = (
    ("gauge only", "26.9053541", False,
     ((".0768322", ".0768324"), ("-.0796665", "-.0796663"), ("-.0028342", "-.0028340"))),
    ("gauge and full top band", "26.90320645", True,
     ((".08035", ".08045"), ("-.08289", "-.08271"), ("-.00251", "-.00149"))),
)
# Positive existence boxes of the two published crossing flows in s=1e9*d.
# Each fixed-scale tolerance window lies in the corresponding box.
ANGLE_BOXES = (
    ("2.02", "2.16"), ("6.95", "7.45"), ("89", "95"),
    ("2.16", "2.32"), ("6.60", "7.05"), ("90.5", "96.5"),
)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def clocks():
    a, b, c = ((1-arb(s)/1734).acos() for s in (244, 724, 804))
    return (b-a)/(2*arb.pi()), (c-b)/(2*arb.pi())


def hardy_sign(height):
    half = arb(1)/2
    theta = acb(half/2, height/2).lgamma().imag - height*arb.pi().log()/2
    value = (acb(0, theta).exp()*acb(half, height).zeta()).real
    require(value > 0 or value < 0, f"Hardy sign undecided at {height}")
    return 1 if value > 0 else -1


def zero_count(height):
    require(height.is_exact(), "dyadic count endpoint")
    count = height.zeta_nzeros().unique_fmpz()
    require(count is not None, f"zero count undecided at {height}")
    return int(count)


def enclose_zero(left, right):
    left_sign = hardy_sign(left)
    require(left_sign == -hardy_sign(right), "Hardy sign change")
    for _ in range(55):
        midpoint = (left+right)/2
        require(midpoint.is_exact(), "exact Hardy midpoint")
        if hardy_sign(midpoint) == left_sign:
            left = midpoint
        else:
            right = midpoint
    return left.union(right)


def prefix():
    # Keep the scan at the exploratory script's 96-bit precision.
    ctx.prec = 96
    _, v = clocks()
    epsilon = arb(EPS)
    h = epsilon/v
    last = (v*HEIGHT+epsilon).floor().unique_fmpz()
    require(last == 88612, "last positive turn")
    last = int(last)
    require((last+epsilon)/v < HEIGHT < (last+1-epsilon)/v, "height cutoff")
    require(h < 1 and zero_count(arb(1)) == 0, "zero-turn window")
    require((1-epsilon)/v > 100, "first positive turn")

    # Euler summation on discs of radius 1/8, then Cauchy's bound on zeta''.
    n = arb(HEIGHT+2)
    maximum = 1+(arb(8)/5+1+arb(8)/3)*n**(arb(5)/8)
    second_derivative = 2*maximum/(arb(1)/8)**2
    remainder = second_derivative*h*h
    require(remainder < arb(".002036"), "secant remainder cap")

    grid = arb(2)**-45
    fallback_digest = sha256()
    counted = 0
    hits = []
    for k in range(1, last+1):
        center = arb(k)/v
        z0 = acb(arb(1)/2, center).zeta()
        z1 = acb(arb(1)/2, center+h).zeta()
        if abs(z0) > abs(z1-z0)+remainder:
            continue

        counted += 1
        left_index = ((center-h).lower()/grid).floor().unique_fmpz()
        right_index = ((center+h).upper()/grid).ceil().unique_fmpz()
        require(left_index is not None and right_index is not None, "dyadic endpoint indices")
        left_index, right_index = int(left_index)-1, int(right_index)+1
        left, right = left_index*grid, right_index*grid
        require(left < center-h and center+h < right, "strictly outer endpoints")
        before, after = zero_count(left), zero_count(right)
        fallback_digest.update(f"{k},{left_index},{right_index},{before},{after}\n".encode("ascii"))
        if before == after:
            continue
        require(after == before+1, f"total count change at turn {k}")
        # Restore precision after refining so that every scan uses the same arithmetic.
        with ctx.workprec(160):
            height = enclose_zero(left, right)
            u_factor, v_refined = clocks()
            phase = u_factor*height
            lift = phase.floor().unique_fmpz()
            require(lift is not None, "first-clock lift")
            u = phase-int(lift)
            d = k-v_refined*height
            require(0 < height < HEIGHT and abs(d) < arb(EPS), "interior prefix and angle")
            hits.append((k, after, height, u, d))
            print(f"k={k}, N(left)={before}, N(right)={after}, Hardy signs oppose")
            print(f"  count endpoints ({left_index}, {right_index}) * 2^-45")
            print(f"  gamma={height.str(32)}, u={u.str(19)}, d={d.str(20)}")

    require(counted == 105, "number of endpoint-count windows")
    require([(hit[0], hit[1]) for hit in hits] == [(33363, 7372546)], "unique prefix hit")
    _, _, _, u, d = hits[0]
    require(all(abs(u-wall) > arb(".2158") for wall in (0, arb(1)/2, 1)),
            "stable first clock")
    require(arb("5.77103990e-8") < d < arb("5.77103991e-8"), "difference clock")
    scaled_angle = 10**9*abs(d)
    for lower, upper in ANGLE_BOXES:
        require(0 < arb(lower) < arb(upper) < 10**9*arb(EPS), "published box within scan")
        require(scaled_angle < arb(lower) or scaled_angle > arb(upper), "published box missed")
    total = zero_count(arb(HEIGHT))
    require(total == 21136125, "total prefix count")
    print(f"T={HEIGHT}, N(T)={total}, turns={last}, "
          f"secant exclusions={last-counted}, endpoint-count windows={counted}, "
          f"remainder={remainder.str(12)}")
    print(f"endpoint-count rows SHA-256 {fallback_digest.hexdigest()}")
    print("all six published positive angle boxes and their negative reflections miss the prefix")
    return d


def spectral_tails(body, top, end):
    sources = top["prior"]["SOURCES"]
    old_name = "ch39-periodic-scalars-zero-wilson-crossing.py"
    gap_name = "ch39-small-wilson-angle-excludes-all-common-matching-windows.py"
    old = body["checked_source"](old_name, sources[old_name])
    gap = body["checked_source"](gap_name, sources[gap_name])
    for name, digest in gap["SOURCE_HASHES"].items():
        gap["verify_source"](name, digest)
    half_root, direction_norm, _, trace_five = gap["exposure_constants"]()
    displacement = 6*direction_norm*arb(EPS)
    require(displacement < half_root and (half_root-displacement)**2 > arb(".11999"),
            "shifted Dirac gap")
    require(displacement < 1 and (1-displacement)**2 > arb(".99"),
            "shifted nonzero scalar momenta")
    a = (arb(2*10**13)*(-end).exp())**2
    require(a > 1707, "terminal heat parameter")
    scalar = old["flat_tail"](arb(".99")*a)
    fermion = trace_five*(-arb(".11999")*(a-5)).exp()
    require(scalar < arb("1e-732") and fermion < arb("1e-87"), "heat bounds")
    return scalar, fermion


def fixed_flows(angle):

    ctx.prec = 192
    require(sha256((HERE/FLOW).read_bytes()).hexdigest() == FLOW_SHA256,
            "published flow source digest")
    prior = run_path(str(HERE/FLOW))
    for name, digest in prior["DIGESTS"].items():
        prior["check_source"](name, digest)
    body = run_path(str(HERE/prior["BODY"]))
    table = run_path(str(HERE/prior["FIELD_SOURCE"]))
    top = body["top"]
    name = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
    source = body["checked_source"](name, top["prior"]["SOURCES"][name])
    fields = prior["FIELDS"]
    family = tuple(row[:3] for row in fields[:5])
    expected = tuple((*rep, 9+n, 10**9) for rep, n in zip(family, table["HEAVY"], strict=True))
    expected += tuple((*rep, n, 0) for rep, n in zip(family, table["LIGHT"], strict=True) if n)
    require(fields == expected, "two fixed mass tiers")
    require(abs(angle) < arb(EPS), "spectral tail angle radius")
    require(top["GAUGE_INPUT"] == ("0.467453", "0.63811", "1.0583"), "gauge boundary")
    require(top["Y_TOP"] == ("0.8573", "0.8616", "0.8659"), "top boundary")
    sectors = ((source["SM_BETA"], source["SM_MATRIX"]),
               *(body["scalar_coefficients"](row[:3], row[3], source) for row in fields),
               *(source["dirac_group"]((rep,)) for rep in family))
    c, d = top["top_coefficients"](source)
    y_lo, y_center, y_hi = top["Y_TOP"]
    for label, time, with_top, bounds in FIXED_SCALES:
        end = arb(time)
        flow = prior["make_flow_class"](
            top, sectors, c if with_top else (0, 0, 0), d,
            *spectral_tails(body, top, end),
        )
        y_top = top["box"](y_lo, y_hi) if with_top else arb(y_center)
        state = flow(angle, y_top).end_state(end)
        require(all(value > 27 for value in state[:3]), "positive inverse couplings")
        d12, d23 = state[3:5]
        pairs = (d12, d23, d12+d23)
        for pair, (lower, upper) in zip(pairs, bounds, strict=True):
            require(arb(lower) < pair < arb(upper), f"signed difference at {label}")
        require(-d23 > max(abs(d12).upper(), abs(d12+d23).upper()),
                f"attaining pair at {label}")
        spread = -d23
        print(f"{label}, t={time}, mu/GeV={(1000*end.exp()).str(20)}")
        print(f"  A={tuple(value.str(14) for value in state[:3])}")
        print(f"  signed D12,D23,D13={tuple(pair.str(14) for pair in pairs)}")
        print(f"  spread={spread.str(14)}")
        require(spread > arb(".001"), f"strictly outside tolerance at {label}")
    require(arb(".0081858")*angle**2 > arb("2.72e-17"), "relative angular energy lower bound")
    require(1060*angle**2 < arb("3.54e-12"), "relative angular energy upper bound")
    print("relative one-loop angular energy / M_KK^4 in (2.72e-17, 3.54e-12)")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--prefix-only", action="store_true")
    args = parser.parse_args()
    ctx.threads = 1
    d = prefix()
    if not args.prefix_only:
        fixed_flows(d)


if __name__ == "__main__":
    main()
