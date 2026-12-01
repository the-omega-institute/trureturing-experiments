#!/usr/bin/env python3
"""Replay the fixed-scale adjacent-pair crossing with the complete Higgs tower."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
ADJACENT = "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test"
SOURCES = {
    f"{ADJACENT}.md": "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    f"{ADJACENT}.py": "57206dc38c2cb87320a221101c19550680a1054c374e827ef1b48709434d4957",
    "ch39-uniform-covariant-levels-positive-hypercharge-higgs.md":
        "2be577389d457904657068c601382d9896de995eedf04e4ee9a4dfa5f6da9a2c",
    "ch39-rank-five-input-box-two-doublets.md":
        "fc0866350117fde45e936c1f9ed54957b8c25c12d39e70507b1a61530b32bb4e",
}
MU0 = 1000
MKK = 2 * 10**16
UPPER_TIME = (MKK // MU0)**2
CENTER = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
RADIUS = tuple(map(F, ("0.000027", "0.00003", "0.0030")))
P = (5, 3, -8)


def ball(rational):
    rational = F(rational)
    return arb(rational.numerator) / rational.denominator


def enclose(label, value, lower, upper):
    assert ball(lower) < value < ball(upper), (label, value)
    print(f"{label} in ({lower}, {upper})")


def hull(values):
    return min(value.lower() for value in values).union(
        max(value.upper() for value in values)
    )


def dot(left, right):
    return sum(x*y for x, y in zip(left, right, strict=True))


def field_coefficients(charge, color, weak, spin_factor):
    indices = (
        F(3, 5)*F(charge, 6)**2*color*weak,
        F(color, 2) if weak == 2 else 0,
        F(weak, 2) if color == 3 else 0,
    )
    return tuple(spin_factor*index for index in indices)


def check_projections():
    fields = ((1, 3, 2), (-4, 3, 1), (2, 3, 1), (-3, 1, 2), (6, 1, 1))
    odd = [0, 0, 0]
    even = [0, 0, 0]
    for charge, color, weak in fields:
        weights = field_coefficients(charge, color, weak, F(4, 3))
        column = odd if charge % 2 else even
        for i, weight in enumerate(weights):
            column[i] += weight
    assert tuple(odd) == (F(8, 15), F(8, 3), F(4, 3))
    assert tuple(even) == (F(32, 15), 0, F(4, 3))
    assert dot(P, odd) == dot(P, even) == sum(P) == 0
    assert odd[1] - odd[2] == F(4, 3) == even[2] - even[1]

    higgs = field_coefficients(3, 1, 2, F(1, 3))
    standard_model = (F(41, 10), F(-19, 6), -7)
    replacement = tuple(b - h for b, h in zip(standard_model, higgs, strict=True))
    assert higgs == (F(1, 10), F(1, 6), 0)
    assert replacement == (4, F(-10, 3), -7)
    assert dot(P, higgs) == 1 and dot(P, replacement) == 66
    assert dot(P, standard_model) == 67
    print("P annihilates both Dirac columns, P.bH = 1, P.b = 66 or 67")
    return replacement, standard_model, higgs


def integer_theta_bound(time):
    return 1 + 2 / (arb(time).exp() - 1)


def check_scalar_spectrum():
    shells = {}
    shift = (0, 0, F(1, 2), F(-1, 2))
    # Q[p] >= |p|^2 excludes all other coordinates at Q <= 3/2.
    for n in product(range(-1, 2), range(-1, 2), (-1, 0), (0, 1)):
        momentum = tuple(i + z for i, z in zip(n, shift, strict=True))
        square = dot(momentum, momentum) + sum(momentum)**2
        assert (square - F(1, 2)).denominator == 1
        if square <= F(3, 2):
            shells[square] = shells.get(square, 0) + 1
    assert shells == {F(1, 2): 2, F(3, 2): 6}
    half_theta = 2 * ball("-0.25").exp() / (1 - arb(-2).exp())
    assert integer_theta_bound(1)**2 * half_theta**2 < 16
    assert 4 * integer_theta_bound(1)**4 < 100
    assert UPPER_TIME == 4 * 10**26
    enclose("scalar mass at s=1/2 [GeV]", MKK * ball("0.5").sqrt(),
            "14142135623730950", "14142135623730951")
    enclose("scalar mass at s=3/2 [GeV]", MKK * ball("1.5").sqrt(),
            "24494897427831780", "24494897427831781")
    print("scalar shell multiplicities at s=1/2 and 3/2 are 2 and 6")


def trace_tail(time, minimum, half_trace_at_one):
    return half_trace_at_one * (-(time - 1)*minimum).exp() / (time*minimum)


def upper_scalar_weight(time):
    # Two lowest complex doublets cancel the factor 1/2 in their combined
    # exposure. Every other doublet has s >= 3/2.
    return (time/2).expint(1) + trace_tail(time, ball("1.5"), 8)


def unshifted_values(couplings, projected_slope, weak_color_slope, two_pi):
    inputs = tuple(2*two_pi / ball(gi)**2 for gi in couplings)
    log_scale = two_pi * dot(P, inputs) / projected_slope
    contrast = ball(F(3, 4)) * (two_pi*(inputs[1] - inputs[2])
                                - weak_color_slope*log_scale)
    common = inputs[2] + (7*log_scale - ball(F(4, 3))*contrast) / two_pi
    return log_scale, contrast, common


def check_crossing(baseline, higgs, couplings, limits):
    two_pi = 2 * arb.pi()
    projected_slope = dot(P, baseline)
    assert projected_slope in (66, 67)
    projected_slope = int(projected_slope)
    weak_color_slope = baseline[1] - baseline[2]
    higgs_difference = higgs[1] - higgs[2]
    contrast_correction = F(3, 4)*(weak_color_slope/projected_slope - higgs_difference)
    color_correction = -F(7, projected_slope) - F(4, 3)*contrast_correction
    assert contrast_correction == -F(11, 2*projected_slope)
    assert color_correction == F(1, 3*projected_slope)
    columns = zip(*(unshifted_values(g, projected_slope, ball(weak_color_slope), two_pi)
                    for g in couplings), strict=True)
    log_scale0, contrast0, common0 = map(hull, columns)
    assert log_scale0 > 0

    # Monotonicity gives L <= L0, so the heat time at L0 bounds the full
    # scalar exposure at the exact root from above.
    a0_min = UPPER_TIME * (-2*log_scale0.upper()).exp()
    upper = upper_scalar_weight(a0_min.lower()).upper()
    log_scale = log_scale0 - arb(0).union(upper)/projected_slope
    log_endpoints = (log_scale.lower(), log_scale.upper())
    scale = hull([MU0 * endpoint.exp() for endpoint in log_endpoints])
    time = hull([UPPER_TIME * (-2*endpoint).exp() for endpoint in log_endpoints])
    enclose("mu [GeV]", scale, *limits["scale"])
    enclose("a", time, *limits["time"])

    assert UPPER_TIME//2 > 1000
    lower = ((time.upper()/2).expint(1) - arb(-1000).exp()).lower()
    assert 0 < lower < upper
    scalar_lower, scalar_upper = limits["scalar"]
    assert ball(scalar_lower) < lower < upper < ball(scalar_upper)
    print(f"W_H (full scalar tower) in ({scalar_lower}, {scalar_upper})")
    scalar_weight = lower.union(upper)
    contrast = contrast0 + ball(contrast_correction)*scalar_weight
    enclose("required W_o-W_e", contrast, *limits["contrast"])

    min_time, max_time = map(ball, limits["time"])
    flat_nontrivial = trace_tail(min_time, ball(F(3, 40)), 50)
    flat_trivial_even = trace_tail(min_time, ball(F(1, 2)), 50)
    even = trace_tail(min_time, ball(F(1, 25)), 50)
    assert flat_nontrivial < ball(limits["flat"])
    assert flat_trivial_even < ball(limits["trivial_even"])
    assert flat_nontrivial < contrast < 4*log_scale - flat_trivial_even
    print(f"strict signs at every flat limit, W_(j!=0) < {limits['flat']}")
    assert even < ball(limits["even"])
    print(f"stable even tower W_e < {limits['even']}")

    common = (common0 + ball(color_correction)*scalar_weight/two_pi
              - ball(F(8, 3))*arb(0).union(even)/two_pi)
    enclose("common inverse coupling", common, *limits["common"])

    # Each eigenvalue of the rank-two Bochner Laplacian has two copies
    # from the parallel negative spinors. The upper bound uses K(10).
    small_square, large_square = ball("1e-11"), ball("1e-6")
    assert UPPER_TIME*small_square > 1000
    if_light = (max_time*small_square).expint(1) - arb(-1000).exp()
    if_heavy = (2 * integer_theta_bound(10)**4 * (10*large_square).exp()
                * (min_time*large_square).expint(1))
    assert if_light > contrast + even and if_heavy < contrast
    assert MKK*small_square.sqrt() > arb("6.32e10")
    print("lightest odd mass in (6.32e10, 2e13) GeV, every even mass > 4e15 GeV")
    return scale


def main():
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name

    run_path(str(HERE / f"{ADJACENT}.py"))["main"]()
    ctx.prec = 832
    ctx.threads = 1
    replacement, standard_model, higgs = check_projections()
    check_scalar_spectrum()
    corners = [
        tuple(g + sign*h for g, sign, h in zip(CENTER, signs, RADIUS, strict=True))
        for signs in product((-1, 1), repeat=3)
    ]

    print("Replacement, central inputs")
    pure = check_crossing(replacement, higgs, [CENTER], {
        "scale": ("1012092948962073", "1012092948962074"),
        "time": ("390.49", "390.51"), "scalar": ("8e-88", "9e-88"),
        "contrast": ("16.54067517", "16.54067518"),
        "flat": "4e-13", "trivial_even": "7e-86", "even": "6e-7",
        "common": ("38.506631", "38.506632"),
    })
    print("Replacement, full marginal input box")
    check_crossing(replacement, higgs, corners, {
        "scale": ("9.60e14", "1.067e15"),
        "time": ("350", "435"), "scalar": ("0", "1e-76"),
        "contrast": ("16.35", "16.73"),
        "flat": "1e-11", "trivial_even": "1e-76", "even": "4e-6",
        "common": ("38.45", "38.56"),
    })

    print("Spectator, central inputs")
    spectator = check_crossing(standard_model, higgs, [CENTER], {
        "scale": ("669943233741440", "669943233741441"),
        "time": ("891.21", "891.23"), "scalar": ("6e-197", "7e-197"),
        "contrast": ("14.27147027", "14.27147028"),
        "flat": "8e-30", "trivial_even": "6e-195", "even": "5e-16",
        "common": ("38.52851969", "38.52851970"),
    })
    enclose("replacement/spectator scale ratio", pure/spectator, "1.5107", "1.5108")
    print("Spectator, full marginal input box")
    check_crossing(standard_model, higgs, corners, {
        "scale": ("6.36e14", "7.06e14"),
        "time": ("800", "990"), "scalar": ("0", "1e-175"),
        "contrast": ("14.08", "14.46"),
        "flat": "1e-25", "trivial_even": "1e-170", "even": "1e-12",
        "common": ("38.47", "38.59"),
    })


if __name__ == "__main__":
    main()
