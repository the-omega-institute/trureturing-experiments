#!/usr/bin/env python3
"""Replay the scalar winding bounds after the fixed 8D EH Weyl rescaling."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
RADIAL = "ch39-periodic-scalars-nonzero-winding-radial.py"
FAMILY = "ch39-complete-scalar-families-stabilize-the-wilson-crossing.py"
TIERS = "ch39-two-fixed-mass-periodic-scalars.py"
SOURCES = {
    RADIAL: "a04ba00b4aa803eb4dfcd4a8ba8ee5c5dd6d2d1f8e7e6332e038a7f8cafe1eb7",
    FAMILY: "ee1663da286502a8f597f81a4b0b65ab93f8729e23744fe8ecefde309f9b4470",
    TIERS: "ed8f9b6f796550843ce7da2ac2cb54b5b140d3ac6196519efb580bf4e49c4009",
    "ch39-periodic-scalars-zero-wilson-crossing.md":
        "4feab5c48bbcd02213fa94c91c43e3acc5e436efdb06e7a507854f378f0f7ed7",
    "ch39-periodic-scalars-two-loop-flow.md":
        "935afeb4338a8acb9ac1dd443cff58b81d79c3a753c2343a4bd5bc2a20d9fd16",
    "ch39-fixed-crossing-wilson-vacuum-energy-competitor.md":
        "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
    "ch39-zero-angle-ordinals-and-universal-gauge-spread.md":
        "ad93aeb62bcbbeb76276f076c7b797e7060bffac25f728196a2ccbfbaacf2928",
}


def require(condition, detail):
    if not condition:
        raise RuntimeError(detail)


def check_bound(name, j_lower, slope_upper, angle_upper, excess, mass_moment, radius,
                k_limit, potential_limit=None):
    upper = -32 * excess * j_lower + 12 * slope_upper * mass_moment + 32 * angle_upper * radius**2
    require(upper < arb(k_limit), name + " curvature upper bound")
    if potential_limit is not None:
        require(upper / 32 < arb(potential_limit), name + " necessary minimum energy")
    print(f"{name}: K < {k_limit}")
    if potential_limit is not None:
        print(f"{name}: a radial minimum requires normalized V < {potential_limit}")


def check_ordinals(j_lower, slope_upper, angle_upper, mass_moment):
    theta244, theta724, theta804 = ((1 - arb(distance) / 1734).acos()
                                   for distance in (244, 724, 804))
    two_pi = 2 * arb.pi()
    slack = arb(2)**-30
    for ordinal, k_limit in (
        (237, "-1.01748644"),
        (315, "-1.01708760"),
        (483, "-1.01706513"),
        (754, "-1.01718185"),
    ):
        zero = acb.zeta_zero(ordinal)
        gamma = zero.imag
        require(zero.real == arb(1)/2 and gamma.is_finite(), f"zero {ordinal}")
        left, right = gamma - slack, gamma + slack
        require(0 < left < right < 3 * 10**12, f"zero {ordinal} isolation range")
        require(left.zeta_nzeros() == ordinal - 1 and right.zeta_nzeros() == ordinal,
                f"zero {ordinal} count")
        u = gamma * (theta724 - theta244) / two_pi
        d = gamma * (theta724 - theta804) / two_pi
        turn = (d + arb("0.5")).floor().unique_fmpz()
        require(not (2 * u).sin_pi().contains(0) and turn is not None,
                f"zero {ordinal} stable clock and short-line lift")
        d -= turn
        require(abs(d) < arb("0.001"), f"zero {ordinal} in short-line box")
        print(f"zero {ordinal}: d = {d.str(13)}")
        check_bound(f"two fixed masses, zero {ordinal}", j_lower, slope_upper, angle_upper, 48,
                    mass_moment, abs(d), k_limit, "-0.03178")


def main():
    ctx.prec = 256
    ctx.threads = 1
    for name, digest in SOURCES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest, "source changed: " + name)

    radial = run_path(str(HERE / RADIAL))
    family_source = run_path(str(HERE / FAMILY))
    tiers = run_path(str(HERE / TIERS))
    family = family_source["FAMILY"]
    copies, heavy_mass, anchor = (family_source[key] for key in ("COPIES", "MASS", "KK"))
    require((copies, heavy_mass, anchor) == (9, 10**9, 2 * 10**16), "physical inputs")
    dimensions = tuple(color * weak for _, color, weak in family)
    square_charges = tuple(q*q * dim for (q, _, _), dim in zip(family, dimensions, strict=True))
    family_components = copies * sum(dimensions)
    fermion_bound = 8 * sum(dimensions)
    light_extra = tiers["LIGHT"]
    heavy_extra = tiers["HEAVY"]
    light_components = sum(n * dim for n, dim in zip(light_extra, dimensions, strict=True))
    heavy_components = family_components + sum(n * dim for n, dim in
                                                zip(heavy_extra, dimensions, strict=True))
    common_charge = (8 + copies) * sum(square_charges)
    doublet_charge = common_charge + 16 * 3**2
    two_tier_charge = common_charge + sum((l + h) * charge for l, h, charge in
                                          zip(light_extra, heavy_extra, square_charges, strict=True))
    require((family_components, fermion_bound, light_components, heavy_components,
             doublet_charge, two_tier_charge) == (135, 120, 15, 153, 2184, 2214), "field counts")

    limit = 8
    counts = radial["winding_counts"](limit)
    _, epstein3_upper = radial["power_sum"](counts, limit, 3)
    epstein4_lower, _ = radial["power_sum"](counts, limit, 4)
    pi, sqrt5 = arb.pi(), arb(5).sqrt()
    j_lower = 6 * epstein4_lower / (16 * sqrt5 * pi**8)
    slope_upper = 2 * epstein3_upper / (16 * sqrt5 * pi**6)
    angle_unit = 3 * slope_upper
    doublet_angle = angle_unit * doublet_charge
    two_tier_angle = angle_unit * two_tier_charge
    require(arb("0.00066242624") < j_lower and slope_upper < arb("0.002577143"), "J and L")
    require(doublet_angle < arb("16.885441") and two_tier_angle < arb("17.117384"), "angular bounds")
    print("J(0) >", j_lower.lower().str(18), "L <", slope_upper.upper().str(18))
    print("B upper, eight doublets:", doublet_angle.upper().str(18))
    print("B upper, two fixed masses:", two_tier_angle.upper().str(18))

    radius = arb("0.001")
    require(0 < arb("13673.79465") < arb("13673.79467") < 430290 < 430335 < heavy_mass,
            "doublet mass boxes")
    # Use the printed decimal bounds for every parameter-box check.
    j_lower = arb("0.00066242624")
    slope_upper = arb("0.002577143")
    doublet_angle, two_tier_angle = arb("16.885441"), arb("17.117384")
    doublet_moment = family_components * (arb(heavy_mass)/anchor)**2 + 16 * (arb(430335)/anchor)**2
    two_tier_moment = heavy_components * (arb(heavy_mass)/anchor)**2
    check_bound("eight doublets, both physical mass boxes", j_lower, slope_upper, doublet_angle,
                31, doublet_moment, radius, "-0.65658649", "-0.02051832")
    check_bound("two fixed masses, physical masses", j_lower, slope_upper, two_tier_angle,
                48, two_tier_moment, radius, "-1.01693894", "-0.03177934")
    check_bound("eight doublets, mass ratios <= 0.374", j_lower, slope_upper, doublet_angle,
                31, 151 * arb("0.374")**2, radius, "-0.0033959")
    check_bound("two fixed masses, massive ratio <= 0.463", j_lower, slope_upper, two_tier_angle,
                48, 153 * arb("0.463")**2, radius, "-0.0026231")

    check_ordinals(j_lower, slope_upper, two_tier_angle, two_tier_moment)


if __name__ == "__main__":
    main()
