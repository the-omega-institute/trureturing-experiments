#!/usr/bin/env python3
"""Enclose the nonzero-winding vacuum energy and its fixed-mass radial derivative."""

from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
MODEL = "ch39-complete-scalar-families-stabilize-the-wilson-crossing.py"
SOURCES = {
    MODEL: "ee1663da286502a8f597f81a4b0b65ab93f8729e23744fe8ecefde309f9b4470",
    "ch39-periodic-scalars-zero-wilson-crossing.md":
        "4feab5c48bbcd02213fa94c91c43e3acc5e436efdb06e7a507854f378f0f7ed7",
    "ch39-fixed-crossing-wilson-vacuum-energy-competitor.md":
        "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
    "ch39-periodic-scalars-two-loop-flow.md":
        "935afeb4338a8acb9ac1dd443cff58b81d79c3a753c2343a4bd5bc2a20d9fd16",
    "ch39-periodic-scalars-actual-zero-angle-tolerance.md":
        "ca90411ccbe580917c18ef4cb76d32e10ca7d987c665fe910d157b134d67ac94",
    "ch39-periodic-scalars-fixed-mass-two-loop-wilson.md":
        "0ddc3de6a80b9eac60853040a55fb253e416c39f6ee768ee0d39cc674cb7394f",
}


def require(condition, detail):
    if not condition:
        raise RuntimeError(detail)


def winding_counts(limit):
    # Translate the five coordinates to minimum zero and fix the first zero.
    norms, diameters = Counter(), Counter()
    for first_zero in range(5):
        for left in product(range(1, limit + 1), repeat=first_zero):
            for right in product(range(limit + 1), repeat=4 - first_zero):
                vector = (*left, 0, *right)
                diameter = max(vector)
                if diameter == 0:
                    continue
                norm = 5 * sum(x*x for x in vector) - sum(vector)**2
                require(norm >= 4 and 2 * norm >= 5 * diameter**2, "winding norm floors")
                norms[norm] += 1
                diameters[diameter] += 1
    require(norms[4] == 10, "ten shortest windings")
    require(diameters == Counter({j: 20*j**3 + 10*j for j in range(1, limit + 1)}),
            "diameter counts")
    return norms


def power_sum(counts, limit, power):
    partial = sum(count * (arb(5)/norm)**power for norm, count in sorted(counts.items()))
    # Integrate the two decreasing power-law terms above the last full shell.
    radius = arb(limit)
    tail = 2**power * (
        20 * radius**(4 - 2*power)/(2*power - 4)
        + 10 * radius**(2 - 2*power)/(2*power - 2)
    )
    return partial, partial + tail


def check_upper(label, lower_j, slope_j, angle_coefficient, excess, mass_moment, angle,
                energy_limit, radial_limit):
    loss = slope_j * mass_moment
    angle_loss = angle_coefficient * angle**2
    energy = -excess * lower_j + loss + angle_loss
    radial = -4*excess * lower_j + 2*loss + 4*angle_loss
    require(energy < arb(energy_limit), label + " energy bound")
    require(radial < arb(radial_limit), label + " radial bound")
    print(label, "energy upper", energy.str(18), "radial upper", radial.str(18))


def main():
    ctx.prec = 256
    ctx.threads = 1
    for name, digest in SOURCES.items():
        require(sha256((HERE/name).read_bytes()).hexdigest() == digest, name)
    model = run_path(str(HERE/MODEL))
    family, copies, mass, kk = (model[key] for key in ("FAMILY", "COPIES", "MASS", "KK"))
    components = sum(color*weak for _, color, weak in family)
    fermion = 2*4*components
    scalars, doublets = copies*components, 8*2
    total_scalar = scalars + doublets
    excess = total_scalar - fermion
    charge_moment = (8 + copies) * sum(q*q*color*weak for q, color, weak in family)
    charge_moment += doublets * 3**2
    require((fermion, scalars, doublets, charge_moment) == (120, 135, 16, 2184),
            "multiplicities, including the Dirac determinant and internal spin")
    require((mass, kk) == (10**9, 2*10**16), "physical mass and KK anchor")

    pi = arb.pi()
    root_five = arb(5).sqrt()
    shortest = arb(4)/5
    vac_norm = 6 / (16*root_five*pi**8)
    mass_norm = 2 / (16*root_five*pi**6)
    mass_moment = scalars*(arb(mass)/kk)**2 + doublets*(arb(430335)/kk)**2
    require(0 < arb("13673.79465") and arb("13673.79467") < 430290 < 430335 < mass,
            "both positive matching mass boxes")
    shell_5_2 = 2**2*arb(2).sqrt() * (40 + arb(40)/3)
    require(shell_5_2 < 302, "coarse diameter sum")
    check_upper("ten shortest windings, both mass boxes, zero angle",
                vac_norm*10/shortest**4, mass_norm*302/shortest.sqrt(),
                arb(0), excess, mass_moment, arb(0), "-0.013376", "-0.053506")

    limit = 8
    counts = winding_counts(limit)
    _, epstein3_upper = power_sum(counts, limit, 3)
    epstein4_lower, epstein4_upper = power_sum(counts, limit, 4)
    j_lower, j_upper = vac_norm*epstein4_lower, vac_norm*epstein4_upper
    j_slope = mass_norm*epstein3_upper
    # The second moment along the short line is half of the q^(-3) sum.
    angular = pi**2 * charge_moment * vac_norm * epstein3_upper
    require(arb("0.00066242624") < j_lower < j_upper < arb("0.00066277326"), "J(0)")
    require(j_slope < arb("0.002577143") and angular < arb("16.885441"), "slope and angle")
    print("J(0) lower and upper:", j_lower.str(18), j_upper.str(18))
    print("J slope and angle coefficient uppers:", j_slope.str(18), angular.str(18))

    require(-(fermion+total_scalar)*j_upper > arb("-0.17962"), "energy lower bound")
    require(-4*(fermion+total_scalar)*j_upper > arb("-0.71845"), "radial lower bound")
    # Covers the per-mille neighborhood and the shifted two-loop roots.
    require(arb("1.60e-14") < arb("5.0691e-12") < arb("0.001"), "source angle windows")
    check_upper("both mass boxes, full short line |d| <= 0.001",
                j_lower, j_slope, angular, excess, mass_moment, arb("0.001"),
                "-0.0205183", "-0.0820733")
    check_upper("each mass ratio <= 11/50, full short line |d| <= 0.001",
                j_lower, j_slope, angular, excess, total_scalar*(arb(11)/50)**2,
                arb("0.001"), "-0.00168", "-0.04440")
    retune_delta = doublets*j_slope*(arb(430335)/kk)**2
    require(retune_delta < arb("1.91e-23") and 2*retune_delta < arb("3.82e-23"),
            "change of the one-loop energy and derivative under two-loop retuning")
    print("retune absolute differences upper:", retune_delta.str(18),
          (2*retune_delta).str(18))

    gap = (arb("0.12").sqrt() - 6*arb(2).sqrt()/1000)**2
    require(gap > arb("0.11419"), "uniform positive Dirac spectrum")


if __name__ == "__main__":
    main()
