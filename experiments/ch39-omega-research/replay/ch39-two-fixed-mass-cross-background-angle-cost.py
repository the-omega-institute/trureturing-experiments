#!/usr/bin/env python3
"""Exact rational bounds on the relative angle cost of the two-mass field table."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt

# The five original Dirac towers (charge, representation dimension).
FERMIONS = ((1, 6), (-4, 3), (2, 3), (-3, 2), (6, 1))
# Seven scalar rows (charge, representation dimension, copies, mass in GeV).
SCALARS = (
    (1, 6, 10, 10**9), (-4, 3, 9, 10**9), (2, 3, 9, 10**9),
    (-3, 2, 15, 10**9), (6, 1, 9, 10**9), (1, 6, 2, 0), (-4, 3, 1, 0),
)
M = 2 * 10**16
OUTER = F("93.49e-9")
INNER = F("93.325e-9")
WITNESS = (F("-1.8733403566e-9"), F("-1.8733403563e-9"))
# Strict signed angle enclosures at 17f1d31a and 54f3906d.
CANDIDATES = (
    (1665780304, F("-93.3795355399e-9"), F("-93.3795355397e-9")),
    (2852211511, F("93.4152325953e-9"), F("93.4152325955e-9")),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def arctan_bounds(denominator):
    terms = 12
    partial = sum(F((-1)**j, (2*j + 1) * denominator**(2*j + 1))
                  for j in range(terms))
    return partial, partial + F(1, (2*terms + 1) * denominator**(2*terms + 1))


def pi_bounds():
    # Machin identity, alternating-series remainder.
    low_5, high_5 = arctan_bounds(5)
    low_239, high_239 = arctan_bounds(239)
    return 16*low_5 - 4*high_239, 16*high_5 - 4*low_239


def log_million_upper():
    x = F(9, 11)
    terms = 64
    partial = sum(x**(2*j+1) / (2*j+1) for j in range(terms))
    tail = x**(2*terms+1) / ((2*terms+1) * (1-x*x))
    return 12*(partial + tail)


def zeta_three_upper():
    terms = 128
    return sum(F(1, j**3) for j in range(1, terms+1)) + F(1, 2*terms**2)


def winding_bounds(cutoff):
    """Use (w1,w2,w3,w4,0) as the unique representative of a translation class."""
    counts = Counter()
    characters = Counter()
    diameters = Counter()
    for w in product(range(-cutoff, cutoff+1), repeat=4):
        diameter = max(0, *w) - min(0, *w)
        if not 0 < diameter <= cutoff:
            continue
        length = 5*sum(x*x for x in w) - sum(w)**2  # 5 q_*
        require(2*length >= 5*diameter**2, "diameter lower bound")
        counts[length] += 1
        characters[length] += (w[2] - w[3])**2
        diameters[diameter] += 1
    for j in range(1, cutoff+1):
        require(diameters[j] == 20*j**3 + 10*j, "diameter shell count")
    # In each permutation-invariant length shell the ten pair moments agree.
    for length, count in counts.items():
        require(10*characters[length] == length*count, "pair moment identity")
    finite = sum(F(125*count, 2*length**3) for length, count in counts.items())
    direct = sum(F(625*weight, length**4) for length, weight in characters.items())
    require(finite == direct, "exact character-weighted moment")
    tail = F(40, cutoff**2) + F(10, cutoff**4)
    return finite, finite+tail, F(max(counts), 5), sum(counts.values())


def main():
    fermion = 8*sum(dimension*charge**2 for charge, dimension in FERMIONS)
    light = sum(dimension*copies*charge**2 for charge, dimension, copies, mass
                in SCALARS if mass == 0)
    heavy = sum(dimension*copies*charge**2 for charge, dimension, copies, mass
                in SCALARS if mass > 0)
    w2 = fermion + light + heavy
    w4 = (
        8*sum(dimension*charge**4 for charge, dimension in FERMIONS)
        + sum(dimension*copies*charge**4 for charge, dimension, copies, _ in SCALARS)
    )
    require((fermion, light, heavy, w2, w4) == (960, 60, 1194, 2214, 40518),
            "all five fermion and seven scalar charge moments")
    require(sum(d*c for _, d, c, _ in SCALARS) == 168, "all complex scalar components")

    pi_low, pi_high = pi_bounds()
    scale = 10**20
    root = isqrt(5*scale**2)
    sqrt_low, sqrt_high = F(root, scale), F(root+1, scale)
    k_low = F(3, 2)/(sqrt_high*pi_high**6)
    k_high = F(3, 2)/(sqrt_low*pi_low**6)

    # Recompute the near/far curvature modulus from 0b7f81b9.
    cutoff = 10**6
    near = (6*OUTER**2*w4*8*(20*(1+log_million_upper())+10*zeta_three_upper())
            / (sqrt_low*pi_low**4))
    tail = k_high*w2*32*(F(10, cutoff**2)+F(5, 2*cutoff**4))
    variation = near + tail
    require(variation < F("2.46e-8"), "uniform curvature variation")

    # Massive-to-massless integral ratio on a finite shell is >= 1-beta^2*pi^2*q_*/3.
    beta = F(10**9, M)
    require(beta == F("5e-8"), "physical mass ratio")
    require(-F("1.874e-9") < WITNESS[0] < WITNESS[1] < 0, "witness angle")
    for ordinal, lo, hi in CANDIDATES:
        require(-OUTER < lo < hi < -INNER or INNER < lo < hi < OUTER,
                f"band membership of {ordinal}")

    for cutoff, expected, qmax, attenuation, lower, upper in (
        (6, 9030, "43.2", "1e-12", "3.63", "34.75"),
        (12, 122460, "172.8", "2e-12", "4.2566196", "33.888472"),
    ):
        finite, total_upper, max_q, count = winding_bounds(cutoff)
        require(count == expected and max_q == F(qmax), "finite enumeration")
        loss = beta**2*pi_high**2*max_q/3
        require(loss < F(attenuation), "finite-shell mass attenuation")
        positive_bracket = (light + heavy*(1-loss))*finite - fermion*total_upper
        require(positive_bracket > 0, "positive zero-angle curvature bracket")
        lo = k_low*positive_bracket - variation
        hi = k_high*w2*total_upper
        require(lo > F(lower) and hi < F(upper), "uniform curvature constants")
        if cutoff == 6:
            require(F("21.36958882") < finite < F("21.36958883"), "J=6 finite moment")
            require(total_upper < F("22.48841599"), "J=6 full moment upper")
            ratio = F(lower)/F(upper)*(INNER/F("1.874e-9"))**2
            require(ratio > 258, "requested conservative ratio")
            print("J=6: 9030 representatives, 3.63 < F''(d) < 34.75; ratio > 258")
        else:
            require(F("21.65824063") < finite < F("21.65824064"), "J=12 finite moment")
            require(total_upper < F("21.93650067"), "J=12 full moment upper")
            print("J=12: 122460 representatives, 4.2566196 < F''(d) < 33.888472")

            # Integrate twice from F(0)=F'(0)=0, using the tighter witness box.
            witness_upper = F(upper)*WITNESS[0]**2/2
            for name, angle, ratio_floor, gap_floor in (
                ("all certified bands", INNER, "311.72", "2.95634e51"),
                ("1665780304", min(abs(x) for x in CANDIDATES[0][1:]),
                 "312.09", "2.95981e51"),
                ("2852211511", min(abs(x) for x in CANDIDATES[1][1:]),
                 "312.33", "2.96208e51"),
            ):
                candidate_lower = F(lower)*angle**2/2
                ratio = candidate_lower/witness_upper
                gap = (candidate_lower-witness_upper)*M**4
                require(ratio > F(ratio_floor), f"{name} excitation ratio")
                require(gap > F(gap_floor), f"{name} zero-angle baseline gap")
                print(f"{name}: ratio > {ratio_floor}, gap > {gap_floor} GeV^4")
    print("All strict comparisons use exact rational arithmetic.")


if __name__ == "__main__":
    main()
