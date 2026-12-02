#!/usr/bin/env python3
"""Exact C5 orbit cancellation, Dirac budgets and the two-arm angle envelope."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BUDGET = run_path(str(HERE / "ch39-three-branch-dirac-integer-budget.py"))
CONSTANTS = run_path(str(HERE / "ch39-two-fixed-mass-cross-background-angle-cost.py"))
require = BUDGET["require"]
tail = BUDGET["tail"]
ANGLE = BUDGET["ANGLE"]
BETA = BUDGET["BETA"]
DIAMETER = 14
# Strict lower phase penalties in units of 10^-16, certified at f51a78fb by
# ch39-two-fixed-mass-prime-clock-cross-action.py.
PHASE_AND_GAP_FLOORS = {
    11261467729: ("4.55", "6.4389"),
    17407131733: ("9.86", "11.7435"),
    8533062591: ("15.83", "16.1309"),
    9246927185: ("42.69", "42.9904"),
    1665780304: ("539.54", "603.5589"),
    2852211511: ("496.89", "561.0114"),
}


def check_rotation():
    columns = ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (-1, -1, -1, -1))
    pairs = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
    polarization = (0, 1, -1, 0, 1, 0)

    def alternating_form(x, y):
        return sum(c * (x[i]*y[j] - x[j]*y[i]) for (i, j), c in zip(pairs, polarization))

    for i, x in enumerate(columns):
        for j, y in enumerate(columns):
            require(5*sum(a*b for a, b in zip(x, y)) - sum(x)*sum(y) == 5*(i == j)-1,
                    "rotation preserves the five-step Gram matrix")
    require(tuple(alternating_form(columns[i], columns[j]) for i, j in pairs) == polarization,
            "rotation preserves the five-star polarization")


def orbit_shells():
    """Aggregate five-point rotation orbits at fixed (diameter, 5*q_*)."""
    counts = Counter()
    direct = Counter()
    orbit_unsigned = Counter()
    orbit_signed = Counter()
    for coordinates in product(range(-DIAMETER, DIAMETER + 1), repeat=4):
        w = (*coordinates, 0)
        j = max(w) - min(w)
        if not 0 < j <= DIAMETER:
            continue
        length = 5 * sum(x*x for x in w) - sum(w)**2
        require(2 * length >= 5 * j*j and 4 * length <= 25 * j*j,
                "metric diameter bounds")
        key = j, length
        counts[key] += 1
        direct[key] += (w[2] - w[3])**2
        # Rotate then subtract the last coordinate (the lattice quotient).
        representatives = []
        for shift in range(5):
            rotated = w[shift:] + w[:shift]
            representatives.append(tuple(x - rotated[-1] for x in rotated))
        require(len(set(representatives)) == 5, "nonzero orbit has period five")
        if w != min(representatives):
            continue
        differences = [v[2] - v[3] for v in representatives]
        orbit_unsigned[key] += sum(d*d for d in differences)
        orbit_signed[key] += abs(sum((-1 if d % 2 else 1) * d*d for d in differences))

    for j in range(1, DIAMETER + 1):
        require(sum(n for (diameter, _), n in counts.items() if diameter == j)
                == 20*j**3 + 10*j, f"diameter-{j} count")
    require(sum(counts.values()) == 221550, "total representative count")
    require(all(n % 5 == 0 for n in counts.values()), "whole orbits in every shell")
    for key, count in counts.items():
        require(10 * direct[key] == key[1] * count, "ten-pair permutation identity")
        require(orbit_unsigned[key] == direct[key], "direct vs orbit second moment")
        require(0 <= orbit_signed[key] <= direct[key], "nonnegative shell deficit")
    s = sum(F(625*n, length**4) for (_, length), n in orbit_unsigned.items())
    signed = sum(F(625*n, length**4) for (_, length), n in orbit_signed.items())
    require(s == sum(F(125*n, 2*length**3) for (_, length), n in counts.items()),
            "independent unweighted Epstein sum")
    require(F("21.685992048147") < s < F("21.685992048148"), "S14 enclosure")
    require(F("18.713479740496") < signed < F("18.713479740497"), "signed enclosure")
    return s, signed, counts, orbit_unsigned, orbit_signed


def constants():
    pi_l, pi_u = CONSTANTS["pi_bounds"]()
    scale = 10**20
    low = isqrt(5*scale**2)
    root_l, root_u = F(low, scale), F(low+1, scale)
    k_l = F(3, 2)/(root_u*pi_u**6)
    k_u = F(3, 2)/(root_l*pi_l**6)
    return pi_l, pi_u, k_l, k_u


def angular_loss(radius, w2, w4, pi_u):
    """Absolute Hessian variation in k units, before division by S."""
    cutoff = 10**6
    log_upper = CONSTANTS["log_million_upper"]()
    zeta_upper = CONSTANTS["zeta_three_upper"]()
    return (8*(2*pi_u)**2*radius**2*w4*(20*(1+log_upper)+10*zeta_upper)
            + 2*w2*tail(cutoff))


def enclosure(x, digits=12):
    scale = 10**digits
    low = x.numerator * scale // x.denominator
    return f"[{low}, {low + 1}] * 10^-{digits}"


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--exact", action="store_true", help="print every integer shell sum and exact rational totals")
    args = parser.parse_args()
    check_rotation()
    s, signed, counts, unsigned, signed_shells = orbit_shells()
    remainder = tail(DIAMETER)
    s_upper, signed_upper = s+remainder, signed+remainder
    ratio = signed_upper/s_upper
    require(F("0.864208910236") < ratio < F("0.864208910237") < F("0.86422"),
            "full orbit bound")
    print("221550 nonzero winding classes, 44310 five-point orbits")
    print(f"S14 {enclosure(s)}; signed sum {enclosure(signed)}")
    print(f"tail < {remainder}; finite deficit {enclosure(s-signed)}")
    print("R/S < 0.864208910237 < 0.86422")
    if args.exact:
        print("diameter,5*q_*,count,unsigned_numerator,signed_numerator")
        for key in sorted(counts):
            print(*key, counts[key], unsigned[key], signed_shells[key], sep=",")
        print(f"S14 = {s}")
        print(f"R14 = {signed}")
        print(f"T14 = {remainder}")
        print(f"(R14+T14)/(S14+T14) = {ratio}")

    light = sum(d*l*q*q for q, d, l, _ in BUDGET["FIELDS"])
    heavy = sum(d*h*q*q for q, d, _, h in BUDGET["FIELDS"])
    fermion = 8*sum(d*q*q for q, d, _, _ in BUDGET["FIELDS"])
    w2 = sum((8+l+h)*d*q*q for q, d, l, h in BUDGET["FIELDS"])
    w4 = sum((8+l+h)*d*q**4 for q, d, l, h in BUDGET["FIELDS"])
    require((light, heavy, fermion, w2, w4) == (60, 1194, 960, 2214, 40518),
            "original field moments")
    require(sum((l+h)*d for _, d, l, h in BUDGET["FIELDS"]) == 168,
            "original scalar components")
    pi_l, pi_u, k_l, k_u = constants()
    j = 1000
    attenuation = BETA**2*pi_u**2*F(5, 4)*j*j/3
    mass_loss = heavy*(tail(j)/s + attenuation)
    require(mass_loss < F("0.002287"), "4dc12c81 heavy mass loss")
    print(f"mass loss/(k*S): upper estimate {enclosure(mass_loss)}")

    for budget, same_spin, margin_floor, curvature_floor, necessary in (
        (53, False, "0.35", "0.0053", (54, 54, 60)),
        (61, True, "2.62", "0.0396", (62, 66, 90)),
    ):
        w2_aug = w2 + 8*budget
        # Every q is integral, so each q^2 is at most floor(sqrt(B))^2.
        w4_aug = w4 + 8*budget*isqrt(budget)**2
        variation = angular_loss(ANGLE, w2_aug, w4_aug, pi_u)/s
        require(variation < F("3e-6"), "near/far curvature variation")
        bound = light + heavy - fermion*ratio - 8*budget*(ratio if same_spin else 1)
        margin = bound - mass_loss - variation
        require(margin > F(margin_floor), "strict normalized curvature")
        require(k_l*s*margin > F(curvature_floor), "strict physical-angle curvature")
        residues = tuple(step*(budget//step+1) for step in (1,6,30))
        require(residues == necessary, "necessary integer representation budgets")
        print(f"B <= {budget}: W2 <= {w2_aug}, W4 <= {w4_aug}; "
              f"variation/(k*S) upper estimate {enclosure(variation)}; margin > {margin_floor}; "
              f"F'' > {curvature_floor}")
        print(f"Necessary budget (integer, SM quotient, full SU5): {residues}; "
              f"one complete activated Dirac level per tower: {tuple(F(n,45) for n in residues)}")

    BUDGET["check_angle_boxes"]()

    # Original five towers only. Preserve the absolute deficit rather than
    # applying the quotient bound separately to the two charge moments.
    mass_absolute = heavy*(tail(j) + attenuation*s_upper)
    zero_lower = (light+heavy-fermion)*s + fermion*(s-signed) - mass_absolute
    zero_upper = (light+heavy)*s_upper + fermion*signed_upper
    inner_variation = angular_loss(ANGLE, w2, w4, pi_u)
    wide = F("4e-5")
    wide_variation = angular_loss(wide, w2, w4, pi_u)
    c_lower, c_upper = F("6.4398"), F("31.8261")
    require(k_l*(zero_lower-inner_variation) > c_lower
            and k_u*(zero_upper+inner_variation) < c_upper,
            "refined inner curvature")
    require(k_l*(zero_lower-wide_variation) > F("6.4352"), "refined wide curvature")

    # The previously published two-path action has lambda=beta. Minimize
    # exactly over its independent unit prime phase to obtain the sine envelope.
    force_l, force_u = 2*pi_l*BETA, 2*pi_u*BETA
    require(F("0.0081858")*wide > force_u, "strict exterior envelope")
    require(c_lower*ANGLE > force_u, "positive inner endpoint derivative")
    low, high = F("9.87e-9"), F("48.79e-9")
    require(low < force_l*(1-(pi_u*ANGLE)**2/2)/c_upper
            and force_u/c_lower < high, "refined minimizing radius")
    trial = force_l/c_upper
    require(0 < trial < ANGLE, "common trial inside the curvature window")
    floor = -force_u**2/(2*c_lower)
    cap = c_upper*trial**2/2 - 2*BETA*(pi_l*trial-(pi_u*trial)**3/6)
    require(F("-7.664e-15") < floor and cap < F("-1.5505e-15"),
            "refined energy envelope")
    for negative, positive in BUDGET["SIGNED_ANGLE_BOXES"]:
        for n, left, right in (negative, positive):
            left, right = F(left)/10**9, F(right)/10**9
            a, b = sorted((abs(left), abs(right)))
            if b < low:
                distance = low-b
            else:
                distance = a-high
            require(distance > 0, f"all six angle boxes exclude the minimum: {n}")
            angle_gap = c_lower*distance**2/2
            phase_floor, combined_floor = map(F, PHASE_AND_GAP_FLOORS[n])
            combined_gap = angle_gap + phase_floor/10**16
            require(combined_gap > combined_floor/10**16
                    and combined_gap > F("6.43e-16")
                    and combined_gap*(2*10**16)**4 > F("1.0288e50"),
                    f"combined angle and phase gap at {n}")
            print(f"n={n}: 10^9*|d| in ({a*10**9}, {b*10**9}); "
                  f"angle-only gap lower estimate {enclosure(angle_gap*10**16, 6)}; "
                  f"combined gap lower estimate {enclosure(combined_gap*10**16, 6)} "
                  "in units of 10^-16")
    print("Original towers: F'' in (6.4398,31.8261) on |d| <= 93.49e-9; F'' > 6.4352 on |d| <= 4e-5.")
    print("Two equal opposite arms, lambda=5e-8: minimizing |d| in (9.87e-9,48.79e-9); "
          "normalized minimum energy in (-7.664e-15,-1.5505e-15).")
    print("All six angle and phase gaps > 6.43e-16, or > 1.0288e50 GeV^4.")


if __name__ == "__main__":
    main()
