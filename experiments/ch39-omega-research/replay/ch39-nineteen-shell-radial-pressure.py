#!/usr/bin/env python3
"""Certify the radial pressure of the normalized nineteen-state phase trace."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCES = (
    ("ch39-nineteen-lattice-shells.py",
     "0e86125c3515d7faddb093857bd0dde465ef10fe619dd322b8da97fb3cce3b93"),
    ("ch39-periodic-scalars-nonzero-winding-radial.py",
     "a04ba00b4aa803eb4dfcd4a8ba8ee5c5dd6d2d1f8e7e6332e038a7f8cafe1eb7"),
    ("ch39-six-zero-two-arm-stationarity.py",
     "ba9dd7eb60f2e4f89958a98249768e7ebe3a7b3c048edc006684ba57478af843"),
)
MASS_RATIO = Fraction(10**9, 2 * 10**16)
RADIUS = Fraction(1, 1000)
LEGACY = {4: Fraction("0.0820733"), 12: Fraction("0.2462197")}
TIERS = {4: Fraction("0.1271173"), 12: Fraction("0.3813521")}
FIELDS = (
    (1, 6, 10, 2), (-4, 3, 9, 1), (2, 3, 9, 0),
    (-3, 2, 15, 0), (6, 1, 9, 0),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def as_ball(value):
    return arb(value.numerator) / value.denominator


def load_source(name, digest):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == digest, f"source changed: {name}")
    return run_path(str(path))


def certify_shell(shell):
    points = set(shell(867))
    require(len(points) == 19, "nineteen shell points")
    shift = {point: (point[1], point[2], point[0]) for point in points}
    require(set(shift.values()) == points, "cyclic coordinate permutation")
    unseen = points.copy()
    cycles = Counter()
    while unseen:
        start = min(unseen)
        orbit = {start, shift[start], shift[shift[start]]}
        require(shift[shift[shift[start]]] == start, "permutation has order dividing three")
        unseen.difference_update(orbit)
        cycles[len(orbit)] += 1
    require(cycles == {1: 1, 3: 6}, "cycle type 1^1 3^6")
    multiplicities = (cycles[1] + cycles[3], cycles[3], cycles[3])
    require(multiplicities == (7, 6, 6), "cube-root eigenvalue multiplicities")

    # Tr P^j / 19 is 1/19 except at j divisible by three, when it is one.
    # Apply the cubic lower Taylor polynomial for exp(s X) and |cos| <= 1.
    mean_lower = -Fraction(1, 19)
    second_lower = (1 + mean_lower) / 2
    third_lower = (3 * mean_lower - 1) / 4
    s = Fraction(1, 4)
    gap = s * mean_lower + s**2 * second_lower / 2 + s**3 * third_lower / 6
    require(gap == Fraction(13, 14592) > 0, "all-phase log Z positivity threshold")
    print("Shell: 1 fixed point, 6 three-cycles, eigenvalue counts (7, 6, 6)")
    print(f"All phases: Z(1/4) >= 1 + {gap}, so Delta D_p < 0 for s >= 1/4")


def certify_tier_pressure(radial, pi):
    counts = radial["winding_counts"](8)
    epstein4_lower, _ = radial["power_sum"](counts, 8, 4)
    _, epstein3_upper = radial["power_sum"](counts, 8, 3)
    j = Fraction("0.00066242624")
    l = Fraction("0.002577143")
    angle = Fraction("17.117384")
    j_lower = 6 * epstein4_lower / (16 * arb(5).sqrt() * pi**8)
    l_upper = 2 * epstein3_upper / (16 * arb(5).sqrt() * pi**6)
    require(j_lower > as_ball(j) and l_upper < as_ball(l), "winding integral bounds")

    heavy = sum(dim * massive for _, dim, massive, _ in FIELDS)
    light = sum(dim * massless for _, dim, _, massless in FIELDS)
    fermion = 8 * sum(dim for _, dim, _, _ in FIELDS)
    charge_moment = sum(q**2 * dim * (8 + massive + massless)
                        for q, dim, massive, massless in FIELDS)
    require((heavy, light, fermion, charge_moment) == (153, 15, 120, 2214), "field moments")
    require(3 * charge_moment * l < angle, "short-line angle loss coefficient")
    for p, cap in TIERS.items():
        upper = (-p * (heavy + light - fermion) * j
                 + (p - 2) * l * heavy * MASS_RATIO**2
                 + p * angle * RADIUS**2)
        require(upper < -cap < -LEGACY[p], f"fixed two-tier unperturbed D_{p}")
    print("Fixed two-tier winding bounds: D4 < -0.1271173, D12 < -0.3813521")


def integer_cutoff(value):
    lower = value.lower().floor().unique_fmpz()
    upper = value.upper().floor().unique_fmpz()
    require(lower is not None and upper is not None and lower == upper,
            "integer cutoff must be uniquely isolated")
    return int(lower) + 1


def report(label, h, ratio):
    require(h > 0, f"{label}: nonzero angle amplitude")
    print(f"{label}: s(T=1) = {(h / ratio).str(12)}")
    for p, base in LEGACY.items():
        pressure_cap = (p - 1) * ratio * h / 19
        old_count = integer_cutoff(as_ball(base) / pressure_cap)
        tier_count = integer_cutoff(as_ball(TIERS[p]) / pressure_cap)
        old_margin = as_ball(base) - pressure_cap
        tier_margin = as_ball(TIERS[p]) - pressure_cap
        require(tier_margin > old_margin > 0, f"{label}: D_{p} strict pressure margin")
        require(old_margin > arb("0.08207329995" if p == 4 else "0.24621969981"),
                f"{label}: conservative pressure margin")
        print(f"  p={p}: cap {pressure_cap.str(13)}, conservative/two-tier margins "
              f"{old_margin.str(18)}, {tier_margin.str(18)}, "
              f"copies >= {old_count}, {tier_count}")


def main():
    ctx.prec, ctx.threads = 256, 1
    shell, radial, zeros = (load_source(*record) for record in SOURCES)
    pi = arb.pi()
    ratio = as_ball(MASS_RATIO)
    certify_shell(shell["shell"])
    certify_tier_pressure(radial, pi)
    report("band maximum", 2 * (pi * as_ball(RADIUS)).sin(), ratio)

    theta244, theta724, theta804 = ((1 - arb(index) / 1734).acos()
                                   for index in (244, 724, 804))
    first = (theta724 - theta244) / (2 * pi)
    difference = (theta804 - theta724) / (2 * pi)
    log_pi = pi.log()
    for ordinal, lift, endpoints, bits in zeros["WITNESSES"]:
        height = zeros["isolate"](ordinal, endpoints, bits, log_pi)
        clock = 2 * height * first
        wall = (clock + arb(1) / 2).floor().unique_fmpz()
        require(wall is not None and abs(clock - int(wall)) > arb("0.01"),
                f"{ordinal}: stable first clock")
        d = lift - height * difference
        require(0 < abs(d) < as_ball(RADIUS), f"{ordinal}: nearest lift within radial band")
        h = 2 * (pi * abs(d)).sin()
        require(h / ratio > arb("0.2778") > arb(1) / 4, f"{ordinal}: all-phase T=1 sign")
        print(f"  d = {d.str(16)}")
        report(f"ordinal {ordinal}", h, ratio)


if __name__ == "__main__":
    main()
