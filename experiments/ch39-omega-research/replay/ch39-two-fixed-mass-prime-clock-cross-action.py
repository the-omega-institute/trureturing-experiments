#!/usr/bin/env python3
"""Certify the Wilson envelope and the fixed prime-phase gap at six zeta zeros."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
SOURCES = (
    ("ch39-two-fixed-mass-cross-background-angle-cost.py",
     "d7fc8ca7d4a6c8dfd6f9ca82c3c524832945ad916a36bebc36e8eccebb9fc8ed"),
    ("ch39-three-scale-reflected-zero-pairs.py",
     "9b2a8ed01d3855e841b8c79a0f9aa55bb5cef98a2ab6a3b333d6f5dc39171473"),
    ("ch39-two-fixed-mass-actual-zeros.py",
     "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6"),
)
GLOBAL_QUADRATIC = "0.0081858"  # 655776a7, for the whole short-line circle.
RADIUS = "4e-5"
INNER_RADIUS = "93.49e-9"
ANGLE_RANGE = ("9.27e-9", "73.82e-9")
CURVATURE = ("4.2566196", "33.888472")
# Per-ordinal outward bounds in units of 10^-16.
WITNESS_BOUNDS = {
    11261467729: ("-2.391", "-2.390", "4.55", "5.61", "874"),
    17407131733: ("2.883", "2.884", "9.86", "10.92", "879"),
    8533062591: ("-5.568", "-5.567", "15.83", "15.96", "777"),
    9246927185: ("21.280", "21.281", "42.69", "42.81", "804"),
    1665780304: ("246.186", "246.187", "539.54", "547.68", "1739"),
    2852211511: ("203.422", "203.423", "496.89", "505.06", "1697"),
}


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def checked_source(name, digest):
    source = HERE / name
    require(sha256(source.read_bytes()).hexdigest() == digest, f"source digest: {name}")
    return run_path(str(source))


def ball(rational):
    return arb(rational.numerator) / rational.denominator


def curvature_and_trial(shell, mass_kk, beta):
    fermions, scalars = shell["FERMIONS"], shell["SCALARS"]
    fermion_weight = 8 * sum(dim * q**2 for q, dim in fermions)
    light_weight = sum(dim * n * q**2 for q, dim, n, m in scalars if m == 0)
    heavy_weight = sum(dim * n * q**2 for q, dim, n, m in scalars if m > 0)
    w2 = fermion_weight + light_weight + heavy_weight
    w4 = 8 * sum(dim * q**4 for q, dim in fermions)
    w4 += sum(dim * n * q**4 for q, dim, n, _ in scalars)
    require((fermion_weight, light_weight, heavy_weight, w2, w4) == (960, 60, 1194, 2214, 40518),
            "charge moments from the five towers and seven scalar rows")

    finite, total_upper, q_max, count = shell["winding_bounds"](12)
    require(count == 122460 and q_max == Fraction("172.8"), "diameter-12 enumeration")
    require(Fraction("21.65824063") < finite < Fraction("21.65824064"), "finite moment")
    require(total_upper < Fraction("21.93650067"), "full moment upper bound")
    pi = arb.pi()
    root_five = arb(5).sqrt()
    k = 3 / (2 * root_five * pi**6)
    attenuation_loss = beta**2 * pi**2 * ball(q_max) / 3
    zero_lower = k * ((light_weight + heavy_weight * (1 - attenuation_loss)) * ball(finite)
                      - fermion_weight * ball(total_upper))
    global_upper = k * w2 * ball(total_upper)

    # Bound the Hessian increment by splitting before the fourth moment can diverge.
    cutoff = 10**6
    tail = k * w2 * ball(Fraction(320, cutoff**2) + Fraction(80, cutoff**4))
    near_coeff = (48 * w4 * (20 * (1 + arb(cutoff).log())
                            + 10 * ball(shell["zeta_three_upper"]()))
                  / (root_five * pi**4))
    radius, inner = arb(RADIUS), arb(INNER_RADIUS)
    wide_variation = near_coeff * radius**2 + tail
    narrow_variation = near_coeff * inner**2 + tail
    lower, upper = map(arb, CURVATURE)
    require(wide_variation < arb("0.00441") and zero_lower - wide_variation > arb("4.2522"),
            "strict positive Hessian on the wider interval")
    require(narrow_variation < arb("2.46e-8") and zero_lower - narrow_variation > lower
            and global_upper < upper, "sharp Hessian constants on the inner interval")
    print(f"F''(0) lower estimate {zero_lower.str(17)}; global |F''| upper {global_upper.str(17)}")
    print(f"curvature variation: wide {wide_variation.str(12)}, inner {narrow_variation.str(12)}")

    force = 2 * pi * beta
    require(arb(GLOBAL_QUADRATIC) * radius > force, "strict positive exterior envelope")
    require(lower * inner > force, "outward envelope derivative at the inner radius")
    low, high = map(arb, ANGLE_RANGE)
    require(low < force * (pi * inner).cos() / upper
            and force / lower < high, "all stationary angles in strict range")
    print(f"minimum radius / turns: ({ANGLE_RANGE[0]}, {ANGLE_RANGE[1]})")

    trial = force / upper
    floor = -force**2 / (2 * lower)
    cap = upper * trial**2 / 2 - 2 * beta * (pi * trial).sin()
    require(0 < trial < inner and arb("-1.16e-14") < floor
            and cap < arb("-1.45e-15"), "negative envelope minimum via common trial")
    require(arb("-1.856e51") < mass_kk**4 * floor
            and mass_kk**4 * cap < arb("-2.32e50"), "dimensionful minimum bounds")
    print(f"normalized minimum lies between {floor.str(12)} and {cap.str(12)}")
    return pi, lower, upper


def isolated_clocks(pairs, outer, pi):
    denominator = pairs["DYADIC_DENOMINATOR"]
    inner_data = (
        (n, k, tuple(arb(i) / denominator for i in height), angles, pairs["ETA"], 30)
        for _, _, n, k, height, angles, _ in pairs["WITNESSES"]
    )
    outer_data = (
        (n, k, tuple(map(arb, height)), angles, stability, 86)
        for n, k, height, _, angles, stability in outer["ZEROS"]
    )
    theta244, theta724, theta804 = ((1 - arb(s) / 1734).acos() for s in (244, 724, 804))
    first = (theta724 - theta244) / (2 * pi)
    second = (theta804 - theta724) / (2 * pi)
    for n, k, (left, right), bounds, stability, refinements in (*inner_data, *outer_data):
        require(left.is_exact() and right.is_exact(), f"exact endpoints at {n}")
        counts = left.zeta_nzeros(), right.zeta_nzeros()
        require(all(count.is_exact() for count in counts) and counts == (n - 1, n),
                f"full-strip endpoint counts at {n}")
        sign_left, sign_right = outer["hardy_sign"](left), outer["hardy_sign"](right)
        require(sign_left == -sign_right, f"opposite Hardy signs at {n}")
        for _ in range(refinements):
            mid = (left + right) / 2
            require(mid.is_exact(), f"dyadic midpoint at {n}")
            if outer["hardy_sign"](mid) == sign_left:
                left = mid
            else:
                right = mid
        height = left.union(right)
        lift = (first * height).floor().unique_fmpz()
        require(lift is not None, f"integer first-clock lift at {n}")
        u = first * height - int(lift)
        d = k - second * height
        d_left, d_right = map(arb, bounds)
        require(d_left < d < d_right and abs(d) < arb(INNER_RADIUS), f"centered angle at {n}")
        require(all(abs(u - wall) > arb(stability) for wall in (0, arb(1) / 2, 1)),
                f"stable first clock at {n}")
        z = acb(0, height * arb(2).log()).exp()
        print(f"{n}: N=({n-1},{n}), Hardy signs=({sign_left},{sign_right}), k={k}")
        print(f"  u={u.str(21)}, d={d.str(14)}, Re(z)={z.real.str(14)}, Im(z)={z.imag.str(14)}")
        yield n, d, z


def gap_bounds(n, d, z, pi, beta, lower, upper, mass_kk):
    low, high = map(arb, ANGLE_RANGE)
    # The separating distance is positive on one side of the bracket. The far
    # endpoint gives the upper distance for the same signed minimizing point.
    if abs(d) < low:
        distance_low, distance_high = low - abs(d), high - abs(d)
    else:
        distance_low, distance_high = abs(d) - high, abs(d) - low
    require(distance_low > 0, f"angle excludes the continuous bracket at {n}")
    sine = (pi * d).sin()
    signed_interaction = 2 * beta * sine * (z * acb(0, pi * d).exp()).imag
    phase_gap = signed_interaction + 2 * beta * abs(sine)
    require(phase_gap > 0, f"strict signed phase penalty at {n}")
    gap_lower = lower * distance_low**2 / 2 + phase_gap
    gap_upper = (upper + 2 * beta * pi**2) * distance_high**2 / 2 + phase_gap
    signed_low, signed_high, phase_low, gap_floor, gap_cap = WITNESS_BOUNDS[n]
    unit = arb("1e-16")
    require(arb(signed_low) * unit < signed_interaction < arb(signed_high) * unit,
            f"outward signed interaction at {n}")
    require(phase_gap > arb(phase_low) * unit, f"outward phase penalty at {n}")
    require(gap_lower > arb(gap_floor) * unit and gap_upper < arb(gap_cap) * unit,
            f"outward fixed-first-clock gap at {n}")
    require(gap_lower > arb("5.61e-16") and mass_kk**4 * gap_lower > arb("8.97e49"),
            f"uniform lower gap in both energy units at {n}")
    print(f"  signed interaction in ({signed_low}, {signed_high}); phase penalty > {phase_low}; "
          f"fixed-first-clock gap in ({gap_floor}, {gap_cap}); all in units of 1e-16", flush=True)
    return n


def main():
    ctx.prec, ctx.threads = 192, 1
    shell, pairs, outer = (checked_source(*source) for source in SOURCES)
    mass_kk = shell["M"]  # GeV
    heavy_masses = {m for _, _, _, m in shell["SCALARS"] if m}
    require(heavy_masses == {10**9} and mass_kk == outer["KK"] == 2 * 10**16, "fixed masses in GeV")
    mass_ratio = Fraction(10**9, mass_kk)
    require(mass_ratio == Fraction("5e-8"), "lambda and beta from the common mass ratio")
    beta = ball(mass_ratio)
    pi, lower, upper = curvature_and_trial(shell, mass_kk, beta)
    require(mass_kk**4 * mass_ratio == 8 * 10**57, "interaction coefficient in GeV^4")
    ordinals = [gap_bounds(n, d, z, pi, beta, lower, upper, mass_kk)
                for n, d, z in isolated_clocks(pairs, outer, pi)]
    require(len(ordinals) == 6 and set(ordinals) == WITNESS_BOUNDS.keys(), "six public witnesses")
    print("All six: fixed-first-clock gap > 5.61e-16, or > 8.97e49 GeV^4.")


if __name__ == "__main__":
    main()
