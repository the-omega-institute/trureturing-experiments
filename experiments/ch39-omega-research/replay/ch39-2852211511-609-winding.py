#!/usr/bin/env python3
"""Certify the positive-winding 609 force screen at the named outer zero."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
INPUTS = {
    "ch39-2852211511-two-prime-ckm.py":
        "a5938b4877c1ad27dc3835041f40b2e09d30c89e69c10a34a1fd5b696266fa6e",
    "ch39-2852211511-two-prime-ckm.json":
        "c360bbcde7fca981b7ee9443609e08589474de3b2e832590157221f243f76dd8",
    "ch39-actual-phase-609-stiffness.py":
        "c4ea974dbfbfc53841dc651d171c8327aa0b91fcc60e68343edcb4f29d1f1669",
    "ch39-c5-winding-toeplitz.md":
        "9f83cbffa44262f3561619838504d4208f9b8b583200ca14d670381e8dd8b7d4",
    "ch39-c5-serre-curvature.md":
        "d65d98a2c167e787f185eb3d37145f0565f854e6d8bfd073fe127a1182e10448",
    "ch39-serre-integer-wall-haar-curvature.md":
        "dce3b4ef47e9f6dd087ccfa66d19624c83ebd1678ae0019ab87d4f6dd0f3a5e0",
}
MARKS, SENDERS, RECEIVERS = 609, 21, 29
N = MARKS * SENDERS
TICKS = 10**18


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def checked(name):
    path = HERE / name
    data = path.read_bytes()
    require(sha256(data).hexdigest() == INPUTS[name], f"source digest: {name}")
    if path.suffix == ".py":
        return run_path(str(path))
    if path.suffix == ".json":
        return json.loads(data)
    return data.decode()


def ticks(value):
    scaled = value * TICKS
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def floor(value):
    return int(value.floor().unique_fmpz())


def occupation_screen(p, z2, z3, d, moments, *, equal):
    pi = arb.pi()
    epsilon = arb(1) / 20_000_000
    smooth_low, smooth_high = arb("7.18118"), arb("31.63857")
    drift = arb("2.46e-8")
    wall = (arb("18.2125926048") - drift).union(arb("18.2125926051") + drift)
    b = p * z2 + (1 - p) * z3
    omega = acb(-arb(1) / 2, arb(3).sqrt() / 2)
    vertices = [b, omega * b, omega.conjugate() * b]
    c = [-z.imag for z in vertices]
    v = [-z.real for z in vertices]
    radius = abs(b)
    step = 2 * pi * d
    force_unit = 2 * pi * epsilon
    entropy = arb(RECEIVERS) / SENDERS * (arb(19) / 6).log()
    small_limit = arb("0.01")
    high_limit = pi if equal else arb("2.3")
    growth_start = 24 if equal else 11
    physical_limit = floor(arb(1) / (2 * d))
    small_end = floor(small_limit / step)
    high_end = physical_limit if equal else floor(high_limit / step)
    center = -vertices[1].arg()
    peak_floor = floor(center / step)
    first_peak = peak_floor - 20
    require(growth_start < small_end < first_peak < peak_floor < high_end <= physical_limit
            and small_limit < center < high_limit and high_limit - center < pi,
            "ordered ranges and a single reference peak")
    require(0 < d < arb("93.49e-9") and smooth_low > 0 and wall > 0,
            "strictly increasing matter energy in folded interval")

    def h(j, angle):
        return c[j] * angle.sin() + v[j] * (1 - angle.cos())

    def hprime(j, angle):
        return c[j] * angle.cos() + v[j] * angle.sin()

    angles = arb(0).union(small_limit)
    require(v[1] > 0 and radius < 1, "bounded source and positive dominant real coefficient")
    for j in (0, 2):
        dc, dv = c[1] - c[j], v[1] - v[j]
        require(dc + dv * (angles / 2).tan() > 0
                and dc + dv * angles.tan() > 0, "small angle support and derivative order")
        if equal:
            require(dc > arb("0.080") and dv > arb("0.56"),
                    "equal-weight conditional shell gap")
        else:
            interval = (small_limit / 2).union(high_limit / 2)
            require(dc + dv * interval.tan() > arb("0.6"),
                    "column-strength conditional shell gap")

    if equal:
        require(arb("0.080") * small_limit.sin() > arb("0.00079"),
                "gap for angles up to pi/2")
        # On [pi/2,pi], sin is nonnegative and 1-cos is at least one.
    else:
        require(high_limit < pi - small_limit
                and arb("0.6") * small_limit.sin() > arb("0.00079"),
                "gap for positive angles up to the column-strength cutoff")

    # The all-favored-shell event is independent of routing. The entropy
    # identity gives E[h_1-h(Y)] <= epsilon * entropy under the tilt.
    small_uniform = (force_unit * growth_start / d
                     * (c[1] * small_limit.cos() - 2 * (small_limit / 2).tan())
                     - entropy * epsilon**2 / d**2)
    require(c[1] * small_limit.cos() - 2 * (small_limit / 2).tan() > 0
            and small_uniform > smooth_high, "all remaining small-angle forces above band")

    # At a receiver with j >= 1 marks a single shell has relative Boltzmann
    # factor exp(-j * gap / (epsilon * MARKS)) for an unfavored state.
    def defect_bound(gap):
        return arb(13) / 6 * (-gap / (epsilon * MARKS)).exp()

    high_stiffness_error = force_unit * high_end / d * 2 * defect_bound(arb("0.00079"))
    require(high_stiffness_error < arb("0.001"), "common upper bound on high-angle force error")
    force_error = arb(0, high_stiffness_error.abs_upper())

    def peak_stiffness(k):
        return force_unit * k / d * hprime(1, k * step)

    # k sin(center-step*k) is log-concave between these positive endpoints.
    require(peak_stiffness(small_end + 1) + force_error > smooth_high
            and peak_stiffness(first_peak - 1) + force_error > smooth_high,
            "high-angle force above the band up to the peak neighborhood")
    require(force_error < smooth_low, "after the peak the force lies below the band")

    # L is between max_j h_j/epsilon and max_j h_j/epsilon - entropy,
    # since the all-favored event gives the latter bound for every maximizer.
    if equal:
        require(-c[0] - c[1] + (v[0] - v[1]) * (angles / 2).tan() > arb("0.32"),
                "negative mirror support exceeds positive support")
        support_gap = arb("0.32") * step.sin() - epsilon * entropy
        require(support_gap > 0, "strict equal-weight mirror improvement for all small k")
        competitor = {"angle": "-d", "k_range": [1, small_end],
                      "energy_improvement_lower": ticks(epsilon * support_gap.lower())[0]}
    else:
        require(c[0] < 0 and v[0] > 0 and c[2] < 0 and v[2] < 0,
                "support bounds for 0 <= angle <= pi")
        support_gap = h(0, arb("-1.8")) - max(2 * v[0], radius + v[1]) - epsilon * entropy
        require(support_gap > 0, "fixed negative Gibbs competitor wins in column-strength case")
        competitor = {"angle": "-1.8/(2*pi*k)", "first_k": floor(arb("1.8") / step) + 1,
                      "last_k": physical_limit,
                      "energy_improvement_lower": ticks(epsilon * support_gap.lower())[0]}
        require(competitor["first_k"] <= first_peak and competitor["first_k"] <= high_end,
                "competitor covers both peak and late-angle ranges")

    def row(k, stiffness, curvature=None):
        smooth = "below" if stiffness < smooth_low else "above" if stiffness > smooth_high else "necessary_only"
        wall_slope = d * (wall - stiffness)
        wall_direction = "positive" if wall_slope > 0 else "negative" if wall_slope < 0 else "unresolved"
        result = {"k": k, "gibbs_force": ticks(d * stiffness), "required_stiffness": ticks(stiffness),
                  "smooth_force_screen": smooth, "flat_total_derivative": ticks(wall_slope),
                  "flat_total_derivative_sign": wall_direction}
        require(wall_direction != "unresolved", "strict flat-wall sign in each reported row")
        if curvature is not None:
            result["gibbs_curvature"] = ticks(curvature)
            result["total_curvature_if_stationary"] = ticks(stiffness - curvature + arb(0, (2 * drift).abs_upper()))
        return result

    small = []
    for k in range(1, growth_start):
        angle = k * step
        multiplier = force_unit * k / d
        if k <= 4:
            g = acb(0, 1) * b * acb(0, angle).exp()
            xi = b * acb(0, angle).expm1() / epsilon
            _, mean, imag, second = moments(xi, g, MARKS, SENDERS, RECEIVERS)
            curve = (2 * pi * k)**2 * (N * (second - mean**2) - epsilon * imag)
            small.append(row(k, multiplier * mean, curve))
        else:
            # h'_j = cot(angle) h_j + v_j tan(angle/2).
            best = hprime(1, angle)
            loss = epsilon * entropy * angle.cos() / angle.sin() + 2 * (angle / 2).tan()
            small.append(row(k, multiplier * ((best - loss).union(best))))

    peak = []
    for k in range(first_peak, peak_floor + 1):
        angle = k * step
        gap = min(h(1, angle) - h(j, angle) for j in (0, 2))
        defect = defect_bound(gap)
        require(gap > arb("0.00079"), "positive support gap in peak row")
        stiffness = peak_stiffness(k) + arb(0, (force_unit * k / d * 2 * defect).abs_upper())
        # E|Y-omega|^2 <= 4 E[unfavored mass], and the mean displacement
        # from omega has modulus at most twice that mass.
        imag = radius * (center - angle).cos() + arb(0, (2 * defect).abs_upper())
        variance = arb(0).union(4 * defect)
        curve = (2 * pi * k)**2 * (N * variance - epsilon * imag)
        peak.append(row(k, stiffness, curve))

    small_survivors = [r["k"] for r in small if r["smooth_force_screen"] == "necessary_only"]
    peak_survivors = [r["k"] for r in peak if r["smooth_force_screen"] == "necessary_only"]
    return {
        "occupation_prime_2": ticks(p), "support_reference_peak_k": ticks(center / step),
        "small_rows": small, "peak_rows": peak,
        "force_above_smooth_ranges": [[growth_start, small_end], [small_end + 1, first_peak - 1]],
        "force_below_smooth_range_after_peak": [peak_floor + 1, high_end],
        "global_competitor": competitor,
        "periodic_reduction_starts_at": physical_limit + 1,
        "small_smooth_stationarity_necessary_only": small_survivors,
        "peak_smooth_stationarity_necessary_only": peak_survivors,
        "global_survivors_of_necessary_tests": peak_survivors if equal else small_survivors,
    }


def certificate():
    ctx.prec, ctx.threads = 256, 1
    named = checked("ch39-2852211511-two-prime-ckm.py")
    witness = checked("ch39-2852211511-two-prime-ckm.json")
    moments = checked("ch39-actual-phase-609-stiffness.py")["enclosed_moments"]
    for name in INPUTS:
        if name.endswith(".md"):
            checked(name)
    d, _, zero = named["zero_clocks"]()
    require(json.loads(json.dumps(zero)) == witness["zero"]
            and witness["primes"] == [2, 3], "published actual zero and fixed column order")
    gamma = arb(tuple(zero["inner_dyadic_endpoints"][0])).union(
        arb(tuple(zero["inner_dyadic_endpoints"][1])))
    z2, z3 = (acb(0, gamma * arb(q).log()).exp() for q in (2, 3))
    fit = witness["minimum_integer_box_fit"]
    a2, b2 = (sum(x*x for x in fit[col]) for col in ("A", "B"))
    p = Fraction(a2, a2 + b2)
    return {
        "zero": zero, "prime_phases_real_imag": [[ticks(z.real), ticks(z.imag)] for z in (z2, z3)],
        "tick_denominator": TICKS, "sources_sha256": INPUTS,
        "column_squared_norms": [a2, b2], "column_occupation_prime_2": str(p),
        "equal": occupation_screen(arb(1) / 2, z2, z3, d, moments, equal=True),
        "column_squared_norm": occupation_screen(arb(p.numerator) / p.denominator, z2, z3, d, moments, equal=False),
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    result = json.dumps(certificate(), indent=2, sort_keys=True) + "\n"
    if args.compare:
        require(result == args.compare.read_text(), "published certificate differs")
    print(result, end="")


if __name__ == "__main__":
    main()
