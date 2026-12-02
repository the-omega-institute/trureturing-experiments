#!/usr/bin/env python3
"""Certify actual-zero trial energies for the fixed-wall 609 routing model."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
import json
import sys
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_poly, ctx

HERE = Path(__file__).resolve().parent
SOURCES = (
    ("ch39-finite-routed-wilson-trace.py",
     "172df6849f70abccbaf823113bfd0e31db5d6df22e68b6914c7eeaf5e3f218d9"),
    ("ch39-two-clocks-prime-phases.py",
     "b9dc323da87b5e42e637e058197c735c73375d09d027bfd5f2a638010a5380ab"),
)
HEIGHT_CAP = 10**10
COUNT = 32_130_158_315
MARKS = 609
SOURCES_COUNT, RECEIVERS = 21, 29
LAMBDA = Fraction("5e-8")
E_TICKS = 10**26
PHASE_TICKS = 10**16
D_TICKS = 10**24
CIRCLE_CERTIFICATE = "ch39-609-prefix-circle-gap.json"
CIRCLE_SHA256 = "b939479f78cb6afd153bdb0b8e12a68ebfb766515000cc3301726c98bdfdbe69"
GAP_FLOOR = "1.1257436e-21"


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def real(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def integer(value):
    result = value.unique_fmpz()
    require(result is not None, f"unique integer: {value}")
    return int(result)


def outward(value, scale):
    return [integer((value * scale).lower().floor()), integer((value * scale).upper().ceil())]


def load_source(name, digest):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == digest, f"source digest: {name}")
    return run_path(str(path))


def log_trace(marks, x, w):
    """Compute log Z/N using the same positive load polynomial for every w."""
    n = SOURCES_COUNT * marks
    omega = acb(-arb(1) / 2, arb(3).sqrt() / 2)
    factors = tuple((x * (rotation * w).real / marks).exp()
                  for rotation in (acb(1), omega, omega.conjugate()))
    q = arb(n) / RECEIVERS
    powers = [arb(1)] * 3
    poisson = arb(1)
    coefficients = []
    for j in range(n + 1):
        p, a, b = powers
        coefficients.append(poisson * ((7 * p + 6 * a + 6 * b) / 19)**marks)
        powers = [value * factor for value, factor in zip(powers, factors, strict=True)]
        poisson *= q / (j + 1)

    power, base = arb_poly([1]), arb_poly(coefficients)
    exponent = RECEIVERS
    while exponent:
        if exponent % 2:
            power = (power * base).truncate(n + 1)
        exponent //= 2
        if exponent:
            base = (base * base).truncate(n + 1)
    coefficient = power[n]
    require(coefficient > 0, f"positive routed coefficient at x={x.str(10)}")
    return (coefficient.log() + arb(n + 1).lgamma() - n * arb(n).log()) / n


def refined_zeros(phase):
    outer, inner = (phase["load_source"](*entry) for entry in phase["SOURCES"])
    hardy_sign = outer["hardy_sign"]
    items = [
        (branch, n, k, tuple(arb(v) / inner["DYADIC_DENOMINATOR"] for v in endpoints))
        for branch, _, n, k, endpoints, _, _ in inner["WITNESSES"]
    ]
    items.extend(("outer", n, k, tuple(map(arb, endpoints)))
                 for n, k, endpoints, *_ in outer["ZEROS"])
    early = load_source("ch39-hundred-million-full-matter-angle-minimum.py",
                        "90870126c95e0038810d4e9bafa233ca6c7771a64fe333efc62815c52184efe8")
    bridge = load_source("ch39-two-fixed-mass-all-prefix-minimum.py",
                          "15e69deb71739fae670ad14da77f083ef3b5fa6bc5bdfcb4744e47e1b60ed460")
    items.extend(("early", n, k, (arb(left) / 2**72, arb(left + 3) / 2**72))
                 for n, k, left in early["PREFIX_CUTS"][:2])
    k, left, right, _, n = bridge["EXPECTED_HIT"]
    denom = bridge["COUNT_DENOMINATOR"]
    items.append(("bridge", n, k, (arb(left) / denom, arb(right) / denom)))
    period = 2 * arb.pi()
    t244, t724, t804 = ((1 - arb(s) / 1734).acos() for s in (244, 724, 804))
    speed = (t804 - t724) / period
    lead = (t724 - t244) / period
    for branch, n, k, endpoints in sorted(items, key=lambda row: row[1]):
        left, right = endpoints
        sign = hardy_sign(left)
        for _ in range(64 if branch == "outer" else 44):
            mid = (left + right) / 2
            require(mid.is_exact(), f"exact midpoint for {n}")
            if hardy_sign(mid) == sign:
                left = mid
            else:
                right = mid
        height = phase["zero_height"](n, endpoints, (left, right), hardy_sign)
        d = k - speed * height
        u = lead * height
        u -= integer(u.floor())
        require(0 < height < HEIGHT_CAP and 0 < abs(d) < real("93.49e-9")
                and all(abs(u - wall) > real("0.005") for wall in (0, real("0.5"), 1)),
                f"height, lift and first-clock stability for {n}")
        yield branch, n, k, height, u, d


def wall_bounds(routed):
    shell = routed["load"]("ch39-berend-c3-all-temperature.py")
    flat, _, _ = shell["load_source"](*shell["WALL"])["curvature"](arb.pi(), real(LAMBDA))
    variation = shell["load_source"](*shell["VARIATION"])["variation"]

    def stiffness(radius):
        drift = variation(radius, arb.pi(), 2214, 40518)
        return flat + arb(0, drift.abs_upper())

    return stiffness


def minimum(routed, stiffness):
    a, b = routed["ANGLES"]
    mid = (a + b) / 2
    tilt = routed["tilt"]
    cached = routed["at_609"]
    lam = real(LAMBDA)
    kappa = real("2.3049")
    local_stiffness = stiffness(real(b / 10**9))
    for endpoint, sign in ((a, -1), (b, 1)):
        _, response, _ = cached(endpoint)
        derivative = routed["derivative"](endpoint, response, local_stiffness)
        require(sign * derivative > 0, f"continuous endpoint derivative {endpoint}")

    k, response, _ = cached(mid)
    require(abs(log_trace(MARKS, tilt(mid), acb(1)) - k) < real("1e-28"),
            "aligned trace agrees with original 609 calculation")
    t = real(mid / 10**9)
    probe = local_stiffness * t**2 / 2 - lam**2 * k
    residual = routed["derivative"](mid, response, local_stiffness)
    lower = probe.lower() - residual.abs_upper()**2 / (2 * kappa)
    require(probe < 0, "strictly negative trial energy")
    enclosure = lower.lower().union(probe.upper())
    return enclosure


def check_circle_source():
    raw = (HERE / CIRCLE_CERTIFICATE).read_bytes()
    require(sha256(raw).hexdigest() == CIRCLE_SHA256, "fixed full-circle certificate digest")
    data = json.loads(raw)
    arithmetic, wall = data["arithmetic_input"], data["wall_model"]
    require(arithmetic["height_limit_inclusive"] == HEIGHT_CAP
            and arithmetic["positive_zeros_counted_with_multiplicity"] == COUNT
            and wall["marks_per_source_and_receiver"] == MARKS
            and wall["sources"] == SOURCES_COUNT and wall["receivers"] == RECEIVERS
            and Fraction(wall["lambda"]) == LAMBDA
            and wall["reference_kk_scale_GeV"] == 2 * 10**16
            and wall["primes_and_weights"] == [[2, "1/2"], [3, "1/2"]]
            and data["threshold"]["dimensionless_strict_lower"] == GAP_FLOOR,
            "match fixed-wall model and finite height to the full-circle result")


def witness_energies(phase, stiffness, minimum_energy):
    lam = real(LAMBDA)
    for branch, n, k, height, u, d in refined_zeros(phase):
        z2, z3 = (acb(0, height * arb(p).log()).exp() for p in (2, 3))
        sign = 1 if d > 0 else -1
        zstar = acb(0, -arb.pi() * (d + sign * real("0.5"))).exp()
        w = (z2 + z3) * zstar.conjugate() / 2
        x = 2 * (arb.pi() * abs(d)).sin() / lam
        trace = log_trace(MARKS, x, w)
        matter = stiffness(abs(d).upper()) * d**2 / 2
        energy = matter - lam**2 * trace
        z = z2 * z3.conjugate()
        c, sine = z.real, z.imag
        split = (1 + 8 * ((1 + 2 * c) / 3)**2).sqrt()
        j_cp = -sine / (6 * (2 + c) * split)
        require(abs(j_cp) > 0 and split < 3, f"nondegenerate CP example for {n}")
        print(f"{n}: d={d.str(17)}, log Z/N={trace.str(15)}, "
              f"energy={energy.str(15)}, gap={(energy - minimum_energy).str(15)}", flush=True)
        yield {
            "ordinal": n,
            "branch": branch,
            "difference_lift": k,
            "height_ticks": outward(height, PHASE_TICKS),
            "first_clock_ticks": outward(u, PHASE_TICKS),
            "d_ticks": outward(d, D_TICKS),
            "z2_ticks": [outward(z2.real, PHASE_TICKS), outward(z2.imag, PHASE_TICKS)],
            "z3_ticks": [outward(z3.real, PHASE_TICKS), outward(z3.imag, PHASE_TICKS)],
            "log_z_per_mark_ticks": outward(trace, PHASE_TICKS),
            "matter_ticks": outward(matter, E_TICKS),
            "energy_ticks": outward(energy, E_TICKS),
            "gap_ticks": outward(energy - minimum_energy, E_TICKS),
            "J_for_projector_weights_2_1_ticks": outward(j_cp, PHASE_TICKS),
        }


def gauge_flow(routed, rows):
    previous = routed["load"]("ch39-berend-c3-minimum-count-temperature.py")
    counter = routed["load"](previous["SOURCE"])
    _, base = counter["sources"]()
    flow = counter["make_flow"](base)
    routed["load"]("ch39-c5-wall-angle-all-scale.py")["make_flow"]()
    y_min, y_max = previous["TOP"]
    width = (y_max - y_min) / 8
    require(real(23) < (real(10**13) / flow.mu0).log(), "full physical flow window")
    results = []
    for n, probe_time, pass_cap in (
        (72_129_444, "26.6338", None),
        (8_533_062_591, "26.6508", "0.000319"),
        (9_246_927_185, "26.6508", "0.000268"),
        (11_261_467_729, "26.62457383", "0.000788"),
        (17_407_131_733, "26.62457383", "0.000452"),
    ):
        row, = (row for row in rows if row["ordinal"] == n)
        ticks = sorted(abs(v) for v in row["d_ticks"])
        angles = tuple(Fraction(v * 10**9, D_TICKS) for v in ticks)
        fixed_time = Fraction(probe_time)
        require((real(10**13) / flow.mu0).log() < real(fixed_time) < flow.end,
                f"physical fixed scale at ordinal {n}")
        roots = min_spreads = None
        fixed_spread = arb(0)
        for i in range(8):
            top_cell = y_min + i * width, y_min + (i + 1) * width
            root, gap, spread = previous["integrate"](
                flow, angles, top_cell, find_root=True, fixed_time=fixed_time)
            roots = root if roots is None else roots.union(root)
            value = abs(gap)
            min_spreads = value if min_spreads is None else min_spreads.union(value)
            fixed_spread = max(fixed_spread, spread)
        if pass_cap is None:
            require(min_spreads > real(".0108"), f"all-scale failure at ordinal {n}")
        else:
            require(fixed_spread < real(pass_cap) < real(".001"), f"all-top pass at ordinal {n}")
        results.append({
            "ordinal": n,
            "fixed_log_scale": probe_time,
            "fixed_spread_upper_ticks": outward(fixed_spread, 10**12)[1],
            "optimal_spread_ticks": outward(min_spreads, 10**12),
            "optimal_log_scale_ticks": outward(roots, 10**12),
        })
    return results


def certificate():
    ctx.prec, ctx.threads = 192, 1
    routed, phase = (load_source(*entry) for entry in SOURCES)
    require(routed["SENDERS"] == SOURCES_COUNT and routed["RECEIVERS"] == RECEIVERS
            and routed["LAMBDA"] == LAMBDA and MARKS == SOURCES_COUNT * RECEIVERS,
            "published model inputs")
    count = arb(HEIGHT_CAP).zeta_nzeros()
    require(count.is_exact() and count == COUNT, "full-strip height cutoff count")
    require(abs(log_trace(1, arb(0), acb(0))) < real("1e-28"), "zero tilt normalizes to one")
    stiffness = wall_bounds(routed)
    minimum_energy = minimum(routed, stiffness)
    print(f"continuous minimum={minimum_energy.str(19)}", flush=True)
    rows = list(witness_energies(phase, stiffness, minimum_energy))
    check_circle_source()
    gauge = gauge_flow(routed, rows)
    passing = {row["ordinal"] for row in gauge if row["fixed_spread_upper_ticks"] < 10**9}
    joint = min((row for row in rows if row["ordinal"] in passing),
                key=lambda row: row["energy_ticks"][1])
    require(all(joint["energy_ticks"][1] < row["energy_ticks"][0]
                for row in rows if row["ordinal"] in passing and row != joint),
            "strict ranking among checked all-top passing witnesses")
    low = min(rows, key=lambda row: row["energy_ticks"][1])
    require(all(low["energy_ticks"][1] < row["energy_ticks"][0] for row in rows if row != low),
            "strict ranking of the lowest tested trial")
    return {
        "arb_bits": ctx.prec,
        "height_cap": HEIGHT_CAP,
        "prefix_count_with_multiplicity": COUNT,
        "marks_per_source_and_shells_per_receiver": MARKS,
        "normalization_mass_gev": 2 * 10**16,
        "energy_denominator": E_TICKS,
        "readout_denominator": PHASE_TICKS,
        "d_denominator": D_TICKS,
        "gauge_denominator": 10**12,
        "continuous_minimum_ticks": outward(minimum_energy, E_TICKS),
        "lowest_tested_ordinal": low["ordinal"],
        "prefix_optimum_gap_upper_ticks": low["gap_ticks"][1],
        "prefix_optimum_gap_strict_lower": str(GAP_FLOOR),
        "circle_certificate_sha256": CIRCLE_SHA256,
        "lowest_tested_ordinal_with_common_gauge_and_cp": joint["ordinal"],
        "gauge_and_cp_subset_gap_upper_ticks": joint["gap_ticks"][1],
        "fixed_wall_gauge": gauge,
        "witnesses": rows,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    with redirect_stdout(sys.stderr):
        result = certificate()
    if args.compare:
        require(result == json.loads(args.compare.read_text()), "published certificate differs")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
