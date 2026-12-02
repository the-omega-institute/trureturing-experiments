#!/usr/bin/env python3
"""Enclose CKM occupation and test its fixed-phase 609 Wilson force."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, acb_mat, arb, ctx

HERE = Path(__file__).resolve().parent
FIT = ("ch39-natural-coherent-two-prime-five-zeros.py",
       "7c4ae58a80ea48fe793a88141cab61993d6f6d5102fce2e79036f0674c81022d")
HEAT = ("ch39-actual-phase-609-stiffness.py",
        "c4ea974dbfbfc53841dc651d171c8327aa0b91fcc60e68343edcb4f29d1f1669")
SERRE = ("ch39-c5-serre-curvature.py",
         "438f805d1522e5a8289f3d78a96202aa64358ecabbefa0178cb19adcaea29f1b")
INPUTS = (
    (9246927185, 29, 443, "2127/50000", "377/100000"),
    (17407131733, 31, 389, "6903/160000", "12/3125"),
)
PERM = (2, 1, 0)
RHO = "1/2500"
TICKS = 10**18
GRID_DEPTH = 14


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def load(name, digest):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == digest, f"source digest: {name}")
    return run_path(str(path))


def real(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def bounds(value):
    return [int((TICKS * value).lower().floor().unique_fmpz()),
            int((TICKS * value).upper().ceil().unique_fmpz())]


def interval(ends):
    return real(ends[0]).union(real(ends[1]))


def hull(values):
    return min(x.lower() for x in values).union(max(x.upper() for x in values))


def complex_bounds(value):
    return [bounds(value.real), bounds(value.imag)]


def source_coordinates(alpha, beta):
    raw = ((alpha * beta).conjugate(), -(alpha + beta).conjugate(), acb(1))
    norm = sum(abs(x)**2 for x in raw).sqrt()
    light = tuple(raw[j] / norm for j in PERM)
    source = acb_mat([[alpha**j, beta**j] for j in PERM])
    adj = source.conjugate().transpose()
    left = (adj * source).inv() * adj
    require(all(abs(w) > 0 for w in light), "nonzero light components")
    return light, left


def kernel(angles, light, left, matrix):
    v, _, _ = matrix((*angles, real(RHO)))
    # On the feasible set |V_id|^2 = |W_i|^2. Inverting via this fixed
    # modulus avoids squared-variable denominators in every interval cell.
    phases = [w * acb(v[i][0]).conjugate() / abs(w)**2 for i, w in enumerate(light)]
    factor = left * acb_mat([[phases[i] * v[i][j] for j in (1, 2)] for i in range(3)])
    first = real(RHO) * abs(factor[0, 0])**2 + abs(factor[0, 1])**2
    second = real(RHO) * abs(factor[1, 0])**2 + abs(factor[1, 1])**2
    cross = (real(RHO) * factor[0, 0] * factor[1, 0].conjugate()
             + factor[0, 1] * factor[1, 1].conjugate())
    trace = first + second
    require(trace > 0, "positive trace on retained cell")
    return (first / trace, arb(2).sqrt() * abs(cross),
            arb(2).sqrt() * abs(cross) / trace, first, second, cross)


def cover(fit, light, left, matrix):
    angle_box = tuple(tuple(Fraction(s) for s in ends) for ends in fit["ANGLE_BOX"])
    t12_axis, _, _, delta_axis = tuple(map(interval, angle_box))
    cos_axis = delta_axis.cos()
    model = tuple(abs(w)**2 for w in light)
    pending = [((angle_box[1], angle_box[2]), 0)]
    kept, excluded, excluded_leaves = [], 0, 0
    while pending:
        box, depth = pending.pop()
        t23, t13 = map(interval, box)
        derived = fit["eliminated_angles"](t23, t13, model)
        require(derived is not None, "valid eliminated c12 across full box")
        t12, cosine = derived
        if not t12.overlaps(t12_axis) or not cosine.overlaps(cos_axis):
            excluded += 1
            excluded_leaves += 2**(GRID_DEPTH - depth)
            continue
        if depth == GRID_DEPTH:
            t12 = t12.intersection(t12_axis)
            delta = cosine.intersection(cos_axis).acos().intersection(delta_axis)
            kept.append(kernel((t12, t23, t13, delta), light, left, matrix)[:3])
            continue
        axis = depth % 2
        lo, hi = box[axis]
        mid = (lo + hi) / 2
        for segment in ((lo, mid), (mid, hi)):
            child = list(box)
            child[axis] = segment
            pending.append((tuple(child), depth + 1))
    require(len(kept) + excluded_leaves == 2**GRID_DEPTH, "complete closed grid")
    return (tuple(hull(values) for values in zip(*kept, strict=True)),
            {"retained_cells": len(kept), "excluded_cells": excluded,
             "excluded_equivalent_leaves": excluded_leaves})


def geometry(fit, outer, pairs, ordinal):
    record = next(row for row in pairs["WITNESSES"] if row[2] == ordinal)
    height, evidence = fit["height_for"](
        ordinal, outer["hardy_sign"], {ordinal: record[4]}, pairs["DYADIC_DENOMINATOR"])
    pi = arb.pi()
    angles = [(1 - arb(j) / 1734).acos() for j in (244, 724, 804)]
    d = record[3] - height * (angles[2] - angles[1]) / (2 * pi)
    unwrapped = height * (angles[1] - angles[0]) / (2 * pi)
    integer = unwrapped.floor().unique_fmpz()
    require(integer is not None, f"unique first-clock lift at {ordinal}")
    u = unwrapped - arb(integer)
    require(min(abs(u), abs(u - arb(1) / 2), abs(u - 1)) > arb("0.005"),
            f"stable first-clock branch at {ordinal}")
    require(real(record[5][0]) < d < real(record[5][1]) and d < 0,
            f"published negative Wilson angle at {ordinal}")
    return height, d, u, evidence


def occupations(fit, matrix, outer, pairs, entry):
    ordinal, p, q, t23, t13 = entry
    height, d, u, evidence = geometry(fit, outer, pairs, ordinal)
    zp, zq = (acb(0, height * arb(prime).log()).exp() for prime in (p, q))
    alpha, beta = zp.conjugate() / arb(p).sqrt(), zq.conjugate() / arb(q).sqrt()
    light, left = source_coordinates(alpha, beta)
    t23, t13 = map(real, (t23, t13))
    t12, cosine = fit["eliminated_angles"](t23, t13, tuple(abs(w)**2 for w in light))
    angles = (t12, t23, t13, cosine.acos())
    checked = fit["reconstruct"](alpha, beta, PERM, angles, matrix)
    occupation, coherence, normalized, first, second, cross = kernel(angles, light, left, matrix)
    require(all(fit["interval"]([str(Fraction(lo, TICKS)), str(Fraction(hi, TICKS))]).overlaps(x)
                for (lo, hi), x in zip(
                    (checked["K"][0][0][0], checked["K"][1][1][0],
                     checked["K"][0][1][0], checked["K"][0][1][1]),
                    (first, second, cross.real, cross.imag), strict=True)),
            "witness agrees with direct Gram reconstruction")
    (window, raw_coherence, norm_coherence), accounting = cover(fit, light, left, matrix)
    require(window.contains(occupation) and 0 < window < 1, "valid occupation window")
    result = {
        "ordinal": ordinal, "primes": [p, q], "character_rows": PERM,
        "zero": evidence, "first_clock": bounds(u), "wilson_angle": bounds(d),
        "prime_phases": [complex_bounds(z) for z in (zp, zq)],
        "witness": {"free_coordinates": entry[3:], "angles": checked["angles"],
                    "gram_residual_abs_upper": checked["gram_residual_abs_upper"],
                    "K": checked["K"], "occupation": bounds(occupation),
                    "offdiag_frobenius": bounds(coherence),
                    "normalized_offdiag_frobenius": bounds(normalized)},
        "cover": {**accounting,
                  "occupation": bounds(window), "offdiag_frobenius": bounds(raw_coherence),
                  "normalized_offdiag_frobenius": bounds(norm_coherence)},
    }
    print(f"{ordinal} occupation {window.str(11)}, witness {occupation.str(13)}",
          file=sys.stderr, flush=True)
    return result, zp, zq, d, occupation, window


def route_moments(heat, xi, direction):
    return heat["enclosed_moments"](xi, direction, 609, 21, 29)


def thermal_coordinates(d, coupling):
    t, pi = -d, arb.pi()
    rotation = acb(0, pi * (d - arb(1) / 2)).exp()
    tilt = 2 * (pi * t).sin() * rotation / coupling
    direction = rotation * acb(0, pi * d).exp()
    return tilt, direction


def thermal_bounds(t, force_mean, imag_mean, variance, wall, serre, coupling):
    pi = arb.pi()
    force = 2 * pi * coupling * force_mean
    required = force / t
    # Both candidates are on the negative branch. At stationarity
    # |F_A''(t) - F_A'(t)/t| is at most twice the published drift.
    drift = real(serre["DRIFT"])
    thermal_curvature = (2 * pi)**2 * (12789 * variance + coupling * imag_mean)
    conditional = required - thermal_curvature + arb(0, (2 * drift).upper())
    signed_wall_slope = force - wall * t
    require(real(serre["LOWER"]) < required < real(serre["UPPER"]),
            "potentially attainable stiffness by the C5 outer bound")
    require(signed_wall_slope < 0, "strict nonstationarity at the flat wall")
    return {
        "outward_statistical_force": bounds(force),
        "required_stiffness": bounds(required),
        "necessary_zero_angle_stiffness": bounds(required + arb(0, drift.upper())),
        "variance": bounds(variance),
        "thermal_curvature": bounds(thermal_curvature),
        "negative_branch_wall_derivative": bounds(signed_wall_slope),
        "stationary_total_curvature": bounds(conditional),
    }, conditional


def witness_thermal(heat, zp, zq, d, occupation, wall, serre, coupling):
    tilt, direction = thermal_coordinates(d, coupling)
    phase = zq + occupation * (zp - zq)
    log_trace, mean, imag, second = route_moments(heat, tilt * phase, direction * phase)
    variance = second - mean**2
    result, _ = thermal_bounds(-d, mean, imag, variance, wall, serre, coupling)
    result.update(log_trace_per_mark=bounds(log_trace), imaginary_mean=bounds(imag))
    return result


def gap(samples):
    low, mid, high = samples
    return max(arb(0), ((low + high) / 2 - mid).upper())


def interpolated_ratio(log_ratio, log_partition, power):
    """Bound a positive observable using log-convex unnormalized weights."""
    numerator = [l + power * z for l, z in zip(log_ratio, log_partition, strict=True)]
    endpoints = log_ratio[0].union(log_ratio[-1])
    return (endpoints + (-2 * gap(numerator)).union(2 * power * gap(log_partition))).exp()


def range_thermal(heat, zp, zq, d, ends, wall, serre, coupling):
    tilt, direction = thermal_coordinates(d, coupling)
    midpoint = sum(ends) / 2
    half_width = real(ends[1] - midpoint)
    central_phase = zq + real(midpoint) * (zp - zq)
    central_direction = direction * central_phase
    phase_velocity = zp - zq
    direction_velocity = direction * phase_velocity
    log_partition, log_mean, log_variance, log_velocity_variance = [], [], [], []
    for endpoint in (ends[0], midpoint, ends[1]):
        xi = tilt * (zq + real(endpoint) * phase_velocity)
        trace, mean, _, second = route_moments(heat, xi, central_direction)
        _, velocity, _, velocity_second = route_moments(heat, xi, direction_velocity)
        variance = second - mean**2
        velocity_variance = velocity_second - velocity**2
        require(all(x > 0 for x in (variance, velocity_variance, 1 + mean)),
                "positive shifted mean and paired variances")
        log_partition.append(12789 * trace)
        log_mean.append((1 + mean).log())
        log_variance.append(variance.log())
        log_velocity_variance.append(velocity_variance.log())

    # |Y|<=1 and |central_direction|<=1 by the unit prime phases and
    # convex central occupation. Thus 1+Re(Y*g_center) is nonnegative.
    fixed_mean = interpolated_ratio(log_mean, log_partition, 1) - 1
    fixed_std = interpolated_ratio(log_variance, log_partition, 2).sqrt()
    velocity_std = interpolated_ratio(log_velocity_variance, log_partition, 2).sqrt()
    mean = fixed_mean + arb(0, (half_width * abs(direction_velocity)).upper())
    std = fixed_std + arb(0, (half_width * velocity_std).upper())
    require(std > 0, "positive standard deviation over occupation subwindow")
    imag = arb(0, 1)
    result, conditional = thermal_bounds(-d, mean, imag, std**2, wall, serre, coupling)
    result["occupation"] = [int(endpoint * TICKS) for endpoint in ends]
    result["stationary_curvature_sign"] = (
        "positive" if conditional > 0 else "negative" if conditional < 0 else "unresolved")
    return result


def certificate():
    ctx.prec, ctx.threads = 256, 1
    fit, heat, serre = (load(*source) for source in (FIT, HEAT, SERRE))
    phase, ckm = (fit["source"](*source) for source in fit["SOURCES"])
    outer, pairs = (phase["load_source"](*source) for source in phase["SOURCES"])
    trial = heat["load_source"](*heat["TRIAL"])
    routed = trial["load_source"](*trial["SOURCES"][0])
    coupling = real(trial["LAMBDA"])
    require((trial["MARKS"], trial["SOURCES_COUNT"], trial["RECEIVERS"], trial["LAMBDA"])
            == (609, 21, 29, Fraction("5e-8")), "same fixed 609 model inputs")
    require((serre["LOWER"], serre["UPPER"], serre["DRIFT"])
            == ("6.45261", "31.63857", "2.46e-8"), "published C5 comparison inputs")
    wall_bounds = trial["wall_bounds"](routed)
    rows = []
    for entry in INPUTS:
        row, zp, zq, d, occupation, window = occupations(fit, ckm["matrix"], outer, pairs, entry)
        require(-d < real(serre["RADIUS"]), "inside the C5 certified short line")
        wall = wall_bounds((-d).upper())
        row["wall_stiffness"] = bounds(wall)
        row["witness"]["heat_trace"] = witness_thermal(heat, zp, zq, d, occupation,
                                                        wall, serre, coupling)
        ends = tuple(Fraction(value, TICKS) for value in bounds(window))
        result = range_thermal(heat, zp, zq, d, ends, wall, serre, coupling)
        expected_sign = "positive" if entry[0] == INPUTS[0][0] else "negative"
        require(result["stationary_curvature_sign"] == expected_sign, "complete stiffness sign")
        for field in ("outward_statistical_force", "required_stiffness", "variance",
                      "thermal_curvature", "stationary_total_curvature"):
            witness_lo, witness_hi = row["witness"]["heat_trace"][field]
            lo, hi = result[field]
            require(lo <= witness_lo <= witness_hi <= hi, f"witness inside window: {field}")
        row["occupation_subwindows"] = [result]
        print(f"{entry[0]} complete occupation window: {result}", file=sys.stderr, flush=True)
        rows.append(row)
    return {
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "precision_bits": ctx.prec, "numeric_bounds_denominator": TICKS,
        "angles_closed_radians": fit["ANGLE_BOX"], "rho": RHO, "grid_depth": GRID_DEPTH,
        "temperature_ratio": "29/21", "scale_GeV": 2 * 10**16, "m_over_M": str(trial["LAMBDA"]),
        "marks": 609, "senders": 21, "receivers": 29,
        "C5_stiffness_strict_bounds": [serre["LOWER"], serre["UPPER"]],
        "C5_absolute_curvature_drift_bound": serre["DRIFT"],
        "zeros": rows,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    with redirect_stdout(sys.stderr):
        result = json.loads(json.dumps(certificate()))
    if args.compare:
        require(result == json.loads(args.compare.read_text()), "published certificate differs")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
