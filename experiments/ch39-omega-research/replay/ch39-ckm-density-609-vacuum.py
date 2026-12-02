#!/usr/bin/env python3
"""Certify same-connection 609 vacuum comparisons over the closed CKM occupation box."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
INPUTS = {
    "ch39-ckm-density-609.json":
        "cd28bee814290a2e9d17193c9d89d8d37f9ad2c7c4b1366007de14801e480eb7",
    "ch39-flavor-pair-609.py":
        "242f584f43a088326106f3e6d5f07f4e97e872679e39bd109c82bf45ec63f884",
}
ORDINAL = 9_246_927_185
PRIMES = (29, 443)
ENDS = tuple(map(Fraction, ("0.03853393", "0.04022508")))
NANOTURN = 10**9
ENERGY_TICKS = 10**24
CURVATURE_TICKS = 10**12
ANGLE_TICKS = 10**26
TRIALS = ("0", "mirror", "1", "10.4", "10.5", "10.65", "-93.49", "93.49")


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def checked(name):
    path = HERE / name
    data = path.read_bytes()
    require(sha256(data).hexdigest() == INPUTS[name], f"source digest: {name}")
    return run_path(str(path)) if path.suffix == ".py" else json.loads(data)


def convex_residual(samples):
    """Bound a convex function minus its endpoint chord using its midpoint."""
    left, mid, right = samples
    upper_gap = max(arb(0), ((left + right) / 2 - mid).upper())
    return (-2 * upper_gap).union(arb(0))


def normalized_mean_residual(positive_means, log_partition):
    """Chord residual of E[A] from log-convex Z and E[A] Z for A >= 0."""
    logs = [mean.log() for mean in positive_means]
    log_numerator = [log + part for log, part in zip(logs, log_partition, strict=True)]
    log_error = convex_residual(log_numerator) - convex_residual(log_partition)
    left, right = positive_means[0], positive_means[-1]
    exponential = left.union(right)
    exponential_error = convex_residual((left, ((logs[0] + logs[-1]) / 2).exp(), right))
    return exponential * log_error.expm1() + exponential_error


def certificate():
    ctx.prec, ctx.threads = 256, 1
    density = checked("ch39-ckm-density-609.json")
    by_ordinal = {row["ordinal"]: row for row in density["zeros"]}
    published = by_ordinal[ORDINAL]
    base = checked("ch39-flavor-pair-609.py")
    heat = base["checked"]("ch39-actual-phase-609-stiffness.py")
    cyclic = base["checked"]("ch39-c5-serre-curvature.py")
    gauge = base["checked"]("ch39-three-scale-reflected-zero-pairs.py")
    trial = heat["load_source"](*heat["TRIAL"])
    routed = trial["load_source"](*trial["SOURCES"][0])
    shell = routed["load"]("ch39-berend-c3-all-temperature.py")
    variation = shell["load_source"](*shell["VARIATION"])["variation"]
    fit = base["checked"]("ch39-natural-coherent-two-prime-five-zeros.json")

    pi, i = arb.pi(), acb(0, 1)
    real, outward = trial["real"], trial["outward"]
    eps = real(trial["LAMBDA"])
    marks, senders, receivers = orders = tuple(trial[key] for key in
                                              ("MARKS", "SOURCES_COUNT", "RECEIVERS"))
    require((marks, senders, receivers, trial["LAMBDA"]) == (609, 21, 29, Fraction("5e-8"))
            and shell["shell_multiplicities"]() == (7, 6), "fixed routing and shell weights")
    n = marks * senders
    angle_scale = density["numeric_bounds_denominator"]
    lo, hi = (Fraction(x, angle_scale) for x in published["cover"]["occupation"])
    require(0 < ENDS[0] <= lo < hi <= ENDS[1] < 1
            and tuple(published["primes"]) == base["PAIRS"][ORDINAL] == PRIMES,
            "whole published CKM occupation outer box and prime labels")
    records = {record[2]: record for record in gauge["WITNESSES"]}
    height, u, d, lift = base["height_and_clocks"](
        published, records, gauge, gauge["check_source"](), pi,
    )
    require(d < 0 and lift == records[ORDINAL][3], "same negative signed Wilson angle")
    old_angle = [real(Fraction(x, angle_scale)) for x in published["wilson_angle"]]
    require(old_angle[0] < d < old_angle[1], "same published candidate angle")
    zp, zq = ((i * height * arb(p).log()).exp() for p in PRIMES)
    t = -d
    radius, drift = map(real, (cyclic["RADIUS"], cyclic["DRIFT"]))
    require(abs(d) < radius and variation(radius, pi, 2214, 40518) < drift,
            "applicable whole-window C5 curvature bound")
    point_drift = variation(t.upper(), pi, 2214, 40518)
    require(point_drift < drift, "applicable pointwise C5 curvature bound")

    def tilt_factor(s):
        return (2 * pi * i * s).expm1() / eps

    angles = {"0": arb(0), "mirror": t}
    angles.update({label: real(label) / NANOTURN for label in TRIALS[2:]})
    factors = {label: tilt_factor(s) for label, s in angles.items()}
    # Use exact rational endpoint labels for the published closed drift window.
    require(all(label == "mirror" or abs(Fraction(label)) <= Fraction(cyclic["RADIUS"]) * NANOTURN
                for label in angles), "trials in the C5 drift window")
    material, matter_error = {}, {}
    for label, s in angles.items():
        if label == "mirror":
            material[label] = matter_error[label] = arb(0)
        else:
            offset = abs(s) - t
            material[label] = offset * (abs(s) + t) / 2
            matter_error[label] = (drift + point_drift) * offset * offset / 2

    phase_velocity = zp - zq
    center = sum(ENDS) / 2
    factor_d = tilt_factor(d)
    direction = i * (2 * pi * i * d).exp()
    fixed_projection = direction * (zq + real(center) * phase_velocity)
    velocity_projection = direction * phase_velocity
    require(0 < abs(fixed_projection) < 1 and abs(velocity_projection) < 1,
            "positive shifted observables for fixed and velocity projections")
    projected_velocity = velocity_projection / fixed_projection
    stiffness_factor = 2 * pi * eps / d

    def point(occupation):
        phase = zq + real(occupation) * phase_velocity
        l_d, mean, imag, _ = heat["enclosed_moments"](factor_d * phase, fixed_projection, *orders)
        velocity_mean = (projected_velocity * acb(mean, imag)).real
        a, b = 1 + mean, 1 + velocity_mean
        require(a > 0 and b > 0, "positive shifted means")
        k = stiffness_factor * (mean + real(occupation - center) * velocity_mean)
        logs = {"0": arb(0)}
        for label in TRIALS[1:]:
            xi = phase * factors[label]
            anchor = xi.mid()
            trace = trial["log_trace"](marks, arb(1), anchor)
            # log Z / N is 1-Lipschitz since |Y| <= 1.
            logs[label] = trace + arb(0, abs(xi - anchor).abs_upper())
        print(f"occupation {occupation}: K_req={k.str(15)}", file=sys.stderr, flush=True)
        return l_d, a, b, k, logs

    cells = (ENDS[0], center, ENDS[1])
    nodes = {value: point(value) for value in
             sorted(set(cells) | {(left + right) / 2 for left, right in zip(cells, cells[1:])})}
    cell_results = []
    all_gaps = {label: [] for label in TRIALS}
    zero_slope = []
    for left, right in zip(cells, cells[1:]):
        midpoint = (left + right) / 2
        candidate, mean, velocity_mean, stiffness, logs = zip(
            *(nodes[value] for value in (left, midpoint, right)), strict=True
        )
        part = [n * l_d for l_d in candidate]
        mean_error = normalized_mean_residual(mean, part)
        velocity_error = normalized_mean_residual(velocity_mean, part)
        # Product of two affine functions differs from its chord by
        # -theta(1-theta) * width * (E_right[B1]-E_left[B1]).
        weight = real(left - center).union(real(right - center))
        product_error = arb(0).union(arb(1) / 4) * real(right - left)
        moving_error = (mean_error + weight * velocity_error
                        - product_error * (velocity_mean[-1] - velocity_mean[0]))
        stiffness_error = stiffness_factor * moving_error
        whole_k = stiffness[0].union(stiffness[-1]) + stiffness_error
        candidate_error = convex_residual(candidate)
        row = {
            "occupation_rationals": [str(left), str(right)],
            "stiffness_ticks": outward(whole_k, CURVATURE_TICKS),
            "zero_angle_stiffness_if_stationary_ticks": outward(
                whole_k + arb(0, point_drift.abs_upper()), CURVATURE_TICKS),
            "trials": {},
        }
        for label in TRIALS:
            at_trial = [record[label] for record in logs]
            partition_error = convex_residual(at_trial) - candidate_error
            l_difference = [ls - ld for ls, ld in zip(at_trial, candidate, strict=True)]
            # Combine matching node values first. This uses a common chord
            # parameter in K_req and both log partitions before adding residuals.
            vertex_gaps = [material[label] * k - eps**2 * delta
                           for k, delta in zip(stiffness, l_difference, strict=True)]
            error = matter_error[label]
            gap = (vertex_gaps[0].union(vertex_gaps[-1]) + material[label] * stiffness_error
                   - eps**2 * partition_error + arb(0, error.abs_upper()))
            if label in ("0", "mirror"):
                require(gap < 0, f"strictly lower {label} on [{left}, {right}]")
            row["trials"][label] = {
                "log_partition_difference_ticks_per_mark": outward(
                    l_difference[0].union(l_difference[-1]) + partition_error, 10**18),
                "gap_ticks": outward(gap, ENERGY_TICKS),
            }
            all_gaps[label].append(gap)
        cell_results.append(row)

        # At zero tilt E[Y]=1/19 by the untilted 7,6,6 weights and total load.
        endpoints = [2 * pi * eps * (zq + real(value) * phase_velocity).imag / 19
                     for value in (left, right)]
        zero_slope.append(endpoints[0].union(endpoints[-1]))

    def hull(values):
        return min(x.lower() for x in values).union(max(x.upper() for x in values))

    signed_zero_slope = hull(zero_slope)
    require(signed_zero_slope < 0, "strict downhill derivative at zero")
    first_gap = hull(all_gaps["0"])
    positive_endpoint_gap = hull(all_gaps["10.5"])
    require(first_gap < 0 < positive_endpoint_gap, "an interior lower minimum on [0, 10.5]")
    require(hull(all_gaps["1"]) < first_gap, "additional uniform lower trial at +1 nanoturn")

    other = by_ordinal[17_407_131_733]
    require(len(other["occupation_subwindows"]) == 1
            and other["occupation_subwindows"][0]["stationary_total_curvature"][1] < 0,
            "published strict exclusion by curvature over other occupation box")
    screened = {row["ordinal"]: row for row in fit["ordinals"]}
    flavor_exclusions = (8_533_062_591, 11_261_467_729)
    require(all(screened[ordinal]["status"] == "outside" for ordinal in flavor_exclusions),
            "published natural two-prime CKM exclusions")
    return {
        "arb_bits": ctx.prec,
        "inputs_sha256": INPUTS,
        "ordinal": ORDINAL,
        "primes": list(PRIMES),
        "m_over_M0": str(trial["LAMBDA"]),
        "M0_GeV": density["scale_GeV"],
        "temperature_ratio": density["temperature_ratio"],
        "marks_sources_receivers": list(orders),
        "angle_ticks_per_turn": ANGLE_TICKS,
        "candidate_angle_ticks": outward(d, ANGLE_TICKS),
        "first_clock_ticks": outward(u, ANGLE_TICKS),
        "count_and_hardy_certificate": published["zero"],
        "occupation_closed_box": [str(value) for value in ENDS],
        "curvature_ticks_per_turn_squared": CURVATURE_TICKS,
        "energy_ticks_per_M0_fourth": ENERGY_TICKS,
        "conditional_trial_minus_candidate_gap_ticks": {
            label: outward(hull(gaps), ENERGY_TICKS) for label, gaps in all_gaps.items()
        },
        "slope_ticks_per_turn": 10**23,
        "zero_angle_slope_ticks": outward(signed_zero_slope, 10**23),
        "competing_minimum_open_interval_nanoturns": ["0", "10.5"],
        "entire_box_common_lower_trial_nanoturns": ["0", "1", "mirror"],
        "occupation_subintervals": cell_results,
        "canonical_exclusions": {
            str(ORDINAL): "nonstationary or strictly lower same-connection trials",
            str(other["ordinal"]): "nonstationary or strictly negative short-line curvature",
            **{str(ordinal): "natural two-prime CKM excluded" for ordinal in flavor_exclusions},
        },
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
