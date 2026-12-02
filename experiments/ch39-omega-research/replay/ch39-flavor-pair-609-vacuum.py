#!/usr/bin/env python3
"""Certify same-connection trial energies for the (29, 443) 609 model."""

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
SOURCES = {
    "ch39-flavor-pair-609.py":
        "242f584f43a088326106f3e6d5f07f4e97e872679e39bd109c82bf45ec63f884",
    "ch39-flavor-pair-609.json":
        "d6fc04da46dd05822917fc378a7bb9cda613b86f681d06b48b4fc3381981d884",
}
ORDINAL = 9_246_927_185
PRIMES = (29, 443)
NANOTURN = 10**9
ENERGY_TICKS = 10**24
CURVATURE_TICKS = 10**9
SLOPE_TICKS = 10**20
LOCAL_RADIUS = "0.00002"
TRIAL_ANGLES = ("10.4", "10.5", "10.65")


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def load(name):
    path = HERE / name
    data = path.read_bytes()
    require(sha256(data).hexdigest() == SOURCES[name], f"source digest: {name}")
    return run_path(str(path)) if path.suffix == ".py" else json.loads(data)


def certificate():
    ctx.prec, ctx.threads = 256, 1
    base = load("ch39-flavor-pair-609.py")
    published = load("ch39-flavor-pair-609.json")
    previous = next(row for row in published["rows"] if row["ordinal"] == ORDINAL)
    require(base["PAIRS"][ORDINAL] == PRIMES, "published natural flavor pair")
    short = base["checked"]("ch39-actual-phase-609-stiffness.py")
    cyclic = base["checked"]("ch39-c5-serre-curvature.py")
    gauge = base["checked"]("ch39-three-scale-reflected-zero-pairs.py")
    trial = short["load_source"](*short["TRIAL"])
    records = {record[2]: record for record in gauge["WITNESSES"]}
    pi, lam, outward = arb.pi(), trial["real"](trial["LAMBDA"]), trial["outward"]
    height, u, d, lift = base["height_and_clocks"](
        {"ordinal": ORDINAL, "zero": previous["height_certificate"]},
        records, gauge, gauge["check_source"](), pi,
    )
    angle_ticks = published["denominators"]["angle"]
    old_lo, old_hi = previous["signed_angle_ticks"]
    require(arb(old_lo)/angle_ticks < d < arb(old_hi)/angle_ticks
            and d < 0 and lift == records[ORDINAL][3], "same signed Wilson angle")
    marks, senders, receivers = (trial[key] for key in ("MARKS", "SOURCES_COUNT", "RECEIVERS"))
    require((marks, senders, receivers, trial["LAMBDA"]) == (609, 21, 29, Fraction(1, 20_000_000)),
            "same 609 model")
    n = marks * senders
    b = sum(acb(0, height * arb(p).log()).exp() for p in PRIMES) / 2
    require(0 < abs(b) < 1, "fixed complex charge")
    t = -d

    def tilt(s):
        return b * acb(0, 2*pi*s).expm1() / lam

    def trace(s):
        return trial["log_trace"](marks, arb(1), tilt(s))

    g = acb(0, 1) * b * acb(0, 2*pi*d).exp()
    trace_d, mean, imag, second = short["enclosed_moments"](tilt(d), g, marks, senders, receivers)
    reference = trace(d)
    require(reference.overlaps(trace_d), "independent full polynomial contractions at the candidate")
    k = 2*pi*lam*mean/d
    old_lo, old_hi = previous["609"]["required_stiffness_ticks"]
    old_scale = published["denominators"]["curvature"]
    require(k.overlaps((arb(old_lo)/old_scale).union(arb(old_hi)/old_scale)),
            "published required stiffness and signed force")

    routed, _ = (trial["load_source"](*entry) for entry in trial["SOURCES"])
    shell = routed["load"]("ch39-berend-c3-all-temperature.py")
    require(shell["shell_multiplicities"]() == (7, 6), "same shell weights")
    variation = shell["load_source"](*shell["VARIATION"])["variation"]
    radius, drift = arb(cyclic["RADIUS"]), arb(cyclic["DRIFT"])
    require(variation(radius, pi, 2214, 40518) < drift, "published all-window drift")
    point_drift = variation(t.upper(), pi, 2214, 40518)
    require(point_drift < drift and abs(d) < radius, "pointwise drift")
    curvature_error = drift + point_drift

    # The difference has zero residual value and first derivative at |d|.
    def matter_error(s):
        require(abs(s) < radius, "trial inside the drift window")
        return curvature_error * (abs(s)-t)**2 / 2

    def gap(s, candidate_log):
        error = matter_error(s)
        return k*(s**2-t**2)/2 - lam**2*(candidate_log-reference) + arb(0, error.abs_upper())

    mirror_log = trace(t)
    mirror = lam**2*(mirror_log-reference)
    require(mirror < 0, f"candidate minus mirror: {mirror}")
    zero = gap(arb(0), arb(0))
    require(zero > 0, f"smooth zero minus candidate: {zero}")

    points = tuple(arb(angle)/NANOTURN for angle in TRIAL_ANGLES)
    logs = tuple(trace(s) for s in points)
    gaps = tuple(gap(s, value) for s, value in zip(points, logs, strict=True))
    require(gaps[1] < 0 and gaps[0] > gaps[1] and gaps[2] > gaps[1],
            f"lower interior trial and higher endpoints: {gaps}")

    # Convexity gives a trace bound on the straight chord in tilt space.
    # The true arc differs by at most sup |tilt''| * (right-left)^2/8.
    left, _, right = points
    log_left, _, log_right = logs
    chord_slope = lam**2*(log_right-log_left)/(right-left)
    chord_error = lam * abs(b)*(2*pi)**2*(right-left)**2/8
    require(t < left, "matter error maximized at the right endpoint")
    gap_floor = (-k*t**2/2 - lam**2*(log_left-reference) + chord_slope*left
                 - chord_slope**2/(2*k) - chord_error - matter_error(right))
    minimum_gap = gap_floor.lower().union(gaps[1].upper())
    require(gap_floor < gaps[1] and minimum_gap < 0, "directed energy of the interior minimum")

    # Compare standard deviations at nearby tilts using the Gibbs density
    # ratio and the L² triangle inequality for centered observables.
    variance = second-mean**2
    epsilon = arb(LOCAL_RADIUS)/NANOTURN
    require(variance > 0 and t+epsilon < radius, "local variance and angle window")
    delta_g = 2*pi*abs(b)*epsilon
    density_sqrt = (n*delta_g/lam).exp()
    std = variance.sqrt()
    std_lo, std_hi = std/density_sqrt-delta_g, std*density_sqrt+delta_g
    require(std_lo > 0, "local Gibbs standard deviation lower bound")
    variance_box = (std_lo**2).lower().union((std_hi**2).upper())
    imag_error = delta_g + abs(b)*(2*n*delta_g/lam).expm1()
    statistical_second = (2*pi)**2*(n*variance_box-lam*(imag+arb(0, imag_error.abs_upper())))
    local_drift = point_drift + variation((t+epsilon).upper(), pi, 2214, 40518)
    local_curvature = k + arb(0, local_drift.abs_upper()) - statistical_second
    require(local_curvature > 0, f"conditional positive curvature on local interval: {local_curvature}")

    flat, _, _ = shell["load_source"](*shell["WALL"])["curvature"](pi, lam)
    flat_signed_slope = d*(flat+arb(0, point_drift.abs_upper())-k)
    flat_zero = (lam**2*reference
                 - (flat+arb(0, point_drift.abs_upper()))*t**2/2)
    require(flat_signed_slope < 0 and flat_zero < 0, "wall nonstationarity and lower zero angle")

    return {
        "arb_bits": ctx.prec,
        "source_sha256": SOURCES,
        "ordinal": ORDINAL,
        "primes": list(PRIMES),
        "prime_weights": ["1/2", "1/2"],
        "marks_sources_receivers": [marks, senders, receivers],
        "angle_ticks_per_turn": angle_ticks,
        "candidate_angle_ticks": outward(d, angle_ticks),
        "first_clock_ticks": outward(u, angle_ticks),
        "energy_ticks_per_M0_fourth": ENERGY_TICKS,
        "curvature_ticks_per_unit": CURVATURE_TICKS,
        "slope_ticks_per_unit": SLOPE_TICKS,
        "required_stiffness_ticks": outward(k, CURVATURE_TICKS),
        "conditional_at_candidate_curvature_ticks": outward(
            k + arb(0, (2*point_drift).abs_upper()) - (2*pi)**2*(n*variance-lam*imag),
            CURVATURE_TICKS,
        ),
        "candidate_minus_mirror_energy_ticks": outward(mirror, ENERGY_TICKS),
        "smooth_if_candidate_stationary": {
            "full_drift_window_nanoturns": ["-93.49", "93.49"],
            "zero_minus_candidate_ticks": outward(zero, ENERGY_TICKS),
            "positive_trials_minus_candidate_ticks": {
                angle: outward(value, ENERGY_TICKS)
                for angle, value in zip(TRIAL_ANGLES, gaps, strict=True)
            },
            "competing_local_minimum_open_interval_nanoturns": [TRIAL_ANGLES[0], TRIAL_ANGLES[-1]],
            "competing_local_minimum_minus_candidate_ticks": outward(minimum_gap, ENERGY_TICKS),
            "candidate_neighborhood_radius_nanoturns": LOCAL_RADIUS,
            "candidate_neighborhood_curvature_ticks": outward(local_curvature, CURVATURE_TICKS),
        },
        "flat_integer_wall": {
            "candidate_signed_slope_ticks": outward(flat_signed_slope, SLOPE_TICKS),
            "zero_minus_candidate_ticks": outward(flat_zero, ENERGY_TICKS),
        },
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    with redirect_stdout(sys.stderr):
        result = certificate()
    if args.compare:
        require(result == json.loads(args.compare.read_text()), "published certificate comparison")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
