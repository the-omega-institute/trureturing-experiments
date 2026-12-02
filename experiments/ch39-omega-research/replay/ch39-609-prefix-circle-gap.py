#!/usr/bin/env python3
"""Replay the uniform height-limited 609 Wilson short-circle energy gap."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
STEM = Path(__file__).stem
TRACE = ("ch39-finite-routed-wilson-trace.py",
         "172df6849f70abccbaf823113bfd0e31db5d6df22e68b6914c7eeaf5e3f218d9")
PREFIX = ("ch39-routed-two-prime-energy-gap.json",
          "f7b5961eec2ffdb1f3670c5969c9d2fce8c63cb3aa85945086ce23eb6c69d5b6")
ENERGY_SCALE = 10**18
GAP = F("1.1257436e-21")
GAP_SCALED = GAP * ENERGY_SCALE
NANOTURN = 10**9
LOCAL_CURVATURE = F("2.3049")
CHORD_ERROR = F("1e-14")
OUTER_START = F("17.25")
LOCAL = F("6.85"), F("6.95")
EDGES = (
    ("0", "3", "5", "6", "6.5", "6.72", "6.81", "6.85"),
    ("6.95", "7", "7.09", "7.25", "7.6", "8.25", "9.5", "12", "17.25"),
)
CUTOFF = 10**10
PREFIX_COUNT = 32130158315
PHASE_GATE = F(1, 1000)
M_KK_GEV = 2 * 10**16


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def source_path(item):
    name, digest = item
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == digest, f"published digest: {name}")
    return path


def endpoint(value):
    exact = value.fmpq()
    return F(int(exact.p), int(exact.q))


def lower_tick(value, scale):
    scaled = endpoint(value.lower()) * scale
    return scaled.numerator // scaled.denominator


def check_prefix():
    # This composes the published sieve and zero exclusion. It does not
    # evaluate zeta or repeat the winding search.
    old = json.loads(source_path(PREFIX).read_text(encoding="utf-8"))
    angle_limit = F(old["angle_limit_turns"])
    require(old["height_limit"] == CUTOFF and
            old["height_limit_count_with_multiplicity"] == PREFIX_COUNT and
            F(old["sieve"]["phase_gate_turns"]) == PHASE_GATE and
            angle_limit == F("20e-9"), "published arithmetic scope")
    require(old["unresolved"] == [], "all published candidate boxes resolved")
    boxes = old["boxes"]
    methods = Counter(row[4] for row in boxes)
    require(methods == old["counts_by_method"] ==
            {"zeta": 226, "zeta_bisect": 169, "equal_counts": 312},
            "published arithmetic methods and coverage")
    keys = [(row[0], row[1]) for row in boxes]
    digest = sha256("".join(f"{k} {sign}\n" for k, sign in keys).encode("ascii")).hexdigest()
    require(keys == sorted(set(keys)) and digest == old["sieve"]["candidate_sha256"],
            "ordered published signed winding keys")
    require(Counter(str(sign) for _, sign in keys) == old["sieve"]["counts_by_sign"],
            "published signed counts")

    delta = (1 - arb(804) / 1734).acos() - (1 - arb(724) / 1734).acos()
    speed = delta / (2 * arb.pi())
    den = old["height_endpoint_denominator"]
    require(den == 2**64 and speed > 0, "positive clock and published height grid")
    for winding, sign, left, right, method, *evidence in boxes:
        signed_angle = arb(0).union(sign * ball(angle_limit))
        height = (winding - signed_angle) / speed
        require(sign in (-1, 1) and 0 < left < right < CUTOFF * den and
                arb(left) / den < height < arb(right) / den,
                f"closed angle image in the reported height box: {(winding, sign)}")
        if method == "equal_counts":
            require(len(evidence) == 2 and 0 <= evidence[0] == evidence[1] <= PREFIX_COUNT,
                    f"equal published endpoint counts: {(winding, sign)}")
        else:
            require(len(evidence) == 1 and evidence[0] > 0,
                    f"positive published line modulus: {(winding, sign)}")
    return {
        "height_limit_inclusive": CUTOFF,
        "positive_zeros_counted_with_multiplicity": PREFIX_COUNT,
        "phase_gate_turns": str(PHASE_GATE),
        "angle_limit_nanoturns": int(angle_limit * NANOTURN),
        "certificate_sha256": PREFIX[1],
        "signed_candidates_sha256": digest,
        "boxes_by_method": dict(methods),
    }


def certificate():
    ctx.prec, ctx.threads = 160, 1
    prefix = check_prefix()
    model = run_path(str(source_path(TRACE)))
    marks = model["SENDERS"] * model["RECEIVERS"]
    senders = model["SENDERS"]
    coupling = model["LAMBDA"]
    require((senders, model["RECEIVERS"], marks, coupling) == (21, 29, 609, F("5e-8")),
            "fixed 609 model")
    with redirect_stdout(sys.stderr):
        stiffness = model["matter_bounds"]()
    low_stiffness, high_stiffness = model["STIFFNESS"]
    tilt, trace, derivative = (model[name] for name in ("tilt", "at_609", "derivative"))
    angles = model["ANGLES"]
    require(0 < LOCAL[0] < angles[0] < angles[1] < LOCAL[1] < OUTER_START <
            prefix["angle_limit_nanoturns"] < model["INNER"] * NANOTURN <
            model["OUTER"] * NANOTURN < F(1, 2) * NANOTURN,
            "ordered angle domains")
    require(coupling * M_KK_GEV == 10**9, "reference energy scale")
    pi = arb.pi()
    thermal_scale = ball(coupling**2 * ENERGY_SCALE)
    phase_loss = (1 - (2 * pi * ball(PHASE_GATE)).cos()) / 2

    def penalty(angle):
        # Output has the same energy scaling as the chord comparison.
        if angle == 0:
            return arb(0)
        return -thermal_scale * (-senders * tilt(angle) * phase_loss).expm1() / (19 * senders)

    # The fixed-A input and extrapolation use the old matter proof.
    for angle, sign in zip(angles, (-1, 1), strict=True):
        require(sign * derivative(angle, trace(angle)[1], stiffness) > 0,
                f"stationary bracket face at {angle}")
    left, right = LOCAL
    edges = [left + k * (right - left) / 4 for k in range(5)]
    n = senders * marks
    local_floors = []
    for a, b in zip(edges[:-1], edges[1:], strict=True):
        _, r_a, v_a = trace(a, curvature=True)
        _, r_b, v_b = trace(b, curvature=True)
        half_change = (r_b - r_a) / 2
        variance_ceiling = (max(v_a.upper(), v_b.upper()) + n * half_change**2) * (
            n * (tilt(b) - tilt(a)) * half_change / 2).exp()
        floor = ball(low_stiffness) - (2 * pi)**2 * variance_ceiling
        require(floor > ball(LOCAL_CURVATURE), f"local curvature on [{a},{b}]")
        local_floors.append(lower_tick(floor, 10**9))

    # With angle in nanoturns and energy multiplied by 10^18, the second
    # derivative is unchanged and the energy penalty's slope is 10^9 L.
    slope_bound = 2 * pi * ball(coupling) * phase_loss * NANOTURN / 19
    local_loss = slope_bound**2 / (2 * ball(LOCAL_CURVATURE))
    local_margin = penalty(angles[0]) - local_loss
    require(local_margin > ball(GAP_SCALED), "uniform local energy margin")

    def log_trace(angle):
        if angle == 0:
            return arb(0)
        return trace(angle, curvature=(angle in edges))[0]

    trial_angle = sum(angles) / 2
    trial = ball(high_stiffness) * ball(trial_angle)**2 / 2 - thermal_scale * log_trace(trial_angle)
    trial_upper = endpoint(trial.upper())
    require(2 / ball(coupling) * (pi * ball(OUTER_START / NANOTURN))**3 / 6 <
            ball(CHORD_ERROR), "uniform sine-chord error")

    cells = []

    def exclude(a, b, depth=0):
        # Select exact upper endpoints of both log trace balls. Their affine
        # interpolant plus the sine error stays an upper bound over the cell.
        ka = endpoint((thermal_scale * log_trace(a)).upper())
        kb = endpoint((thermal_scale * log_trace(b)).upper())
        slope = (kb - ka) / (b - a)
        vertex = max(a, min(b, slope / low_stiffness))
        thermal_error = coupling**2 * ENERGY_SCALE * CHORD_ERROR
        quadratic_min = low_stiffness * vertex**2 / 2 - (ka + slope * (vertex - a))
        chord_margin = quadratic_min - thermal_error - trial_upper
        phase_floor = endpoint(penalty(a).lower())
        margin = chord_margin + phase_floor
        if margin > GAP_SCALED:
            ticks = 10**15
            cells.append({
                "angle_nanoturns": [str(a), str(b)],
                "depth": depth,
                "chord_minus_trial_lower_tick": (chord_margin * ticks).__floor__(),
                "phase_lower_tick": (phase_floor * ticks).__floor__(),
                "combined_minus_trial_lower_tick": (margin * ticks).__floor__(),
            })
            return
        require(depth < 8, f"energy exclusion unresolved on [{a},{b}]")
        mid = (a + b) / 2
        exclude(a, mid, depth + 1)
        exclude(mid, b, depth + 1)

    for sequence in EDGES:
        cuts = tuple(map(F, sequence))
        for a, b in zip(cuts[:-1], cuts[1:], strict=True):
            exclude(a, b)

    # Check the first point of the increasing region without a phase penalty.
    boundary_lower = (ball(low_stiffness) * ball(OUTER_START)**2 / 2
                      - thermal_scale * log_trace(OUTER_START))
    boundary_gap = boundary_lower - trial.upper()
    require(boundary_gap > ball(GAP_SCALED), "absolute difference at 17.25 nanoturns")
    require(-trial.upper() > ball(GAP_SCALED), "nonnegative far energy versus negative trial")
    # matter_bounds verifies near positive slope through INNER, positive
    # intermediate curvature with matching slope and far energy positivity.
    ticks = 10**15
    return {
        "arithmetic_input": prefix,
        "wall_model": {"marks_per_source_and_receiver": marks, "sources": senders,
                       "receivers": model["RECEIVERS"], "lambda": "5e-8",
                       "primes_and_weights": [[2, "1/2"], [3, "1/2"]],
                       "reference_kk_scale_GeV": M_KK_GEV},
        "arb_precision_bits": ctx.prec,
        "threshold": {"dimensionless_strict_lower": "1.1257436e-21",
                      "GeV4_strict_lower": str(GAP * M_KK_GEV**4)},
        "energy_scale": ENERGY_SCALE,
        "ticks_per_scaled_energy_unit": ticks,
        "trial": {"angle_nanoturns": str(trial_angle),
                  "energy_upper_tick": (trial_upper * ticks).__ceil__()},
        "local": {"angle_nanoturns": [str(a) for a in LOCAL],
                  "stationary_bracket_nanoturns": [str(a) for a in angles],
                  "curvature_lower_ticks_1e9": local_floors,
                  "B_at_bracket_left_lower_tick": lower_tick(penalty(angles[0]), ticks),
                  "square_completion_loss_upper_tick":
                      (endpoint(local_loss.upper()) * ticks).__ceil__(),
                  "margin_lower_tick": lower_tick(local_margin, ticks)},
        "initial_chord_cells": sum(len(seq) - 1 for seq in EDGES),
        "exterior_closed_cells": cells,
        "boundary_17_25_minus_trial_lower_tick": lower_tick(boundary_gap, ticks),
        "far_zone_starts_turns": str(model["OUTER"]),
        "nonnegative_far_zone_minus_trial_lower_tick": lower_tick(-trial.upper(), ticks),
    }


def make_plot(data, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    stem = "combined_minus_trial_lower_tick"
    tau = data["ticks_per_scaled_energy_unit"]
    threshold = float(GAP_SCALED)
    fig, (wide, zoom) = plt.subplots(2, 1, figsize=(8.5, 6.5), layout="constrained")
    for panel in (wide, zoom):
        for i, cell in enumerate(data["exterior_closed_cells"]):
            a, b = [float(F(v)) for v in cell["angle_nanoturns"]]
            panel.hlines(cell[stem] / tau, a, b, colors="#166a9a", linewidth=2.2,
                         label="Closed-cell bound relative to trial" if i == 0 else None)
        a, b = [float(F(v)) for v in data["local"]["angle_nanoturns"]]
        panel.hlines(data["local"]["margin_lower_tick"] / tau, a, b,
                     colors="#226b45", linewidth=4, label="Local bound relative to continuous minimum")
        panel.axhline(threshold, color="#923221", linestyle="--", linewidth=1.0,
                      label="Uniform strict bound")
        panel.set_ylabel(r"Energy gap bound  ($10^{-18} M_{\mathrm{KK}}^4$)")
        panel.grid(axis="y", color="#e4e7eb", linewidth=0.8)
        panel.set_axisbelow(True)

    wide.set_title("Fixed-connection 609 model · all positive ζ zeros through height $10^{10}$",
                   loc="left", fontsize=12, fontweight="bold")
    wide.set_xlim(0, 17.5)
    wide.set_yscale("log")
    wide.set_ylim(0.00085, 80)
    wide.legend(loc="upper center", fontsize=8, frameon=False)
    zoom.set_yscale("log")
    zoom.set_xlim(6.70, 7.12)
    zoom.set_ylim(0.001, 0.12)
    zoom.set_xlabel("Absolute short-line angle (nanoturns)")
    zoom.set_title("Local interval and adjacent closed cells", loc="left", fontsize=10)
    fig.savefig(output, dpi=180)
    plt.close(fig)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path, help="verify the published JSON certificate")
    parser.add_argument("--plot", type=Path, help="write the certificate figure using matplotlib")
    args = parser.parse_args()
    result = certificate()
    if args.compare is not None:
        require(result == json.loads(args.compare.read_text(encoding="utf-8")),
                "published certificate differs from Arb replay")
    if args.plot is not None:
        make_plot(result, args.plot)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
