"""Compare actual and smooth zero heights in the fixed raw-mirror model."""

from hashlib import sha256
import os
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
BASELINE = "b50192c2"
SOURCES = {
    "raw-mirror-amplitude-gauge-meetings": "eca61b7fc3a3ceb039d2fd76663dd72567e14bdb3d1ce7d4ebd852d2a9293db4",
    "smooth-count-gauge-control": "e53ccabf58bc339bce544cdce878c4e31757e6f1793950d8fb121b79dc2ba9b0",
}
REFERENCE = 35
MODES = ("actual", "smooth")
CHORDS = (724, 804)


def load(name):
    path = ROOT / f"ch39-{name}.py"
    assert sha256(path.read_bytes()).hexdigest() == SOURCES[name], name
    return run_path(str(path))


def certify_tower(raw, arcs, heights, smooth, number, hardy_z, slopes):
    actual, zero = heights["height_certificate"](number, hardy_z)
    control = smooth(number)
    height_error = actual-control
    assert not height_error.contains(0)
    bounds = raw["bounds"]
    spectra = {}
    for mode, height in zip(MODES, (actual, control), strict=True):
        spectra[mode] = []
        for q in raw["CHARGES"]:
            links = arcs.links(height, q, raw=True)
            spectra[mode].append(arcs.certify_levels(links, arcs.float_levels(links)))
    differences = [[a-s for a, s in zip(row_a, row_s, strict=True)]
                   for row_a, row_s in zip(*spectra.values(), strict=True)]
    absolute = [abs(v) for row in differences for v in row]
    max_motion = max(v.lower() for v in absolute).union(max(v.upper() for v in absolute))
    log32 = arb(32).log()
    logs = {mode: [[v.log()/2-log32 for v in row] for row in rows]
            for mode, rows in spectra.items()}
    log_ticks = {mode: [bounds(row) for row in rows] for mode, rows in logs.items()}
    raw["emit"]({
        "stage": "tower", "index": number, "actual_height_certificate": zero,
        "height_e12": dict(zip(MODES, bounds((actual, control)), strict=True)),
        "actual_minus_smooth_height_e12": bounds([height_error])[0],
        "actual_minus_smooth_magnetic_angles_rad_e12": bounds([s*height_error for s in slopes]),
        "actual_minus_smooth_tower_angles_rad_e12": bounds([2*s*height_error for s in slopes]),
        "inertia_at_0_and_20000": [[0, 9]]*len(raw["CHARGES"]),
        "squared_levels_e12": {mode: [bounds(row) for row in rows]
                               for mode, rows in spectra.items()},
        "actual_minus_smooth_squared_levels_e12": [bounds(row) for row in differences],
        "max_abs_squared_level_shift_e12": bounds([max_motion])[0],
        "log_thresholds_e12": log_ticks,
    })
    return dict(zip(MODES, (actual, control), strict=True)), logs, log_ticks


def gauge_case(raw, gauge, refined, feedback, point, continuation, table, has_root):
    strength = arb(1)

    def image_for(box, t):
        return feedback["parameter_image"](gauge, refined, point, table, None, None, box, t)

    outer, history = raw["constrain_roots"](gauge.window, image_for, strength, rounds=8)
    result = {"closed_window": history, "count": int(has_root)}
    if not has_root:
        assert outer is None, history
        return result

    assert outer is not None, history
    if not raw["inside_local"](outer):
        outer, localization = raw["localize"](outer, image_for, strength)
        result["localization"] = localization
    result["local_certificate"] = raw["local_certificate"](
        gauge, refined, point, continuation, table, image_for)
    endpoint, refinement = raw["constrain_roots"](outer, image_for, strength, rounds=4)
    assert endpoint is not None
    result["root"] = raw["coupling"](gauge, feedback, point, table, endpoint, strength)
    result["root_refinement"] = refinement
    return result


def reference_energy_shift(raw, gauge, refined, feedback, point,
                           reference_log_ticks, target_log_ticks, roots):
    scale, bounds = raw["SCALE"], raw["bounds"]

    def ball(ticks):
        lo, hi = ticks
        return (arb(lo)/scale).union(arb(hi)/scale)

    target = [[ball(ticks) for ticks in row] for row in target_log_ticks]
    steps = 4096
    tightened = {}
    with patch.dict(feedback["normalized_feedback"].__globals__, STEPS=steps):
        for mode in MODES:
            reference = [[ball(ticks) for ticks in row] for row in reference_log_ticks[mode]]
            table, _ = raw["threshold_table"](gauge, reference, target)
            initial = tuple(map(ball, roots[mode]["parameters_e12"]))

            def image_for(box, strength):
                return feedback["parameter_image"](
                    gauge, refined, point, table, None, None, box, strength)

            endpoint, proof = raw["constrain_roots"](initial, image_for, arb(1), rounds=4)
            assert endpoint is not None
            tightened[mode] = {
                "energy_1e15_GeV_e12": bounds([endpoint[1].exp()/scale])[0],
                "root_refinement": proof,
            }
    actual_lo, actual_hi = tightened["actual"]["energy_1e15_GeV_e12"]
    smooth_lo, smooth_hi = tightened["smooth"]["energy_1e15_GeV_e12"]
    assert actual_hi < smooth_lo
    return {
        "feedback_steps_per_segment": steps,
        "refined_roots": tightened,
        "smooth_minus_actual_reference_energy_1e15_GeV_e12": [
            smooth_lo-actual_hi, smooth_hi-actual_lo],
    }


def magnetic_endpoints(raw, heights, tower_heights, slopes):
    scanner = heights["load"]("free-reference-candidate-magnetic-index")
    free_negative, half = heights["FREE_SCHUR_NEGATIVE"], heights["HALF_DIMENSION"]
    with ctx.workprec(128):
        data = scanner["prepare"]()
        for n in raw["INDICES"]:
            for mode in MODES:
                angles = [s*tower_heights[n][mode] for s in slopes]
                lines = []
                for k in (1, 2, 3):
                    proof = scanner["certify"](data, tuple(k*a for a in angles))
                    assert proof["status"] == "invertible", (n, mode, k, proof)
                    index = proof["I"]
                    assert proof["negative"]-free_negative == index == free_negative-proof["positive"]
                    lines.append({
                        "line_power": k, "index": index,
                        "wilson_inertia_zero_negative_positive": [0, half+index, half-index],
                        "schur_gap_strict_lower_e12": proof["schur_ticks"],
                        "wilson_gap_strict_lower_e12": proof["wilson_ticks"],
                    })
                if mode == "actual":
                    assert tuple(line["index"] for line in lines) == heights["EXPECTED"][n][:3]
                raw["emit"]({"stage": "magnetic", "index": n, "target": mode, "lines": lines})


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions.")
    raw = load("raw-mirror-amplitude-gauge-meetings")
    smooth = load("smooth-count-gauge-control")["smooth"]
    heights = raw["load"]("squared-tower-five-representations")
    control = raw["load"]("uniform-square-three-meeting-energies")["checked"]
    free = control("free-reference-chiral-gauge")
    refined = control("refined-340-gauge")
    point = control("light-yukawa-magnetic-targets")
    feedback = control("light-yukawa-full-magnetic-rectangles")
    continuation = raw["load"]("all-strength-gauge-root-continuation")
    ctx.prec, ctx.threads = 160, 1
    gauge = control("one-doubled-replica-full-feedback")["fixed_table_flow"](refined, free)
    feedback["check_inputs"](gauge, point, control("flavour-symmetry-gap")["ckm"])
    model = free["same"]["load_model"]()
    hardy_z = control("four-high-magnetic-targets")["hardy_z"]
    assert gauge.charged["charges"] == raw["CHARGES"]
    assert gauge.charged["high"].overlaps(arb(raw["HEAVY_TEST"]).log()/2-arb(32).log())
    native = gauge.charged["equal"]["native"]
    inertia = native["six"]["spectrum"].__globals__["finite"]["negative_inertia"]
    arcs = raw["ArcSpectrum"](model, inertia)
    slopes = tuple(model["theta"](d)-model["theta"](244) for d in CHORDS)
    raw["emit"]({
        "stage": "inputs", "baseline": BASELINE, "source_sha256": SOURCES,
        "reference": REFERENCE, "target_copies": 12, "charge_order": raw["CHARGES"],
        "full_feedback_strength": 1, "magnetic_mass": "139/40", "magnetic_winding": 1,
        "closed_window_e12": raw["bounds"](gauge.window),
        "raw_coefficients_e12": {d: raw["bounds"](c.values()) for d, c in arcs.coefficients.items()},
    })
    tower_heights, threshold_logs, log_ticks = {}, {}, {}
    for n in (REFERENCE, *raw["INDICES"]):
        tower_heights[n], threshold_logs[n], log_ticks[n] = certify_tower(
            raw, arcs, heights, smooth, n, hardy_z, slopes)
    roots = {}
    for ref_mode in MODES:
        for target_mode in MODES:
            for n in raw["INDICES"]:
                table, threshold_proof = raw["threshold_table"](
                    gauge, threshold_logs[REFERENCE][ref_mode], threshold_logs[n][target_mode])
                has_root = n == 99596 and target_mode == "actual"
                proof = gauge_case(raw, gauge, refined, feedback, point, continuation, table, has_root)
                raw["emit"]({"stage": "gauge", "index": n, "reference": ref_mode,
                             "target": target_mode, "thresholds": threshold_proof, **proof})
                if has_root:
                    roots[ref_mode] = proof["root"]
    raw["emit"]({
        "stage": "reference_energy_shift", "index": 99596, "target": "actual",
        **reference_energy_shift(raw, gauge, refined, feedback, point,
                                 log_ticks[REFERENCE], log_ticks[99596]["actual"], roots),
    })
    magnetic_endpoints(raw, heights, tower_heights, slopes)


if __name__ == "__main__":
    main()
