"""Certify the 28 actual zeros and score the published enriched forecast."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys
from tempfile import TemporaryDirectory

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
STEM = "ch39-raw-mirror-enriched-4194305"
COMMIT = "7fb1de0798c9a4b048dfa60f117207b254418b88"
FORECAST_DIGEST = "812e148593ed6b3d05ee68d60999e7579e344e68a4c9c9b3d511e7fec8b0a7c8"
SCORER_DIGEST = "c69ebf5fc58bde0087a5aaea44fbbb773c1272e120a0bed6e065da05fdeddfcb"
MODEL_DIGEST = "989efb6e4f17c22319f5d5aba16c29bb705200549c639d4aa939b0bc539564c6"
LABELS = ("gauge", "F1", "joint")


def checked_bytes(path, expected):
    data = path.read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"Published SHA-256 mismatch for {path.name}")
    return data


def bundle_model(frozen, sources):
    digest = sha256()
    for suffix in frozen["PINNED_READOUT_SOURCES"]:
        name = f"ch39-{suffix}.py"
        content = (HERE / name).read_bytes()
        digest.update(name.encode("ascii") + b"\0" + sha256(content).digest())
        (sources / name).write_bytes(content)
    if digest.hexdigest() != MODEL_DIGEST:
        raise ValueError("Bundled readout does not match the published model")


def bounds(value, scale):
    scaled = value*scale
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def certify_zero(n, frozen):
    height_scale = frozen["HEIGHT_SCALE"]
    zero = acb.zeta_zero(n)
    assert zero.real == arb(1)/2
    height = zero.imag
    word, margin = frozen["round_half_up"](height*height_scale)
    ticks = [2*word-1, 2*word+1]
    left, right = (arb(tick)/(2*height_scale) for tick in ticks)
    assert left < height < right

    counts = [int(t.zeta_nzeros().unique_fmpz()) for t in (left, right)]
    assert counts == [n-1, n]
    z = []
    log_pi = arb.pi().log()
    for t in (left, right):
        value = acb(arb(1)/2, t).zeta() * acb(0, frozen["theta"](t, log_pi)).exp()
        assert value.imag.contains(0)
        z.append(value.real)
    assert z[0] < 0 < z[1] or z[1] < 0 < z[0]
    return height, {
        "word": word,
        "cut_ticks_2^-41": ticks,
        "strip_counts": counts,
        "hardy_Z_signs": [1 if value > 0 else -1 for value in z],
        "hardy_Z_e24": [bounds(value, 10**24) for value in z],
        "height_ticks_2^-100": bounds(height, 2**100),
        "rounding_margin_lower_e12_height_ticks": bounds(margin, 10**12)[0],
    }


def phase_evidence(height, word, forecast, frozen):
    turn_scale, height_scale = frozen["TURN_SCALE"], frozen["HEIGHT_SCALE"]
    slopes = [rate/(2*arb.pi()) for rate in frozen["angular_slopes"]()]
    centers = forecast["X_center_turn_ticks"]
    axes, distances, ticks = [], [], []
    for slope, x in zip(slopes, centers, strict=True):
        unwrapped = slope*height
        winding = frozen["unique_floor"](unwrapped)
        axes.append(bounds(unwrapped-winding, 10**12))

        offset = unwrapped-arb(x)/turn_scale
        nearest, _ = frozen["round_half_up"](offset)
        distances.append(bounds(abs(offset-nearest), 10**12))

        tick, _ = frozen["round_half_up"](slope*word*turn_scale/height_scale)
        ticks.append(tick % turn_scale)

    center = [max(axis[i] for axis in distances) for i in (0, 1)]
    # X is the torus L-infinity ball of radius 3/2^25 about its center.
    assert all(hi-lo == 3 for lo, hi in forecast["X_interval_numerators_over_2_pow_24"])
    radius_floor, radius_ceil = bounds(3*arb(10**12)/2**25, 1)
    box = [max(0, center[0]-radius_ceil), max(0, center[1]-radius_floor)]
    inside = True if center[1] <= radius_floor else False if box[0] > 0 else None
    return {
        "phase_turns_e12": axes,
        "X_axis_distances_turns_e12": distances,
        "X_center_distance_turns_e12": center,
        "X_box_distance_turns_e12": box,
        "inside_X": inside,
        "cell_center_turn_ticks": ticks,
        "cell_center_X_distance_ticks": frozen["torus_distance"](ticks),
    }


def phase_summary(rows, forecast, frozen):
    actual = {row["n"]: row["phase"] for row in rows}
    predicted = {row["n"]: row["predictions"] for row in forecast["rows"]}
    groups = {}
    for name, ns in frozen["groups_of"](forecast).items():
        certified = [actual[n]["X_center_distance_turns_e12"] for n in ns]
        distances = [actual[n]["cell_center_X_distance_ticks"] for n in ns]
        groups[name] = {
            "count": len(ns),
            "inside_X": sum(actual[n]["inside_X"] is True for n in ns),
            "outside_X": sum(actual[n]["inside_X"] is False for n in ns),
            "X_membership_unresolved": sum(actual[n]["inside_X"] is None for n in ns),
            "nearest_actual_n_by_ticks": min(ns, key=lambda n: (actual[n]["cell_center_X_distance_ticks"], n)),
            "actual_min_center_distance_turns_e12": [min(d[i] for d in certified) for i in (0, 1)],
            "actual_max_center_distance_turns_e12": [max(d[i] for d in certified) for i in (0, 1)],
            "actual_distance_range_ticks": [min(distances), max(distances)],
        }
        for mode in frozen["MODELS"]:
            before = [predicted[n][mode]["distance_ticks"] for n in ns]
            groups[name][mode] = {
                "predicted_distance_range_ticks": [min(before), max(before)],
                "actual_closer": sum(a < b for a, b in zip(distances, before, strict=True)),
                "actual_farther": sum(a > b for a, b in zip(distances, before, strict=True)),
                "same_distance": sum(a == b for a, b in zip(distances, before, strict=True)),
            }
    return groups


def replay(forecast, frozen, sources):
    readout = frozen["Readouts"](sources)
    rows = []
    for predicted in forecast["rows"]:
        n = predicted["n"]
        with ctx.workprec(192):
            height, zero = certify_zero(n, frozen)
            phase = phase_evidence(height, zero["word"], forecast, frozen)
        actual = readout.labels(zero["word"])
        predictions = {mode: {key: data[key] for key in (*LABELS, "word", "turn_ticks", "distance_ticks")}
                       for mode, data in predicted["predictions"].items()}
        rows.append({"n": n, "cohorts": predicted["cohorts"], "control": predicted["control"],
                     "zero": zero, "phase": phase, "actual": actual, "predictions": predictions})
        print(f"{n}: gauge={actual['gauge']} F1={actual['F1']} joint={actual['joint']}",
              file=sys.stderr, flush=True)

    actual_labels = {
        "format": STEM+"/actual-labels-v1", "forecast_sha256": FORECAST_DIGEST,
        "rows": [{"n": row["n"], **{key: row["actual"][key] for key in LABELS}} for row in rows],
    }
    failures = {key: [row["n"] for row in rows if row["actual"][key] is None]
                for key in ("gauge", "joint")}
    failures["F1_given_gauge_positive"] = [
        r["n"] for r in rows if r["actual"]["gauge"] == 1 and r["actual"]["F1"] is None
    ]
    return {
        "format": STEM+"/reveal-v1", "forecast_commit": COMMIT,
        "forecast_sha256": FORECAST_DIGEST, "frozen_scorer_sha256": SCORER_DIGEST,
        "gauge_source": forecast["gauge_source"], "readout_bundle_sha256": MODEL_DIGEST,
        "X_interval_numerators_over_2_pow_24": forecast["X_interval_numerators_over_2_pow_24"],
        "X_center_turn_ticks": forecast["X_center_turn_ticks"],
        "reference": forecast["reference"], "feedback": forecast["feedback"],
        "actual_labels": actual_labels, "truth_failures": failures, "rows": rows,
        "scores": frozen["score"](forecast, FORECAST_DIGEST, actual_labels),
        "phase_summary": phase_summary(rows, forecast, frozen),
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", required=True, type=Path,
                        help="an existing project cache directory for the verified model bundle")
    args = parser.parse_args()
    forecast = json.loads(checked_bytes(HERE / f"{STEM}-forecast.json", FORECAST_DIGEST))
    scorer_path = HERE / f"{STEM}-forecast.py"
    checked_bytes(scorer_path, SCORER_DIGEST)
    frozen = run_path(str(scorer_path))
    with TemporaryDirectory(dir=args.scratch, prefix=STEM+"-reveal-") as scratch:
        sources = Path(scratch)
        bundle_model(frozen, sources)
        result = replay(forecast, frozen, sources)
    sys.stdout.buffer.write(frozen["canonical"](result))


if __name__ == "__main__":
    main()
