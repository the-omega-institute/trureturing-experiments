"""Replay the independent order-15 checks for the fixed Pell laboratory."""

import argparse
import json
import os
from pathlib import Path
from runpy import run_path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
helpers = run_path(str(HERE.parent / "twelfth-order/replay.py"))
read_json = helpers["read_json"]
digest = helpers["digest"]
require = helpers["require"]
COEFFICIENT = "1085256269027/68719476736"
NATIVE_PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"


def encode(value):
    return json.dumps(value, indent=2, sort_keys=True) + "\n"


def check_inputs(archive, history, sources):
    for directory in sources.values():
        inputs = directory / "inputs"
        manifest = read_json(inputs / "manifest.json")
        records = (dict(pin, snapshot=name) for name, pin in manifest.items()) if isinstance(
            manifest, dict) else manifest
        for pin in records:
            snapshot = inputs / pin["snapshot"]
            original = archive / Path(pin["source"]).relative_to(history)
            require(snapshot.stat().st_size == pin["bytes"]
                    and digest(snapshot) == pin["sha256"] == digest(original),
                    f"Input differs for {snapshot}")


def approved_reviews(archive, index, lower, upper):
    reviews = {}
    history = Path(index["historical_evidence_root"])
    for label, relative in index["review_attempts"].items():
        attempt = archive / relative
        status = read_json(attempt / "status.json")
        conclusion = read_json(attempt / "result.json")["conclusion"]
        require(status["stage"] == "review" and status["status"] == "COMPLETE"
                and status["carrier_exit"] == 0
                and status["verdict"] == conclusion["verdict"] == "approve"
                and (attempt / "completion.sentinel").is_file()
                and (attempt / "carrier.exit").read_bytes() == b"0\n"
                and Path(status["work_target"]).relative_to(history) == Path(index["sources"][label]),
                f"Approval differs for {label}")
        reviews[label] = conclusion

    low = reviews["lower"]
    high = reviews["upper"]
    positive = high["positive_attachment"]
    witness = upper["native_witness"]
    require(low["native_pin"] == positive["native_pin"] == witness["native_pin"] == NATIVE_PIN
            and low["P14_low_to_high"] == lower["P14_low_to_high"]
            and low["degree15"]["centered_groups"] == lower["degree15_centered_groups"]
            and low["degree15"]["minimum"] == witness["coefficient"] == COEFFICIENT
            and low["phase_center_orders_3_to_7"] == lower["phase_center_orders_3_to_7"]
            == high["phase"]["target_coefficients_degrees_3_through_7"]
            and high["phase"]["mesh_exponents_in_tuning_order"] == upper["exponents"]["mesh_exponents"]
            and high["phase"]["uniform_miss"] == "O(eta^(241/32)) = o(eta^(15/2))"
            and high["loss"]["finite_upper_witness"]
            == f"P14(eta) + ({COEFFICIENT})*eta^15 + O(eta^(241/16))"
            and low["fixed_retention_global_crossing"] == high["loss"]["fixed_retention_global_crossing"]
            == "open", "Reviewed estimates differ from the replay")
    for approved, replayed in (
        ("chronological_addresses", "addresses"),
        ("rows", "rows"),
        ("minimizing_last_fourteen_rows", "minimizing_suffix"),
        ("sides", "sides"),
        ("centers", "centers"),
        ("signed_lag_including_entering_row_0", "lag_including_entering_0"),
    ):
        require(positive[approved] == witness[replayed], f"Reviewed attachment differs at {approved}")
    require(positive["native_product"] == "I" and positive["reader_pullback"] == "+B",
            "Reviewed product or reader pullback differs")
    return sorted(reviews)


def replay(output, archive, index, model, full):
    sources = {label: archive / name for label, name in index["sources"].items()}
    check_inputs(archive, Path(index["historical_evidence_root"]), sources)
    history = Path(index["historical_evidence_root"])
    runs = output / "runs"
    runs.mkdir()

    def relocate(arg):
        path = Path(arg)
        return str(archive / path.relative_to(history)) if path.is_absolute() else arg

    def run(name, historical_command, historical_streams, inputs, symbolic=False):
        command = read_json(historical_command)
        cwd = Path(relocate(command["cwd"]))
        argv = [sys.executable, *map(relocate, command["argv"][1:])]
        script = cwd / argv[2]
        expected_script = command.get("checker_sha256", command.get("script_sha256"))
        expected_manifest = next(command[key] for key in (
            "inputs_manifest_sha256", "input_manifest_sha256", "manifest_sha256",
        ) if key in command)
        require(digest(script) == expected_script
                and digest(cwd / "inputs/manifest.json") == expected_manifest,
                f"Historical command pins differ for {name}")
        env = {"LC_ALL": "C", "PATH": os.defpath, "PYTHONHASHSEED": "0", "TMPDIR": str(runs)}
        if symbolic and "PYTHONPATH" in os.environ:
            env["PYTHONPATH"] = os.pathsep.join(str(Path(path).resolve())
                                               for path in os.environ["PYTHONPATH"].split(os.pathsep))
        receipt = runs / name
        receipt.mkdir()
        (receipt / "command.json").write_text(encode({
            "argv": argv, "cwd": str(cwd), "environment": env,
            "historical_command": str(historical_command), "python_version": sys.version,
            "input_sha256": {str(path): digest(path) for path in [script, *inputs]},
        }))
        with (receipt / "stdout").open("wb") as stdout, (receipt / "stderr").open("wb") as stderr:
            code = subprocess.run(argv, cwd=cwd, env=env, stdin=subprocess.DEVNULL,
                                  stdout=stdout, stderr=stderr).returncode
        (receipt / "exit").write_text(f"{code}\n")
        require(code == 0, f"{name} exited {code}. See {receipt / 'stderr'}")
        for stream, original in zip(("stdout", "stderr", "exit"), historical_streams, strict=True):
            require((receipt / stream).read_bytes() == original.read_bytes(),
                    f"{name} {stream} differs from the historical receipt")
        return read_json(receipt / "stdout")

    lower_source, upper_source, phase_source, matched_source = (
        sources[key] for key in ("lower", "upper", "phase", "matched")
    )
    lower_receipt = lower_source / "runs/exact"
    upper_receipt = upper_source / "receipts/verified"
    phase_receipt = phase_source / "runs"
    lower = run("r600-lower", lower_receipt / "invocation.json",
                [lower_receipt / name for name in ("stdout.json", "stderr", "exit")],
                sorted((lower_source / "inputs").iterdir()))
    upper = run("r600-upper", upper_receipt / "command.json",
                [upper_receipt / name for name in ("stdout", "stderr", "exit")],
                sorted(path for path in (upper_source / "inputs").rglob("*") if path.is_file()))
    phase_streams = [phase_receipt / f"audit.{ext}" for ext in ("stdout.json", "stderr", "exit")]
    independent_phase = upper_source / "receipts/r599-phase-replay"
    for name, original in zip(("stdout", "stderr", "exit"), phase_streams, strict=True):
        require((independent_phase / name).read_bytes() == original.read_bytes(),
                f"R600 replay differs from the original R599 phase {name}")
    run("r599-phase", phase_receipt / "audit.command.json", phase_streams,
        sorted(path for path in (phase_source / "inputs").rglob("*") if path.is_file()))

    matched_receipt = matched_source / "verified-run"
    matched_streams = [matched_receipt / name for name in ("stdout.json", "stderr", "exit")]
    matched = read_json(matched_streams[0])
    if full:
        from importlib.metadata import version
        require(version("sympy") == "1.14.0" and version("mpmath") == "1.3.0",
                "Full replay uses SymPy 1.14.0 and mpmath 1.3.0")
        matched = run("r599-matched", matched_receipt / "invocation.json", matched_streams,
                      sorted(path for path in (matched_source / "inputs").rglob("*") if path.is_file()),
                      symbolic=True)

    witness = upper["native_witness"]
    best = lower["degree15_centered_groups"][0]
    require(matched["degree15_minimum"] == best["value"] == COEFFICIENT
            and matched["native_pin"] == NATIVE_PIN
            and matched["P14_low_to_high"] == lower["P14_low_to_high"]
            and matched["phase_center_orders_3_to_7"] == lower["phase_center_orders_3_to_7"]
            and matched["degree15_strict_gap"] == lower["degree15_strict_gap"]
            and matched["degree15_minimizing_fourteen_row_endings"] == best["endings"]
            and {rows: jet["degree15_in_Z"] for rows, jet in matched["all_fourteen_row_jets"].items()}
            == lower["degree15_in_Z"], "The two exact order-15 tables differ")

    native_path = matched_source / "inputs/native.py"
    helpers["compare_model"](model, native_path)
    native = run_path(str(native_path))
    require(native["PIN"] == NATIVE_PIN and len(native["GATES"]) == 64, "Native alphabet differs")
    native["exact_chart"]()
    suffix = witness["minimizing_suffix"]
    product, rows = native["word_trace"](witness["addresses"])
    pullback = native["conjugate"](native["transpose"](product), native["READER"])
    require(product == native["I"] and pullback == native["READER"]
            and rows == witness["rows"] and rows[-14:] == suffix and suffix in best["endings"]
            and native["lag"]("0" + rows) == witness["lag_including_entering_0"],
            "Native trace or positive reader pullback differs")
    selected, = [entry for entry in matched["native_attachments"][suffix]["shortest_attachments"]
                 if entry["addresses"] == witness["addresses"]]
    for field in ("rows", "product", "reader_pullback", "sides", "centers"):
        require(selected[field] == witness[field], f"Archived native attachment differs at {field}")
    require(selected["lag_including_incoming_row_0"] == witness["lag_including_entering_0"],
            "Archived native lag differs")
    return {
        "approved_reviews": approved_reviews(archive, index, lower, upper),
        "coefficient": COEFFICIENT,
        "P14_low_to_high": lower["P14_low_to_high"],
        "lower_jet_count": len(lower["degree15_in_Z"]),
        "minimizing_suffixes": best["endings"],
        "lower_error": "O(eta^16)",
        "upper_phase_error": "O(eta^(241/32))",
        "upper_loss_error": "O(eta^(241/16))",
        "native_attachment": witness,
        "shared_model_matches_pinned_native_sources": True,
        "global_fixed_retention_crossing": "open",
        "finite_attainment": "open",
        "replays": sorted(path.name for path in runs.iterdir()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for originals and fresh receipts")
    parser.add_argument("--full", action="store_true", help="also rerun the R599 symbolic jet")
    args = parser.parse_args()
    require(__debug__, "Run with assertions enabled")
    output = args.output.resolve()
    index = read_json(HERE / "inputs.json")
    model = HERE / index["shared_model"]["path"]
    require(digest(model) == index["shared_model"]["sha256"], "Shared model hash differs")
    for pin in index["proof_dependencies"].values():
        file = HERE / pin["path"]
        require(file.stat().st_size == pin["bytes"] and digest(file) == pin["sha256"],
                f"Proof dependency differs at {file}")
    output.mkdir(parents=True)
    archive = output / "originals"
    helpers["unpack_archive"](archive, index, HERE / "originals.zip")
    summary = replay(output, archive, index, model, args.full)
    summary["original_members"] = len(index["members"])
    (output / "summary.json").write_text(encode(summary))
    print(encode(summary), end="")


if __name__ == "__main__":
    main()
