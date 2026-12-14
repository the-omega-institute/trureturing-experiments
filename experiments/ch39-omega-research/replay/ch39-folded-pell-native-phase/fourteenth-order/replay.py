"""Replay the approved fourteenth-order arithmetic with the pinned Pell model."""

import argparse
import json
import os
from pathlib import Path
from runpy import run_path
from shlex import split
import subprocess
import sys

HERE = Path(__file__).resolve().parent
recipes = run_path(str(HERE.parent / "twelfth-order/replay.py"))
require = recipes["require"]
read_json = recipes["read_json"]
digest = recipes["digest"]
COEFFICIENT = "4882184322501/549755813888"
NATIVE_PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"


def encode(record):
    return json.dumps(record, indent=2, sort_keys=True) + "\n"


def check_reviews(archive, index, lower, upper):
    conclusions = {}
    for label, path in index["review_attempts"].items():
        attempt = archive / path
        status = read_json(attempt / "status.json")
        result = read_json(attempt / "result.json")["conclusion"]
        require(status["stage"] == "review" and status["status"] == "COMPLETE"
                and status["carrier_exit"] == 0
                and (attempt / "carrier.exit").read_bytes() == b"0\n"
                and (attempt / "completion.sentinel").is_file()
                and status["verdict"] == result["verdict"] == "approve",
                f"Incomplete approval for {label}")
        require(Path(status["work_target"]).relative_to(index["historical_evidence_root"])
                == Path(index["sources"][label]), f"Approval target differs for {label}")
        require(Path(result["evidence"]["review"]).relative_to(index["historical_evidence_root"])
                == Path(index["sources"][label]) / "REVIEW.md", f"Wrong review for {label}")
        conclusions[label] = result

    low, high = conclusions["lower"], conclusions["upper"]
    require(low["degree_14"]["coefficient"] == COEFFICIENT
            and low["fixed_model"]["native_alphabet"] == f"64 gates at {NATIVE_PIN}"
            and low["fixed_model"]["shared_retention"] == "1-eta"
            and low["matched_prefix_transfer"]["fixed_suffix_length"] == 13
            and low["claim"]["P13_coefficients_low_to_high"] == lower["P13_low_to_high"],
            "Lower approval differs from the rational replay")
    require(high["conditional_upper_loss"]["attached_coefficient"] == COEFFICIENT
            and high["conditional_upper_loss"]["global_fixed_retention_crossing"] == "open"
            and high["phase"]["span_and_mesh"]["middle"]["positive_mesh"] == "Theta(eta^(57/8))"
            and high["native_attachment"]["reader_pullback"] == "P^T B P = +B",
            "Upper approval differs from the finite witness")
    witness = upper["native"]["attachments"][0]
    for approved, replayed in (("addresses", "addresses"), ("physical_rows", "rows"),
                               ("matched_suffix", "suffix"), ("sides", "sides"),
                               ("centers", "centers"), ("incoming_lag", "incoming_lag")):
        require(high["native_attachment"][approved] == witness[replayed], approved)
    require(upper["selected_jet"]["minimum_value_at_witness"] == COEFFICIENT
            and upper["selected_jet"]["phase_shift"] == lower["second_phase_shift"]
            and witness["suffix"] in lower["degree14_minimizers"], "Attached jet differs")
    return sorted(conclusions)


def replay(output, archive, index, model, full):
    proposal, phase, lower, upper = (archive / index["sources"][key]
                                     for key in ("proposal", "phase", "lower", "upper"))
    history = Path(index["historical_evidence_root"])
    runs = output / "runs"
    runs.mkdir()
    env = {"LC_ALL": "C", "PATH": os.defpath, "TMPDIR": str(runs)}
    symbolic_env = dict(env)
    if "PYTHONPATH" in os.environ:
        symbolic_env["PYTHONPATH"] = os.environ["PYTHONPATH"]

    def relocate(arg):
        path = Path(arg)
        return str(archive / path.relative_to(history)) if path.is_absolute() else arg

    def archive_run(name, cwd, command, historical_command, inputs, streams, environment,
                    *, interpreter_field=False):
        receipt = runs / name
        receipt.mkdir()
        argv = [sys.executable, *command]
        (receipt / "command.json").write_text(encode({
            "argv": argv, "cwd": str(cwd), "environment": environment,
            "historical_command": str(historical_command),
            "inputs_sha256": {str(path): digest(path) for path in inputs},
            "python_version": sys.version,
        }))
        with (receipt / "stdout").open("wb") as out, (receipt / "stderr").open("wb") as err:
            code = subprocess.run(argv, cwd=cwd, env=environment, stdin=subprocess.DEVNULL,
                                  stdout=out, stderr=err).returncode
        (receipt / "exit").write_text(f"{code}\n")
        require(code == 0, f"{name} exited {code}. See {receipt / 'stderr'}")
        for filename, expected in zip(("stdout", "stderr", "exit"), streams, strict=True):
            fresh = receipt / filename
            if interpreter_field and filename == "stdout":
                actual = read_json(fresh)
                historical = read_json(expected)
                require(actual["python"] == sys.version, "Wrong fresh interpreter metadata")
                actual["python"] = historical["python"]
                require(actual == historical, f"{name} arithmetic differs")
            else:
                require(fresh.read_bytes() == expected.read_bytes(), f"{name} {filename} differs")
        return read_json(receipt / "stdout")

    lower_receipt = lower / "runs/exact"
    lower_cmd = read_json(lower_receipt / "invocation.json")
    lower_inputs = lower / "inputs"
    lower_manifest = lower_inputs / "manifest.json"
    require(digest(lower_manifest) == lower_cmd["input_manifest_sha256"], "Changed lower manifest")
    for name, pin in read_json(lower_manifest).items():
        require(digest(lower_inputs / name) == pin["sha256"] == digest(Path(relocate(pin["source"]))),
                name)
    lower_script = Path(relocate(lower_cmd["argv"][-2]))
    require(digest(lower_script) == lower_cmd["audit_sha256"], "Changed lower checker")
    low = archive_run("r598-lower", lower, list(map(relocate, lower_cmd["argv"][1:])),
                      lower_receipt / "invocation.json", [lower_script, *sorted(lower_inputs.iterdir())],
                      [lower_receipt / name for name in ("stdout.json", "stderr", "exit")], env)

    for pin in read_json(upper / "input-manifest.json"):
        require(digest(upper / pin["snapshot"]) == pin["sha256"] == digest(Path(relocate(pin["path"]))),
                pin["snapshot"])
    for pin in read_json(phase / "input-manifest.json")["inputs"]:
        require(digest(Path(relocate(pin["path"]))) == pin["sha256"], pin["path"])

    command = read_json(upper / "r597-replay.command.json")
    require(digest(upper / command["argv"][2]) == command["script_sha256"], "Changed phase checker")
    phase_stdout = upper / "r597-replay.stdout"
    require(phase_stdout.read_bytes() == (phase / "audit.stdout.json").read_bytes(),
            "Original phase stdout differs from its independent replay")
    archive_run("r597-phase", upper, command["argv"][1:],
                upper / "r597-replay.command.json",
                [upper / path for path in command["argv"][2:]],
                [phase_stdout, upper / "r597-replay.stderr", upper / "r597-replay.exit"], env)

    root_command = split((proposal / "run.argv").read_text())
    require(root_command[:4] == ["env", "PYTHONPATH=/tmp/tt-fourth-sympy", "/usr/bin/python3", "-B"],
            "Root invocation differs")
    root_inputs = [Path(relocate(arg)) for arg in root_command[4:]]
    root = read_json(proposal / "run.stdout")
    for path in root_inputs[1:]:
        require(digest(path) == root["inputs"][path.name], f"Changed root input {path.name}")
    native_path = root_inputs[-1]
    native = run_path(str(native_path))
    require(native["PIN"] == NATIVE_PIN and len(native["GATES"]) == 64, "Native alphabet differs")
    recipes["compare_model"](model, native_path)
    native["exact_chart"]()
    for attachment in root["checked_native_attachments"]:
        matrix, rows = native["word_trace"](attachment["addresses_for_positive_reader"])
        require(rows == attachment["physical_rows"] and rows.endswith(attachment["minimizer"])
                and native["winning"](matrix)
                and native["lag"]("0" + rows) == attachment["incoming_lag"],
                f"Native attachment differs for {rows}")

    high = read_json(upper / "review.stdout.json")
    if full:
        from importlib.metadata import version
        require(version("sympy") == "1.14.0" and version("mpmath") == "1.3.0",
                "Full replay uses SymPy 1.14.0 and mpmath 1.3.0")
        command = read_json(upper / "review.command.json")
        require(digest(upper / command["argv"][2]) == command["script_sha256"],
                "Changed upper checker")
        high = archive_run("r598-upper", upper, command["argv"][1:],
                           upper / "review.command.json",
                           [upper / command["argv"][2],
                            *sorted(path for path in (upper / "inputs").rglob("*") if path.is_file())],
                           [upper / name for name in ("review.stdout.json", "review.stderr", "review.exit")],
                           symbolic_env, interpreter_field=True)
        root = archive_run("root-jet", proposal, ["-B", *map(str, root_inputs)],
                           proposal / "run.argv",
                           [*root_inputs, *sorted((native_path.parent / "originals").iterdir())],
                           [proposal / f"run.{ext}" for ext in ("stdout", "stderr", "exit")], symbolic_env)

    require(root["minimum"] == low["degree14_minimum"] == COEFFICIENT
            and root["minimizers"] == low["degree14_minimizers"]
            and low["degree14_optimized"] == {rows: jet["optimized"] for rows, jet in root["jets"].items()},
            "The two exact order-14 tables differ")
    return {
        "approved_reviews": check_reviews(archive, index, low, high),
        "coefficient": COEFFICIENT,
        "lower_jet_count": len(low["degree14_jets_in_Z"]),
        "minimizing_suffixes": low["degree14_minimizers"],
        "second_phase_shift": low["second_phase_shift"],
        "upper_attachment_count": len(high["native"]["attachments"]),
        "upper_phase_error": "O(eta^(57/8))",
        "upper_loss_error": "O(eta^(57/4))",
        "native_pin": NATIVE_PIN,
        "shared_model_matches_pinned_native_sources": True,
        "global_fixed_retention_crossing": "open",
        "finite_attainment": "open",
        "replays": sorted(path.name for path in runs.iterdir()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for originals and fresh receipts")
    parser.add_argument("--full", action="store_true", help="also rerun the upper and root symbolic checks")
    args = parser.parse_args()
    require(__debug__, "Run with assertions enabled")
    output = args.output.resolve()
    index = read_json(HERE / "inputs.json")
    model = HERE / index["shared_model"]["path"]
    require(digest(model) == index["shared_model"]["sha256"], "Shared model hash differs")
    output.mkdir(parents=True)
    archive = output / "originals"
    recipes["unpack_archive"](archive, index, HERE / "originals.zip")
    summary = replay(output, archive, index, model, args.full)
    summary["original_members"] = len(index["members"])
    (output / "summary.json").write_text(encode(summary))
    print(encode(summary), end="")


if __name__ == "__main__":
    main()
