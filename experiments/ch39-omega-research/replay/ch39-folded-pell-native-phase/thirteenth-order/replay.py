"""Replay exactly preserved thirteenth-order checks from the Chapter 39 download."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path
from shlex import split
from shutil import copytree
import subprocess
import sys

HERE = Path(__file__).resolve().parent
recipes = run_path(str(HERE.parent / "twelfth-order/replay.py"))
require = recipes["require"]
read_json = recipes["read_json"]
digest = recipes["digest"]


def write_json(path, value):
    path.write_text(json.dumps(value, sort_keys=True, indent=2) + "\n")


def replay_command(runs, name, command_path, argv, cwd, inputs, streams, env):
    receipt = runs / name
    receipt.mkdir()
    write_json(receipt / "command.json", {
        "argv": argv, "cwd": str(cwd), "environment": env,
        "historical_command": str(command_path),
        "inputs_sha256": {str(path): digest(path) for path in inputs},
    })
    with (receipt / "stdout").open("wb") as out, (receipt / "stderr").open("wb") as err:
        code = subprocess.run(argv, cwd=cwd, env=env, stdin=subprocess.DEVNULL,
                              stdout=out, stderr=err).returncode
    (receipt / "exit").write_text(f"{code}\n")
    require(code == 0, f"{name} exited {code}, see {receipt / 'stderr'}")
    for filename, expected in zip(("stdout", "stderr", "exit"), streams, strict=True):
        require((receipt / filename).read_bytes() == expected.read_bytes(),
                f"{name} {filename} differs")
    return read_json(receipt / "stdout")


def replay(output, archive, index, model, root_jet):
    runs = output / "runs"
    runs.mkdir()
    history = Path(index["historical_evidence_root"])
    proposal, lower, upper = (archive / index["sources"][key]
                              for key in ("proposal", "lower", "upper"))
    env = {"LC_ALL": "C", "PATH": os.defpath, "TMPDIR": str(runs)}

    def relocate(value):
        path = Path(value)
        return str(archive / path.relative_to(history)) if path.is_absolute() else value

    def reviewed_run(name, original, scratch, command_path, inputs):
        command = read_json(command_path)
        argv = [sys.executable, *map(relocate, command["argv"][1:])]
        return replay_command(runs, name, command_path, argv, scratch, inputs,
                              [original / p for p in ("stdout.json", "stderr", "exit")], env)

    # Relocate the lower verifier's original input and subprocess references in a scratch copy.
    # Keep the archived originals byte-for-byte unchanged.
    lower_scratch = copytree(lower, output / "lower")
    lower_index = lower_scratch / "inputs/index.json"
    items = read_json(lower_index)
    for item in items.values():
        item["source"] = relocate(item["source"])
    write_json(lower_index, items)
    lower_run = lower / "runs/independent"
    lower_command = read_json(lower_run / "command.json")
    for name, expected in lower_command["sha256"].items():
        require(digest(lower / relocate(name)) == expected, name)
    write_json(lower_scratch / "runs/independent/command.json", {
        **lower_command, "cwd": str(lower_scratch),
        "argv": [sys.executable, *map(relocate, lower_command["argv"][1:])],
        "sha256": {relocate(name): pin for name, pin in lower_command["sha256"].items()},
    })
    verified = lower / "runs/verification"
    lower_inputs = [lower_scratch / "REVIEW.md", *sorted((lower_scratch / "inputs").iterdir()),
                    *sorted((lower_scratch / "runs/independent").iterdir()),
                    verified / "verify.input.py", *(Path(item["source"]) for item in items.values())]
    verification = reviewed_run("r597-lower-verification", verified, lower_scratch,
                                verified / "command.json", lower_inputs)
    lower_result = reviewed_run("r597-lower", lower_run, lower, lower_run / "command.json",
                                [lower / relocate(name) for name in lower_command["sha256"]])

    upper_run = upper / "replay-2"
    upper_inputs = [upper_run / "inputs.json"]
    for item in read_json(upper_run / "inputs.json").values():
        path = upper / item["snapshot"]
        require(digest(path) == item["sha256"] == digest(Path(relocate(item["original"]))), str(path))
        upper_inputs.append(path)
    upper_result = reviewed_run("r597-upper", upper_run, upper, upper_run / "command.json", upper_inputs)
    repeat = upper / "replay-repeat"
    for path in ("stdout.json", "stderr", "exit"):
        require((repeat / path).read_bytes() == (upper_run / path).read_bytes(), path)

    root_command = proposal / "truncated.argv"
    root_argv = split(root_command.read_text())
    require(root_argv[:4] == ["env", "PYTHONPATH=/tmp/tt-fourth-sympy", "/usr/bin/python3", "-B"],
            "Root invocation differs")
    root_inputs = [Path(relocate(arg)) for arg in root_argv[4:]]
    root_result = read_json(proposal / "truncated.stdout")
    for path in root_inputs[1:]:
        require(digest(path) == root_result["input_sha256"][path.name], str(path))
    recipes["compare_model"](model, root_inputs[-1])
    if root_jet:
        import sympy
        from importlib.metadata import version

        require(sympy.__version__ == "1.14.0" and version("mpmath") == "1.3.0",
                "The root jet uses SymPy 1.14.0 and mpmath 1.3.0")
        root_env = dict(env)
        if "PYTHONPATH" in os.environ:
            root_env["PYTHONPATH"] = os.environ["PYTHONPATH"]
        root_result = replay_command(runs, "root-jet", root_command,
                                     [sys.executable, "-B", *map(str, root_inputs)], proposal,
                                     root_inputs, [proposal / f"truncated.{ext}" for ext in
                                                   ("stdout", "stderr", "exit")], root_env)
    table = lower_result["twelve_rows"]
    require(table["at_optimal_phase"] == {rows: record["at_twelfth_order_phase_minimum"]
                                          for rows, record in root_result["tails"].items()},
            "The twelve exact coefficients disagree")
    require(table["minimum"] == root_result["minimum_candidate"] == "173804898101/34359738368"
            and table["minimizers"] == root_result["minimizing_tails"], "Degree-thirteen minimum differs")
    require(verification["rational_jets_verified_through_degree_13"] == len(table["at_optimal_phase"]),
            "Lower verification counted a different set of suffixes")
    return {
        "coefficient": table["minimum"],
        "minimizing_suffixes": table["minimizers"],
        "strict_gap": table["strict_gap"],
        "shared_model_matches_pinned_native_sources": True,
        "lower_jet_count": verification["rational_jets_verified_through_degree_13"],
        "upper_count_switch_cases": len(upper_result["center_switch_rules"]),
        "upper_chronological_samples": len(upper_result["phase_replays"]),
        "root_jet_replayed": root_jet,
        "replays": sorted(path.name for path in runs.iterdir()),
        "fresh_receipts": "byte-identical stdout, stderr and exit",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for originals and fresh receipts")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--archive-only", action="store_true", help="verify and extract the original evidence")
    mode.add_argument("--root-jet", action="store_true", help="also replay the symbolic root derivation")
    args = parser.parse_args()
    require(__debug__, "Run with assertions enabled")
    output = args.output.resolve()
    index = read_json(HERE / "inputs.json")
    model = HERE / index["shared_model"]["path"]
    require(digest(model) == index["shared_model"]["sha256"], "Shared model hash differs")
    archive = output / "originals"
    archive.mkdir(parents=True)
    # Reuse the shared archive format while resolving this experiment's document directory.
    unpack = recipes["unpack"]
    unpack.__globals__["HERE"] = HERE
    unpack(archive, index)

    summary = {"original_members": len(index["members"]), "original_archive_verified": True}
    for label, path in index["review_attempts"].items():
        attempt = archive / path
        status = read_json(attempt / "status.json")
        require(status["status"] == "COMPLETE" and status["verdict"] == "approve"
                and status["carrier_exit"] == 0 and (attempt / "carrier.exit").read_bytes() == b"0\n"
                and read_json(attempt / "result.json")["conclusion"]["verdict"] == "approve",
                f"Review receipt differs: {label}")
    summary["approved_reviews"] = sorted(index["review_attempts"])
    if not args.archive_only:
        summary.update(replay(output, archive, index, model, args.root_jet))
    write_json(output / "summary.json", summary)
    print(json.dumps(summary, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
