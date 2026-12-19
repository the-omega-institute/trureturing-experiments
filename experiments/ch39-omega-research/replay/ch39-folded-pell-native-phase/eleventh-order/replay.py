"""Unpack original evidence and rerun the R593 and R594 mathematical checks."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path, PurePosixPath
from runpy import run_path
import subprocess
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    return json.loads(path.read_bytes())


def unpack(output, source_root):
    index = read_json(HERE / "inputs.json")
    model_pin = index["shared_model"]
    model = HERE / model_pin["path"]
    require(sha256(model.read_bytes()).hexdigest() == model_pin["sha256"], "Shared model hash")
    members = index["originals"]
    with ZipFile(HERE / "originals.zip") as archive:
        require(archive.namelist() == sorted(members), "Unexpected original archive members")
        for info in archive.infolist():
            name = info.filename
            path = PurePosixPath(name)
            require(not path.is_absolute() and ".." not in path.parts
                    and "\\" not in name and path.as_posix() == name, name)
            require(info.date_time == (1980, 1, 1, 0, 0, 0)
                    and info.create_system == 3 and info.external_attr == 0o100644 << 16, name)
            raw = archive.read(info)
            entry = members[name]
            require(len(raw) == entry["bytes"] and sha256(raw).hexdigest() == entry["sha256"], name)
            if source_root:
                require(raw == (source_root / name).read_bytes(), f"Source bytes differ for {name}")
            destination = output / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_bytes(raw)

    for display, original in index["display"].items():
        require((HERE / display).read_bytes() == (output / original).read_bytes(), display)
    return index, model


def compare_model(model_path, native_path):
    model = read_json(model_path)
    native = run_path(str(native_path))
    for field, original in (("gates_twice", "GATES"), ("frames_twice", "FRAMES")):
        matrices = tuple(tuple(tuple(Fraction(x, 2) for x in row) for row in matrix)
                         for matrix in model[field])
        require(matrices == native[original], f"Shared model differs at {field}")
    require(tuple(map(tuple, model["bell"])) == native["READER"], "Reader differs")
    require(tuple(model["seed_vector"]) == native["SEED"], "Seed differs")


def replay_check(output, name, cwd, arguments, expected, path_relocations=(), symbolic=False):
    command = [sys.executable, "-B", *map(str, arguments)]
    env = {"LC_ALL": "C", "PATH": os.defpath, "TMPDIR": str(output)}
    if symbolic and "PYTHONPATH" in os.environ:
        env["PYTHONPATH"] = os.environ["PYTHONPATH"]
    prefix = output / name
    prefix.with_suffix(".command.json").write_text(json.dumps(
        {"argv": command, "cwd": str(cwd), "environment": env}, indent=2
    ) + "\n")
    with prefix.with_suffix(".stdout").open("wb") as stdout, prefix.with_suffix(".stderr").open("wb") as stderr:
        status = subprocess.run(command, cwd=cwd, env=env, stdin=subprocess.DEVNULL,
                                stdout=stdout, stderr=stderr).returncode
    prefix.with_suffix(".exit").write_text(f"{status}\n")
    require(status == 0, f"{name} exited {status}. See {prefix.with_suffix('.stderr')}.")
    for suffix in (".stderr", ".exit"):
        require(prefix.with_suffix(suffix).read_bytes() == expected.with_suffix(suffix).read_bytes(),
                f"{name} {suffix} differs")

    actual = prefix.with_suffix(".stdout").read_bytes()
    reference = expected.with_suffix(".stdout").read_bytes()
    if path_relocations:
        payload = json.loads(actual)
        original_inputs = json.loads(reference)["inputs_sha256"]
        for old, new in path_relocations:
            require(old in original_inputs, f"Unexpected original input {old}")
            require(payload["inputs_sha256"].pop(str(new)) == original_inputs[old],
                    f"{name} input digest differs for {new}")
        require(payload["inputs_sha256"] == {}, f"{name} unexpected input paths")
        payload["inputs_sha256"] = original_inputs
        require((json.dumps(payload, sort_keys=True, indent=2) + "\n").encode() == reference,
                f"{name} stdout differs beyond input path relocation")
    else:
        require(actual == reference, f"{name} stdout differs")
    return {"exit": status, "stderr": "byte-identical",
            "stdout": "identical after input path relocation" if path_relocations else "byte-identical"}


def run(output, index, model):
    archive = output / "originals"
    proposal = (archive / index["display"]["PROOF.md"]).parent
    lower = (archive / index["display"]["REVIEW-lower.md"]).parent
    upper = (archive / index["display"]["REVIEW-upper.md"]).parent
    native_inputs = upper / "originals/r592"
    compare_model(model, native_inputs / "native.py")

    origin = read_json(proposal / "replay/jets.command.json")
    source_root = Path(origin["cwd"]).parents[1]
    lower_script, tenth = (archive / Path(arg).relative_to(source_root) for arg in origin["argv"][3:])
    native_origin = read_json(proposal / "replay/native.command.json")
    prior_native = Path(native_origin["argv"][3])
    exact = proposal / "replay/jets"
    native = proposal / "replay/native"
    jets_paths = [(path, archive / Path(path).relative_to(source_root))
                  for path in read_json(exact.with_suffix(".stdout"))["inputs_sha256"]]
    native_paths = []
    for path in read_json(native.with_suffix(".stdout"))["inputs_sha256"]:
        original = Path(path)
        relocated = (native_inputs / original.relative_to(prior_native)
                     if original.is_relative_to(prior_native)
                     else archive / original.relative_to(source_root))
        native_paths.append((path, relocated))

    commands = {}
    commands["r593-exact"] = replay_check(output, "r593-exact", proposal,
        ["verify_eleventh.py", lower_script, tenth], exact, jets_paths, symbolic=True)
    # Use the just-checked exact output as the native checker's historical input.
    commands["r593-native"] = replay_check(output, "r593-native", proposal,
        ["verify_native.py", native_inputs, exact.with_suffix(".stdout")], native, native_paths)
    commands["r594-lower"] = replay_check(output, "r594-lower", lower,
        ["audit.py"], lower / "runs/independent")
    commands["r594-upper-exact"] = replay_check(output, "r594-upper-exact", upper,
        ["exact.py"], upper / "runs/exact", symbolic=True)
    commands["r594-upper-native"] = replay_check(output, "r594-upper-native", upper,
        ["native_check.py"], upper / "runs/native")

    exact_result = read_json(output / "r593-exact.stdout")
    lower_result = read_json(output / "r594-lower.stdout")
    upper_result = read_json(output / "r594-upper-exact.stdout")
    centered = {rows: entry["at_z0"] for rows, entry in exact_result["suffixes"].items()}
    require(centered == lower_result["eleven_centered"], "R593 and R594 lower coefficients differ")
    for rows, coefficient in centered.items():
        require(upper_result["degree_11"][rows] == f"-253/8192*delta + {coefficient}",
                f"R594 upper polynomial differs for {rows}")
    return {
        "shared_model_matches_pinned_lean_sources": True,
        "replays": commands,
        "eleventh_order_coefficient": lower_result["minimum_eleventh"],
        "minimizing_ten_row_suffixes": lower_result["minimum_eleventh_suffixes"],
        "r593_native_words": len(read_json(output / "r593-native.stdout")["cases"]),
        "r594_independent_native_words": len(read_json(output / "r594-upper-native.stdout")["cases"]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for originals and fresh receipts")
    parser.add_argument("--archive-only", action="store_true")
    parser.add_argument("--source-root", type=Path, help="also compare to the original evidence tree")
    args = parser.parse_args()
    if not args.archive_only:
        require(__debug__, "Run with assertions enabled")
    output = args.output.resolve()
    output.mkdir(parents=True)
    index, model = unpack(output / "originals", args.source_root)
    result = {"original_members": len(index["originals"])}
    if not args.archive_only:
        result.update(run(output, index, model))
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
