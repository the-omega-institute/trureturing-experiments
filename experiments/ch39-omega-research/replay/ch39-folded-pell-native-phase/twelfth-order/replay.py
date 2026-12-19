"""Verify the original archive and replay the Chapter 39 twelfth-order audits."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path, PurePosixPath
from runpy import run_path
from shutil import copy2, copytree, ignore_patterns
import subprocess
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def unpack_archive(output, index, source):
    members = index["members"]
    with ZipFile(source) as archive:
        require(archive.namelist() == sorted(members), "Original archive member list differs")
        for info in archive.infolist():
            name = info.filename
            path = PurePosixPath(name)
            require(not path.is_absolute() and ".." not in path.parts
                    and "\\" not in name and path.as_posix() == name, name)
            require(info.date_time == (1980, 1, 1, 0, 0, 0)
                    and info.create_system == 3 and info.external_attr == 0o100644 << 16, name)
            raw = archive.read(info)
            pin = members[name]
            require(len(raw) == pin["bytes"] and sha256(raw).hexdigest() == pin["sha256"], name)
            destination = output / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_bytes(raw)


def unpack(output, index):
    unpack_archive(output, index, HERE / "originals.zip")
    for name, original in index["documents"].items():
        require((HERE / name).read_bytes() == (output / original).read_bytes(), name)

    for label, filename in (("phase", "source.sha256"), ("phase_review", "premises.sha256")):
        inventory = output / index["sources"][label] / filename
        for line in inventory.read_text().splitlines():
            expected, path = line.split(maxsplit=1)
            original = Path(path).relative_to(index["historical_evidence_root"])
            require(digest(output / original) == expected, path)


def compare_model(model_path, native_path):
    model = read_json(model_path)
    native = run_path(str(native_path))
    for field, original in (("gates_twice", "GATES"), ("frames_twice", "FRAMES")):
        matrices = tuple(tuple(tuple(Fraction(x, 2) for x in row) for row in matrix)
                         for matrix in model[field])
        require(matrices == native[original], f"Shared model differs at {field}")
    require(tuple(map(tuple, model["bell"])) == native["READER"], "Reader differs")
    require(tuple(model["seed_vector"]) == native["SEED"], "Seed differs")


def fresh_run(name, runs, original, command_file, stream_files, cwd, archive, history):
    command = read_json(original / command_file)

    def relocate(arg):
        path = Path(arg)
        return str(archive / path.relative_to(history)) if path.is_absolute() else arg

    argv = [sys.executable, "-B", *map(relocate, command["argv"][2:])]
    env = {"LC_ALL": "C", "PATH": os.defpath, "TMPDIR": str(runs)}
    if "PYTHONPATH" in os.environ:
        env["PYTHONPATH"] = os.environ["PYTHONPATH"]
    hashes = {}
    for name_at_source, expected in (command.get("input_sha256") or command["inputs_sha256"]).items():
        path = cwd / relocate(name_at_source)
        hashes[str(path)] = digest(path)
        require(hashes[str(path)] == expected, f"Changed checker input {path}")
    entrypoint = cwd / argv[2]
    hashes[str(entrypoint)] = digest(entrypoint)
    if "script_sha256" in command:
        require(hashes[str(entrypoint)] == command["script_sha256"], str(entrypoint))

    receipt = runs / name
    receipt.mkdir()
    record = {
        "argv": argv, "cwd": str(cwd), "environment": env,
        "historical_command": str(original / command_file), "inputs_sha256": hashes,
    }
    (receipt / "command.json").write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    with (receipt / "stdout").open("wb") as out, (receipt / "stderr").open("wb") as err:
        status = subprocess.run(argv, cwd=cwd, env=env, stdin=subprocess.DEVNULL,
                                stdout=out, stderr=err).returncode
    (receipt / "exit").write_text(f"{status}\n")
    require(status == 0, f"{name} exited {status}. See {receipt / 'stderr'}")
    expected_out, expected_err, expected_exit = [original / path for path in stream_files]
    require((receipt / "stderr").read_bytes() == expected_err.read_bytes(), f"{name} stderr differs")
    require((receipt / "exit").read_bytes() == expected_exit.read_bytes(), f"{name} exit differs")

    actual = (receipt / "stdout").read_bytes()
    expected = expected_out.read_bytes()
    comparison = "byte-identical"
    if name == "r595-exact":
        payload, reference = json.loads(actual), json.loads(expected)
        historical_hashes = reference["inputs_sha256"]
        require(payload["inputs_sha256"] == {relocate(path): checksum
                                            for path, checksum in historical_hashes.items()},
                "R595 reported input hashes differ")
        payload["inputs_sha256"] = historical_hashes
        actual = (json.dumps(payload, sort_keys=True, indent=2) + "\n").encode()
        comparison = "identical after input path relocation"
    if name == "r596-lower" and actual != expected:
        payload, reference = json.loads(actual), json.loads(expected)
        require(payload["python_version"] == sys.version.split()[0], "Invalid Python version")
        payload["python_version"] = reference["python_version"]
        actual = (json.dumps(payload, sort_keys=True, indent=2) + "\n").encode()
        comparison = "identical after Python version metadata relocation"
    require(actual == expected, f"{name} stdout differs")
    return {"exit": status, "stderr": "byte-identical", "stdout": comparison}


def replay(output, index, model, samples):
    archive = output / "originals"
    history = index["historical_evidence_root"]
    r595, lower, upper = (archive / index["sources"][name] for name in ("r595", "lower", "upper"))
    proposal_command = read_json(r595 / "runs/twelfth.command.json")
    native_path = archive / Path(proposal_command["argv"][-1]).relative_to(history)
    compare_model(model, native_path)

    runs = output / "runs"
    runs.mkdir()
    exact_upper = copytree(upper, output / "upper-exact")
    # This exact run predates the final finite-replay revision.
    copy2(exact_upper / "runs/finite-v3-replay.input.py", exact_upper / "replay.py")

    checks = {}

    def run(name, original, cwd, prefix, flat=True):
        suffix = ".stdout.json" if name == "r595-exact" else ".stdout"
        if flat:
            paths = (prefix + suffix, prefix + ".stderr", prefix + ".exit")
            command = prefix + ".command.json"
        else:
            paths = tuple(f"{prefix}/{file}" for file in ("stdout.json", "stderr", "exit"))
            command = f"{prefix}/command.json"
        checks[name] = fresh_run(name, runs, original, command, paths, cwd, archive, history)

    run("r595-exact", r595, r595, "runs/twelfth")
    run("r596-lower", lower, lower, "runs/independent", flat=False)
    run("r596-upper", upper, exact_upper, "runs/exact-final")
    run("r596-count-edges", upper, upper, "runs/count-edges")
    run("r596-archived-words", upper, upper, "runs/verified")
    if samples:
        fresh_upper = copytree(upper, output / "upper-samples",
                               ignore=ignore_patterns("finite-final-words"))
        run("r596-samples", upper, fresh_upper, "runs/finite-final")
        sample_dir = Path("runs/finite-final-words")
        expected = {sample.name: digest(sample) for sample in (upper / sample_dir).iterdir()}
        actual = {sample.name: digest(sample) for sample in (fresh_upper / sample_dir).iterdir()}
        require(actual == expected, "Fresh chronological sample words differ")

    proposal = read_json(runs / "r595-exact/stdout")
    lower_table = read_json(runs / "r596-lower/stdout")["eleven_row"]
    upper_table = read_json(runs / "r596-upper/stdout")
    optimum = lower_table["optimized_minimum"]
    minima = lower_table["minimizers"]
    require(optimum == proposal["minimum_phase_optimized_C12"], "Degree-twelve minima differ")
    require(minima == proposal["minimizing_eleven_row_suffixes"], "Minimizing suffixes differ")
    for rows, record in proposal["suffixes"].items():
        require(record["centered_at_y_star"] == lower_table["centered_constants"][rows],
                f"Degree-twelve centered value differs at {rows}")
    jet_value = next(row["degree12"] for row in upper_table["terminal_jet"]
                     if row["H"] == proposal["optimum_H"])
    require(jet_value == optimum, "Independent upper jet optimum differs")
    return {
        "replays": checks,
        "shared_model_matches_pinned_lean_sources": True,
        "twelfth_order_coefficient": optimum,
        "minimizing_eleven_row_suffixes": minima,
        "verified_historical_sample_words": read_json(runs / "r596-archived-words/stdout")["cases"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for originals and fresh receipts")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--archive-only", action="store_true", help="verify and extract original evidence")
    mode.add_argument("--samples", action="store_true", help="also regenerate all 21 chronological words")
    args = parser.parse_args()
    require(__debug__, "Run with assertions enabled")
    output = args.output.resolve()
    index = read_json(HERE / "inputs.json")
    model = HERE / index["shared_model"]["path"]
    require(digest(model) == index["shared_model"]["sha256"], "Shared model hash differs")
    output.mkdir(parents=True)
    unpack(output / "originals", index)
    summary = {"original_members": len(index["members"]), "two_group_premise_pins_verified": True}
    if not args.archive_only:
        summary.update(replay(output, index, model, args.samples))
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
