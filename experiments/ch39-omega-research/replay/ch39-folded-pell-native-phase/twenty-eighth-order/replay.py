"""Replay the three source calculations and two independent C28 executions."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from shutil import copytree
from zipfile import ZipFile
import json
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent
C28 = Fraction(78465481079418551915457511657, 2**81)
PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
VARIANTS = ("lower", "upper-dual", "upper-unit")
RECEIPTS = ("stdin", "stdout", "stderr", "exit")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def relative(name):
    path = Path(name)
    require(path.parts and not path.is_absolute() and ".." not in path.parts
            and "\\" not in name and path.as_posix() == name, f"Invalid relative path {name}")
    return path


def digest(data):
    return sha256(data).hexdigest()


def read_json(path):
    return json.loads(path.read_bytes())


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def materialize(index, c27, originals):
    path = HERE / "originals.zip"
    require(digest(path.read_bytes()) == index["originals_zip_sha256"], "C28 ZIP digest")
    seen = set()
    records = index["originals"]
    inventory = {key for key, record in records.items() if "c27" not in record}
    with ZipFile(path) as archive:
        names = archive.namelist()
        require(set(names) == inventory and len(names) == len(inventory), "C28 ZIP inventory")
        for key, record in records.items():
            if "c27" in record:
                blob = (c27 / "originals" / relative(record["c27"])).read_bytes()
            else:
                blob = archive.read(key)
            require(len(blob) == record["bytes"] and digest(blob) == key, f"Original SHA-256 {key}")
            for name in record["paths"]:
                target = originals / relative(name)
                require(target not in seen, f"Duplicate original {name}")
                seen.add(target)
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(blob)
    return {"logical_files": len(seen), "new_unique_members": len(inventory),
            "c27_unique_members": len(records) - len(inventory)}


def invocation_inputs(record):
    if "input_files" in record:
        prior_root = Path(record["cwd"])
        items = [*record["input_files"], record["program_snapshot"]]
        return {Path(item["path"]).relative_to(prior_root).as_posix(): item["sha256"]
                for item in items}
    if "files" in record:
        return {name: item["sha256"] for name, item in record["files"].items()}
    return record["input_sha256"]


def replay(historical, cwd, destination, expected_exit):
    destination.mkdir(parents=True)
    invocation = historical / "invocation.json"
    record = read_json(invocation)
    argv = [sys.executable, *record["argv"][1:]]
    if record["argv"][-1].endswith("/replay/check.py"):
        argv[-1] = str(cwd / "check.py")
    inputs = invocation_inputs(record)
    for name, expected in inputs.items():
        require(digest((cwd / relative(name)).read_bytes()) == expected, f"{destination.name}/{name}")
    stdin = (historical / "stdin").read_bytes()
    environment = {"PATH": os.defpath, "LC_ALL": "C.UTF-8", "TZ": "UTC",
                   "PYTHONHASHSEED": "0", "PYTHONNOUSERSITE": "1", "TMPDIR": str(destination)}
    write_json(destination / "invocation.json", {
        "argv": argv, "cwd": str(cwd), "environment": environment, "python": sys.version,
        "executable_sha256": digest(Path(sys.executable).read_bytes()),
        "historical_invocation_sha256": digest(invocation.read_bytes()),
        "inputs": inputs, "stdin_sha256": digest(stdin),
        "launcher_sha256": digest(Path(__file__).read_bytes()),
    })
    (destination / "stdin").write_bytes(stdin)
    with (destination / "stdout").open("wb") as stdout, (destination / "stderr").open("wb") as stderr:
        status = subprocess.run(argv, cwd=cwd, env=environment, input=stdin, stdout=stdout, stderr=stderr).returncode
    (destination / "exit").write_text(f"{status}\n", encoding="ascii")
    require(status == expected_exit, f"{destination.name} exit {status}. See {destination / 'stderr'}")
    for stream in RECEIPTS:
        expected = (historical / stream).read_bytes()
        if stream == "stderr" and expected_exit:
            expected = expected.replace(os.fsencode(record["cwd"]) + b"/", os.fsencode(cwd) + b"/")
        require((destination / stream).read_bytes() == expected, f"{destination.name} {stream}")
    return {"exit": status, "checked_invocation_inputs": len(inputs),
            "fresh_receipt": str(destination.relative_to(destination.parent.parent))}


def reconcile(prior, runs):
    lower, dual, unit, independent = (
        read_json(runs / name / "stdout") for name in (*VARIANTS, "independent")
    )
    polynomial = lower["P28_low_to_high"]
    require(len(polynomial) == 29 and polynomial[:-1] == prior["P27_low_to_high"]
            and polynomial == dual["jets"]["P28_low_to_high"] == unit["P28_low_to_high"]
            == independent["jets"]["P28_low_to_high"] and Fraction(polynomial[-1]) == C28,
            "All four degree-28 polynomials and the degree-27 prefix")
    require(lower["model_commit"] == dual["model_commit"] == prior["model_commit"] == PIN,
            "Pinned Pell model")
    return {"C28": str(C28), "P28_low_to_high": polynomial, "model_commit": PIN,
            "Y14_low_to_high": lower["Y14_low_to_high"], "jet_classes": independent["jets"],
            "native": independent["native"], "switches": independent["switches"]}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--c27-receipts", type=Path, required=True)
    args = parser.parse_args()
    require(sys.implementation.name == "cpython" and sys.version_info[:3] == (3, 11, 2)
            and __debug__, "Use CPython 3.11.2 with assertions enabled")
    index = read_json(HERE / "inputs.json")
    require(index["schema"] == 1, "C28 input schema")
    prior_summary = (args.c27_receipts / "summary.json").read_bytes()
    require(digest(prior_summary) == index["c27_summary_sha256"], "C27 summary SHA-256")
    output = args.output.resolve()
    output.mkdir()
    originals = output / "originals"
    counts = materialize(index, args.c27_receipts, originals)
    source = originals / "r625/c28-cross-review"
    runs = output / "runs"
    receipts = {}
    for name in VARIANTS:
        case = source / "replays" / name
        receipts[name] = replay(case, case, runs / name, 0)
    independent = source / "independent"
    receipts["independent"] = replay(independent, source, runs / "independent", 0)
    failed = independent / "first-attempt"
    workspace = output / "first-attempt-workspace"
    copytree(source, workspace)
    (workspace / "independent/check.py").write_bytes((failed / "check.py").read_bytes())
    receipts["independent-256-bit"] = replay(failed, workspace, runs / "independent-256-bit", 1)
    summary = reconcile(json.loads(prior_summary), runs)
    summary.update(inputs=counts, receipts=receipts, c27_summary_sha256=index["c27_summary_sha256"])
    write_json(output / "summary.json", summary)
    print(json.dumps({"C28": summary["C28"], "summary": str(output / "summary.json"),
                      "cases": len(receipts), "inputs": counts}, sort_keys=True))


if __name__ == "__main__":
    main()
