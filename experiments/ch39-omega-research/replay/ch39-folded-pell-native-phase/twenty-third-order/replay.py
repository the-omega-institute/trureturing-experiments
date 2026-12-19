"""Replay the R615 degree-23 Pell evidence against the pinned R616 certificate."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
from zipfile import ZipFile


HERE = Path(__file__).resolve().parent
PREDECESSOR_ZIP = {
    "bytes": 5326656,
    "sha256": "aec5db16eabe04c03cd3682659548ba4d8509c40f7d3f5ef60d28978cba01f1b",
}
PREDECESSOR_SUMMARY = {
    "bytes": 4723,
    "sha256": "898fdb9de8b3dc97d3d7f322adf3724b903f8b3e5d1e409e102747ca4975e6be",
}
PREDECESSOR_SUMS_SHA = "f66ea273afb96e759f4d4bc86ed506f97ad5aeda5ca18dc6c7ec873d22d08c44"
PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
C23 = "15846115126991367625575/9223372036854775808"
GAP = "3/70368744177664"
SLOPE = "-10872414071/4294967296"
CASE_EXITS = {
    "r615-lower-arithmetic": 0,
    "r615-lower-transfer": 0,
    "r615-upper-first": 1,
    "r615-upper-corrected": 0,
    "r615-upper-final": 0,
    "r615-upper-repeat": 0,
}
UPPER_ENV = {"LANG": "C.UTF-8", "LC_ALL": "C.UTF-8", "TZ": "UTC", "PYTHONHASHSEED": "0"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def pin(raw):
    return {"bytes": len(raw), "sha256": sha256(raw).hexdigest()}


def read_json(path):
    return json.loads(path.read_bytes())


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


def verify_prior_members(raw_sums, members):
    require(pin(raw_sums)["sha256"] == PREDECESSOR_SUMS_SHA, "Original R616 SHA256SUMS digest")
    entries = [line.split(maxsplit=1) for line in raw_sums.decode("ascii").splitlines()]
    actual = {name: digest for digest, name in entries}
    expected = {name: item["sha256"] for name, item in members.items()}
    expected["degree22-certificate.zip"] = PREDECESSOR_ZIP["sha256"]
    require(len(entries) == len(actual) == 23 and actual == expected, "R616 member hashes")


def unpack_originals(destination, index):
    source = HERE / "originals.zip"
    require(pin(source.read_bytes()) == index["originals_archive"], "Originals ZIP")
    with ZipFile(source) as archive:
        names = archive.namelist()
        require(len(names) == len(set(names)) and set(names) == index["members"].keys(),
                "Originals ZIP inventory")
        for name, item in index["members"].items():
            relative = Path(name)
            require(not relative.is_absolute() and ".." not in relative.parts, name)
            raw = archive.read(name)
            require(pin(raw) == item, name)
            path = destination / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(raw)


def verify_predecessor(index, originals):
    predecessor = index["predecessor"]
    require(predecessor["archive"] == {"file": "degree22-certificate.zip", **PREDECESSOR_ZIP},
            "R616 original ZIP pin")
    members = predecessor["members"]
    changed = predecessor["delivered"]["changed_members"]
    require(len(changed) == 4 and changed.keys() <= members.keys(),
            "Delivered C22 member differences")
    for name, item in members.items():
        path = Path(name)
        require(not path.is_absolute() and ".." not in path.parts, name)
        raw = (HERE.parent.parent / path).read_bytes()
        require(pin(raw) == changed.get(name, item), name)
    verify_prior_members((originals / predecessor["source_manifest"]).read_bytes(), members)
    summary = (originals / predecessor["summary"]).read_bytes()
    historical = originals / predecessor["receipt"]
    require(pin(summary) == PREDECESSOR_SUMMARY and (historical / "stdout").read_bytes() == summary,
            "R616 historical summary and stdout")
    require((historical / "stderr").read_bytes() == b"" and (historical / "exit").read_bytes() == b"0\n",
            "R616 historical stderr and exit")
    return json.loads(summary)


def capture(destination, argv, cwd, environment, stdin, inputs):
    destination.mkdir()
    (destination / "stdin").write_bytes(stdin)
    write_json(destination / "invocation.json", {
        "argv": argv, "cwd": str(cwd), "environment": environment,
        "python_version": sys.version, "stdin": "stdin", "inputs": inputs,
    })
    with (destination / "stdout").open("wb") as stdout, (destination / "stderr").open("wb") as stderr:
        result = subprocess.run(argv, cwd=cwd, env=environment, input=stdin, stdout=stdout, stderr=stderr)
    (destination / "exit").write_bytes(f"{result.returncode}\n".encode())
    return result.returncode


def same_streams(fresh, original, names):
    for name in names:
        require((fresh / name).read_bytes() == (original / name).read_bytes(),
                f"{fresh.name} {name} differs from the original")


def replay_case(label, case, originals, receipts, work, historical_root):
    original = originals / case
    invocation = read_json(original / "invocation.json")
    flags, script_name, input_dir = invocation["argv"][1:]
    is_lower = label.startswith("r615-lower")
    historical_cwd = Path(invocation["cwd"])
    cwd = original
    if is_lower:
        require(flags == "-I" and invocation["python_version"].split()[0] == platform.python_version(),
                label)
        require(historical_cwd.relative_to(historical_root).as_posix() == case, label)
        environment = invocation["environment"]
    else:
        require((flags, script_name) == ("-B", "verify.py") and invocation["stdin"] == "stdin", label)
        require(historical_cwd.relative_to(historical_root) == Path(case).parents[1], label)
        cwd = work / label
        cwd.mkdir()
        (cwd / script_name).write_bytes((original / script_name).read_bytes())
        shared_inputs = originals / historical_cwd.relative_to(historical_root) / "inputs"
        (cwd / "inputs").mkdir()
        for file in shared_inputs.iterdir():
            (cwd / "inputs" / file.name).write_bytes(file.read_bytes())
        environment = UPPER_ENV
    require(input_dir == "inputs", label)

    inputs = {}
    for name, item in invocation["inputs"].items():
        path = Path(name)
        require(not path.is_absolute() and ".." not in path.parts, name)
        inputs[name] = pin((cwd / path).read_bytes())
        require(inputs[name] == item if is_lower else inputs[name]["sha256"] == item, f"{label} {name}")
    expected_inputs = {f"inputs/{entry.name}" for entry in (cwd / input_dir).iterdir()}
    require(expected_inputs == {name for name in inputs if name.startswith("inputs/")}
            and script_name in inputs, f"{label} input inventory")

    fresh = receipts / label
    argv = [sys.executable, flags, script_name, input_dir]
    status = capture(fresh, argv, cwd, environment, (original / "stdin").read_bytes(), inputs)
    require(status == CASE_EXITS[label], f"{label} exit {status}. See {fresh / 'stderr'}")
    same_streams(fresh, original, ("stdin", "stdout", "exit"))
    stderr = (original / "stderr").read_bytes()
    fresh_stderr = (fresh / "stderr").read_bytes()
    if stderr:
        historical_frame = b'  File "' + os.fsencode(historical_cwd / script_name) + b'", line '
        relocated_frame = b'  File "' + os.fsencode(cwd / script_name) + b'", line '
        stderr, frames = re.subn(rb"^" + re.escape(historical_frame), lambda _: relocated_frame,
                                stderr, flags=re.MULTILINE)
        require(label == "r615-upper-first" and frames == 3, f"{label} traceback frames")
    require(fresh_stderr == stderr, f"{label} stderr")
    return {
        "exit": status, "stdin": "byte-identical", "stdout": "byte-identical",
        "stderr": "matches after traceback script path relocation" if stderr else "byte-identical",
    }


def verify_mathematics(receipts, prior, originals, index):
    lower = read_json(receipts / "r615-lower-arithmetic/stdout")
    transfer = read_json(receipts / "r615-lower-transfer/stdout")
    upper = read_json(receipts / "r615-upper-final/stdout")
    fixed = read_json(receipts / "r615-upper-corrected/stdout")
    same_streams(receipts / "r615-upper-repeat", receipts / "r615-upper-final",
                 ("stdin", "stdout", "stderr", "exit"))
    require(fixed["jets"] == upper["jets"] and fixed["address_replay"] == upper["address_replay"],
            "Corrected and final upper bounds")
    cases = index["cases"]
    lower_pin = originals / cases["r615-lower-arithmetic"] / "inputs/pinned.lean"
    upper_pin = originals / Path(cases["r615-upper-final"]).parents[1] / "inputs/pinned.lean"
    require(lower_pin.read_bytes() == upper_pin.read_bytes() and upper["native_pin"] == prior["native_pin"] == PIN
            and lower["model"]["seed_ratio"] == upper["seed_phase_ratio"] == "3/4", "Fixed native model")

    p22 = prior["P22_low_to_high"]
    p23 = lower["P23_low_to_high"]
    jets = upper["jets"]
    require(len(p22) == 23 and p23 == [*p22, C23] == jets["loss_coefficients_low_to_high"]
            and p22[-1] == jets["degree_22"] and jets["degree_23"] == C23, "Matching degree-23 polynomial")
    y11 = prior["Y11_low_to_high"]
    require(y11 == lower["lifted_Y11"] == jets["Y11_low_to_high"]
            and jets["matched_terminal_ratio_residual"] == ["0"] * 24
            and jets["last_22_phase_derivative_low_to_high"] == ["0"] * 12 + [SLOPE]
            and lower["degree12_phase_derivative"] == SLOPE, "Matching phase and slope")
    parents = lower["degree_groups"]["22"]
    groups = lower["degree_groups"]["23"]
    require(parents == prior["degree22_groups"] and groups[0]["coefficient"] == C23
            and groups[1]["gap_from_minimum"] == GAP, "Degree-22 and degree-23 suffix cuts")
    candidates = {row + parent for row in "012" for parent in parents[0]["endings"]}
    lower_jets = lower["degree23_loss_jets_at_Y11"]
    require(lower_jets.keys() == candidates and len(candidates) == 12, "All extensions of the R616 minima")
    for group in groups:
        coefficient = group["coefficient"]
        require(Fraction(coefficient) - Fraction(C23) == Fraction(group["gap_from_minimum"])
                and all(lower_jets[ending] == [*p22, coefficient] for ending in group["endings"]),
                "Degree-23 suffix jet ranking")

    address = upper["address_replay"]
    rows = address["rows"]
    ending = address["last_22"]
    require(rows == "00010101010101010101021" and ending == rows[-22:] and ending in groups[0]["endings"]
            and address["last_21"] == ending[1:] and address["addresses"] == [0] * 3 + [8] * 18 + [4, 32]
            and address["terminal_action"] == "102" and address["checked_guard_tile_attachment_composites"] == 16
            and jets["full_23_and_last_22_agree_mod_eta_24"]
            and jets["side_predecessor_increment_at_degree_23"]
            == lower["degree23_predecessor_increments"][ending] == "1/70368744177664",
            "Matching native attachment")
    improvement = str(Fraction(prior["witness"]["degree23"]) - Fraction(C23))
    require(jets["improvement_over_R613"] == improvement == "1277/4398046511104", "Improvement over R616 witness")
    require(transfer["depth_independent_loss_transfer_coefficient"] == 18 * 3**22, "Depth-independent transfer")

    return {
        "C22": prior["C22"], "C23": C23, "P22_low_to_high": p22, "P23_low_to_high": p23, "Y11_low_to_high": y11,
        "degree23_gap": GAP, "degree23_groups": groups, "degree12_phase_derivative": SLOPE,
        "depth_independent_loss_transfer_coefficient": transfer["depth_independent_loss_transfer_coefficient"],
        "scope": prior["scope"], "native_pin": PIN, "loss_remainder": "O(eta^24)",
        "witness": {
            "addresses": address["addresses"], "attachment_rows": rows, "ending": ending,
            "terminal_product_doubled": address["terminal_product_doubled"], "terminal_action": address["terminal_action"],
            "score_sign": "positive", "length_bound_for_small_eta": "31/eta",
            "phase_miss": "O(eta^12)", "improvement_over_R616_witness": improvement,
        },
        "unresolved": ["fixed-retention global crossing", "finite attainment",
                       "exact fixed-retention switches", "degree-24 infimum coefficient"],
    }


def replay_predecessor(index, originals, output, python313, dependency_dir):
    prior = HERE.parent / "twenty-second-order"
    argv = [sys.executable, "-B", str(prior / "replay.py"), str(output / "predecessor"),
            "--python313", str(python313.resolve()), "--replay-predecessor"]
    if dependency_dir:
        argv.extend(["--dependency-dir", str(dependency_dir.resolve())])
    env = {"PATH": os.defpath, "LC_ALL": "C.UTF-8", "PYTHONHASHSEED": "0", "PYTHONNOUSERSITE": "1",
           "TMPDIR": str(output)}
    receipt = output / "predecessor-receipt"
    predecessor = index["predecessor"]
    delivered = predecessor["delivered"]
    actual_inputs = predecessor["members"] | delivered["changed_members"]
    status = capture(receipt, argv, HERE.parent, env, b"", actual_inputs)
    require(status == 0, f"Delivered C22 replay exit {status}. See {receipt / 'stderr'}")
    same_streams(receipt, originals / predecessor["receipt"], ("stderr", "exit"))
    fresh = (receipt / "stdout").read_bytes()
    require(pin(fresh) == delivered["summary"], "Delivered C22 stdout")
    require((output / "predecessor/summary.json").read_bytes() == fresh,
            "Delivered C22 summary equals stdout")
    historical = read_json(originals / predecessor["summary"])
    for key in delivered["summary_removed_keys"]:
        del historical[key]
    historical.update(delivered["summary_added_fields"])
    require(json.loads(fresh) == historical, "C22 mathematics and receipts match R616")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="fresh directory for replay receipts")
    parser.add_argument("--replay-predecessor", action="store_true", help="also rerun R616 and the inherited replays")
    parser.add_argument("--python313", type=Path, help="CPython 3.13.18 executable for predecessor replay")
    parser.add_argument("--dependency-dir", type=Path, help="location of SymPy and mpmath for predecessor replay")
    args = parser.parse_args()
    if args.replay_predecessor and args.python313 is None:
        parser.error("--replay-predecessor requires --python313")
    require(__debug__ and platform.python_implementation() == "CPython" and platform.python_version() == "3.11.2",
            "Use CPython 3.11.2 with assertions enabled")
    index = read_json(HERE / "inputs.json")
    require(index["schema_version"] == 1 and index["cases"].keys() == CASE_EXITS.keys(), "Degree-23 receipt inventory")
    output = args.output.resolve()
    output.mkdir(parents=True)
    originals = output / "originals"
    unpack_originals(originals, index)
    prior = verify_predecessor(index, originals)
    receipts = output / "runs"
    receipts.mkdir()
    work = output / "work"
    work.mkdir()
    historical_root = Path(index["historical_evidence_root"])
    with ThreadPoolExecutor(max_workers=4) as pool:
        if args.replay_predecessor:
            predecessor_job = pool.submit(replay_predecessor, index, originals, output,
                                          args.python313, args.dependency_dir)
        jobs = {label: pool.submit(replay_case, label, case, originals, receipts, work, historical_root)
                for label, case in index["cases"].items()}
        results = {label: job.result() for label, job in jobs.items()}
        if args.replay_predecessor:
            predecessor_job.result()
    summary = verify_mathematics(receipts, prior, originals, index)
    summary.update({
        "original_members": len(index["members"]), "receipts": results,
        "predecessor": index["predecessor"]["archive"],
        "predecessor_historical_members_verified": len(index["predecessor"]["members"]),
        "predecessor_delivered_commit": index["predecessor"]["delivered"]["commit"],
        "predecessor_delivered_member_differences": len(index["predecessor"]["delivered"]["changed_members"]),
        "predecessor_replayed": args.replay_predecessor,
    })
    write_json(output / "summary.json", summary)
    sys.stdout.buffer.write((output / "summary.json").read_bytes())


if __name__ == "__main__":
    main()
