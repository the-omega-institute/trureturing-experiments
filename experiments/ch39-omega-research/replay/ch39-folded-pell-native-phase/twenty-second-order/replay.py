"""Replay the degree-22 Pell evidence against the verified R614 predecessor."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import os
from pathlib import Path
import re
from runpy import run_path
import sys
from zipfile import ZipFile


HERE = Path(__file__).resolve().parent
FAMILY = HERE.parent
PREDECESSOR = FAMILY / "twenty-first-order"
C21_PIN = "8d57629f2df5f2f1af7e6a37e5b82392c69a6c3e09d0c41ed3d571f0d0adea94"
PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
C22 = "4414406098033311665169/4611686018427387904"
GAP = "3/17592186044416"
WITNESS_C23 = "15846115126994045688679/9223372036854775808"
CASE_EXITS = {
    "r612-lower-exact": 1,
    "r612-lower-verified": 1,
    "r612-lower-final": 0,
    "r613-independent-lower": 0,
    "r613-upper-exact": 1,
    "r613-upper-final": 0,
    "r613-upper-repeat": 0,
}
helpers = run_path(str(PREDECESSOR / "replay.py"))
capture = helpers["capture"]
pin = helpers["pin"]
read_json = helpers["read_json"]
require = helpers["require"]
write_json = helpers["write_json"]


def read_sums(raw):
    entries = [line.split(maxsplit=1) for line in raw.decode("ascii").splitlines()]
    sums = {name: digest for digest, name in entries}
    require(len(sums) == len(entries), "Duplicate SHA256SUMS entry")
    return sums


def verify_predecessor(index, originals):
    predecessor = index["predecessor"]
    members = predecessor["members"]
    require(predecessor["archive"]["sha256"] == C21_PIN and len(members) == 18, "R614 distribution")
    delivered = predecessor["delivered_replay"]
    runner_path = str((PREDECESSOR / "replay.py").relative_to(FAMILY.parent))
    require(delivered["path"] == runner_path and runner_path in members, "Delivered C21 launcher path")
    delivered_members = {**members, runner_path: delivered["pin"]}
    for name, item in delivered_members.items():
        require(pin((FAMILY.parent / name).read_bytes()) == item, name)
    sums = read_sums((originals / predecessor["source_manifest"]).read_bytes())
    expected_sums = {name: item["sha256"] for name, item in members.items()}
    expected_sums[predecessor["archive"]["file"]] = C21_PIN
    require(sums == expected_sums, "Original R614 SHA256SUMS")

    summary = (originals / predecessor["summary"]).read_bytes()
    receipt = originals / predecessor["receipt"]
    require((receipt / "stdout").read_bytes() == summary, "Original R614 summary and stdout")
    require((receipt / "stderr").read_bytes() == b"" and (receipt / "exit").read_bytes() == b"0\n",
            "Original R614 streams")
    return read_json(originals / predecessor["summary"])


def unpack_origins(destination, index):
    source = HERE / "originals.zip"
    require(pin(source.read_bytes()) == index["originals_archive"], "Originals archive")
    with ZipFile(source) as archive:
        names = archive.namelist()
        require(len(names) == len(set(names)) and set(names) == index["members"].keys(),
                "Original member inventory")
        for name, item in index["members"].items():
            relative = Path(name)
            require(not relative.is_absolute() and ".." not in relative.parts, name)
            raw = archive.read(name)
            require(pin(raw) == item, name)
            path = destination / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(raw)


def relocate_traceback(stderr, invocation, script, stdlib):
    source = os.fsencode(Path(invocation["cwd"]) / Path(invocation["argv"][3]).name)
    original_python = invocation.get("interpreter_resolved", invocation.get("resolved_interpreter"))
    original_stdlib = os.fsencode(Path(original_python).parent.parent / "lib/python3.13")

    def relocate_frame(match):
        path = match[1]
        if path == source:
            path = os.fsencode(script)
        elif path.startswith(original_stdlib + b"/"):
            path = os.fsencode(stdlib) + path[len(original_stdlib):]
        return b'  File "' + path + b'", line '

    return re.sub(rb'^  File "([^"\n]+)", line ', relocate_frame, stderr, flags=re.MULTILINE)


def replay_case(label, case, originals, receipts, env, python313, stdlib313):
    original = originals / case["path"]
    invocation = read_json(original / "invocation.json")
    script = original / "recompute.py"
    expected_exit = CASE_EXITS[label]
    require((original / "exit").read_bytes() == f"{expected_exit}\n".encode(), label)
    require(pin(script.read_bytes())["sha256"] == invocation["script_sha256"], label)
    inputs = read_json(original / "input-index.json")
    input_dir = original / "inputs"
    require({str(path.relative_to(input_dir)) for path in input_dir.rglob("*") if path.is_file()}
            == inputs.keys(), f"{label} input inventory")
    for name, item in inputs.items():
        expected = {"bytes": item.get("bytes", item.get("size")), "sha256": item["sha256"]}
        require(pin((input_dir / name).read_bytes()) == expected, f"{label} input {name}")
    stdin = original / "stdin"
    require(not stdin.exists() or stdin.read_bytes() == b"", f"{label} stdin")

    interpreter = python313 if case["python"] == "3.13.18" else sys.executable
    invocation_files = {
        str(path): pin(path.read_bytes())
        for path in (script, original / "input-index.json", original / "invocation.json")
    }
    argv = [interpreter, *invocation["argv"][1:3], str(script), *invocation["argv"][4:]]
    fresh = receipts / label
    capture(fresh, argv, original, env, invocation_files, expected_exit=expected_exit)
    for stream in ("stdout", "exit"):
        require((fresh / stream).read_bytes() == (original / stream).read_bytes(), f"{label} {stream}")
    archived_stderr = (original / "stderr").read_bytes()
    expected_stderr = relocate_traceback(archived_stderr, invocation, script, stdlib313) if archived_stderr else b""
    require((fresh / "stderr").read_bytes() == expected_stderr, f"{label} stderr")
    return {
        "exit": expected_exit,
        "stdout": "byte-identical",
        "stderr": "traceback path comparison" if archived_stderr else "byte-identical",
    }


def verify_mathematics(receipts, prior):
    lower = read_json(receipts / "r612-lower-final/stdout")
    review = read_json(receipts / "r613-independent-lower/stdout")
    upper = read_json(receipts / "r613-upper-final/stdout")
    require((receipts / "r613-upper-repeat/stdout").read_bytes()
            == (receipts / "r613-upper-final/stdout").read_bytes(), "R613 upper repeat")
    p21 = prior["P21_low_to_high"]
    p22 = [*p21, C22]
    require(len(p21) == 22 and lower["P21_low_to_high"] == p21
            and lower["P22_lower_low_to_high"] == review["P22_low_to_high"] == p22
            and lower["C22_lower"] == C22, "C22 extends the verified R614 polynomial")
    y11 = [*prior["Y10_low_to_high"], prior["critical_phase_Y11_coefficient"]]
    require(lower["Y10_low_to_high"] == prior["Y10_low_to_high"]
            and lower["Y11_low_to_high"] == review["Y11_low_to_high"] == upper["phase_Y11_low_to_high"] == y11
            and lower["phase_value_correction_eta22"] == review["phase_value_correction_eta22"]
            == upper["degree22_recentering"], "Y11 and recentering")
    parents = lower["degree21_groups"]
    require(parents == review["groups"]["21"]
            and parents[0]["endings"] == prior["minimizing_endings"]
            and parents[1]["gap_from_minimum"] == prior["degree21_gap"], "R614 suffix cut")
    groups = lower["degree22_groups"]
    require(groups == review["groups"]["22"] == upper["degree22_groups"]
            and groups[0]["coefficient"] == C22 and groups[1]["gap_from_minimum"] == GAP,
            "Degree-22 suffix ranking")
    upper_jets = upper["pure21_jets_at_Y11"]
    require({word: jet[:23] for word, jet in upper_jets.items()}
            == lower["pure21_jets_at_Y11_through_degree22"], "Independent degree-22 jets")
    require(prior["native_pin"] == lower["model"]["commit"] == upper["native_pin"] == PIN,
            "Fixed native model")
    attachments = upper["physical_minimizing_attachments_in_R610_bank"]
    attachment_rows = "0001010101010101010120"
    witness = attachments[attachment_rows]
    ending = witness["last_21_rows"]
    witness_jet = witness["loss_jet_at_Y11_low_to_high"]
    require(ending in groups[0]["endings"] and ending == attachment_rows[-21:]
            and witness["addresses"] == [0] * 3 + [8] * 17 + [4, 32]
            and witness["terminal_product_doubled"] ==
            [[2 * int(i == j) for j in range(4)] for i in range(4)]
            and witness["length_parity"] == 0 and witness["entering_lag"] == -14
            and upper["slope_at_Y11_degrees_11_to_12"][0] == "0"
            and witness_jet == [*p22, WITNESS_C23]
            and Fraction(witness_jet[23]) - Fraction(upper_jets[ending][23]) == Fraction(1, 2**46),
            "Matching native witness")
    return {
        "C22": C22, "P21_low_to_high": p21, "P22_low_to_high": p22, "Y11_low_to_high": y11,
        "degree22_gap": GAP, "degree22_groups": groups, "native_pin": PIN,
        "scope": prior["scope"], "loss_remainder": "O(eta^23)",
        "witness": {
            "addresses": witness["addresses"], "attachment_rows": attachment_rows, "ending": ending,
            "score_sign": "positive", "length_bound_for_small_eta": "31/eta",
            "phase_miss": "O(eta^12)", "degree23": WITNESS_C23, "loss_remainder": "O(eta^24)",
        },
        "unresolved": [*prior["unresolved"], "degree-23 infimum coefficient"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="fresh directory for replay receipts")
    parser.add_argument("--python313", type=Path, required=True, help="CPython 3.13.18 executable")
    parser.add_argument("--dependency-dir", type=Path, help="location of SymPy and mpmath")
    parser.add_argument("--replay-predecessor", action="store_true", help="also replay C21, C20 and C19")
    args = parser.parse_args()
    require(__debug__, "Run with assertions enabled")
    index = read_json(HERE / "inputs.json")
    require(index["cases"].keys() == CASE_EXITS.keys(), "Degree-22 receipt inventory")
    output = args.output.resolve()
    output.mkdir(parents=True)
    originals = output / "originals"
    unpack_origins(originals, index)
    prior = verify_predecessor(index, originals)
    env = {"PATH": os.defpath, "LC_ALL": "C.UTF-8", "PYTHONHASHSEED": "0",
           "PYTHONNOUSERSITE": "1", "SYMPY_GROUND_TYPES": "python", "TMPDIR": str(output)}
    if args.dependency_dir:
        env["PYTHONPATH"] = str(args.dependency_dir.resolve())
    python313 = str(args.python313.resolve())
    version_check = (
        "import platform, sys, sysconfig, sympy, mpmath\n"
        "assert platform.python_implementation() == 'CPython'\n"
        "assert (platform.python_version(), sympy.__version__, mpmath.__version__) == "
        "(sys.argv[1], '1.14.0', '1.3.0')\n"
        "print(sysconfig.get_path('stdlib'))\n"
    )
    for label, interpreter, version in (("python311", sys.executable, "3.11.2"),
                                        ("python313", python313, "3.13.18")):
        capture(output / label, [interpreter, "-B", "-s", "-c", version_check, version], HERE, env, {})
    stdlib313 = (output / "python313/stdout").read_text().strip()
    receipts = output / "runs"
    receipts.mkdir()

    def replay_predecessor():
        predecessor_output = output / "predecessor"
        receipt = output / "predecessor-receipt"
        argv = [sys.executable, "-B", str(PREDECESSOR / "replay.py"), str(predecessor_output),
                "--lower-python", python313, "--replay-predecessor"]
        if args.dependency_dir:
            argv.extend(["--dependency-dir", env["PYTHONPATH"]])
        predecessor = index["predecessor"]
        delivered = predecessor["delivered_replay"]
        members = {**predecessor["members"], delivered["path"]: delivered["pin"]}
        capture(receipt, argv, FAMILY, env, members)
        historical = originals / index["predecessor"]["receipt"]
        helpers["same_streams"](receipt, historical)
        require((predecessor_output / "summary.json").read_bytes()
                == (originals / index["predecessor"]["summary"]).read_bytes(), "Fresh R614 summary")

    with ThreadPoolExecutor(max_workers=5) as pool:
        prior_job = pool.submit(replay_predecessor) if args.replay_predecessor else None
        jobs = {label: pool.submit(replay_case, label, case, originals, receipts, env, python313, stdlib313)
                for label, case in index["cases"].items()}
        results = {label: job.result() for label, job in jobs.items()}
        if prior_job:
            prior_job.result()
    summary = verify_mathematics(receipts, prior)
    summary.update({
        "original_members": len(index["members"]), "receipts": results,
        "predecessor": index["predecessor"]["archive"], "predecessor_replayed": args.replay_predecessor,
        "predecessor_historical_members_verified": len(index["predecessor"]["members"]),
        "predecessor_delivered_launcher": index["predecessor"]["delivered_replay"],
    })
    write_json(output / "summary.json", summary)
    sys.stdout.buffer.write((output / "summary.json").read_bytes())


if __name__ == "__main__":
    main()
