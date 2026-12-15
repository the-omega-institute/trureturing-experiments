"""Replay the degree-19 Pell proofs and verify the refined native phase bank."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
C19 = "748194148681583201/4503599627370496"
NATIVE_PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
RELOCATE_READS = {"r606-lower", "r607-lower", "r607-phase"}
# Historical paths are also receipt data. Redirect their reads while preserving their spelling.
LAUNCHER = """
from pathlib import Path
import os
import sys

history, archive, logical, entry = map(Path, sys.argv[1:])
read_bytes = Path.read_bytes

def archived_read(path):
    normalized = Path(os.path.normpath(path))
    if normalized.is_relative_to(history):
        return read_bytes(archive / normalized.relative_to(history))
    return read_bytes(path)

Path.read_bytes = archived_read
sys.argv = [str(logical)]
sys.path.insert(0, str(entry.parent))
exec(compile(read_bytes(entry), str(logical), 'exec'),
     {'__name__': '__main__', '__file__': str(logical)})
"""


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def pin(raw):
    return {"bytes": len(raw), "sha256": sha256(raw).hexdigest()}


def read_json(path):
    return json.loads(path.read_bytes())


def write_json(path, record):
    path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def check_workers(archive, index, history):
    for worker in index["workers"].values():
        attempt = archive / worker["attempt"]
        status = read_json(attempt / "status.json")
        result = read_json(attempt / "result.json")
        require(set(result) == {"conclusion", "log_ref"} and isinstance(result["conclusion"], dict)
                and isinstance(result["log_ref"], str) and result["log_ref"]
                and status["status"] == status["reason_code"] == "COMPLETE"
                and status["execution_failure"] is None and status["carrier_exit"] == 0
                and status["stage"] == worker["stage"]
                and status["work_target"] == str(history / worker["source"])
                and status["verdict"] == result["conclusion"]["verdict"] == worker["verdict"]
                and (attempt / "carrier.exit").read_bytes() == b"0\n"
                and (attempt / "completion.sentinel").read_bytes() == b"complete\n", attempt)


def replay_case(label, case, archive, output, history, env):
    original = archive / case["receipt"]
    invocation = read_json(original / "invocation.json")
    logical = Path(invocation["argv"][-1])
    entry = archive / logical.relative_to(history)
    raw = entry.read_bytes()
    digest = pin(raw)["sha256"]
    require(digest == invocation["script_sha256"], entry)
    if case["snapshot"]:
        require(raw == (original / case["snapshot"]).read_bytes(), original)
    for record in invocation.get("inputs", {}).values():
        path = archive / Path(record["path"]).relative_to(history)
        require(pin(path.read_bytes())["sha256"] == record["sha256"], path)
    cwd = archive / Path(invocation["cwd"]).relative_to(history)
    argv = [sys.executable, *invocation["argv"][1:-1]]
    if label in RELOCATE_READS:
        argv.extend(["-c", LAUNCHER, str(history), str(archive), str(logical), str(entry)])
    else:
        argv.append(str(entry))
    receipt = output / "runs" / label
    receipt.mkdir()
    environment = {**env, "TMPDIR": str(receipt)}
    write_json(receipt / "invocation.json", {
        "argv": argv, "cwd": str(cwd), "environment": environment, "python": sys.version,
        "script_sha256": digest, "historical_invocation": case["receipt"] + "/invocation.json",
    })
    with (receipt / "stdout").open("wb") as stdout, (receipt / "stderr").open("wb") as stderr:
        status = subprocess.run(argv, cwd=cwd, env=environment, stdin=subprocess.DEVNULL,
                                stdout=stdout, stderr=stderr, check=False).returncode
    (receipt / "exit").write_bytes(f"{status}\n".encode())
    require(status == 0, f"{label} exited {status}. See {receipt / 'stderr'}")
    for previous in (original, *(archive / name for name in case["compare"])):
        for stream in ("stdout", "stderr", "exit"):
            require((receipt / stream).read_bytes() == (previous / stream).read_bytes(),
                    f"{label} differs from {previous / stream}")
    return read_json(receipt / "stdout")


def verify_mathematics(runs, native, predecessor):
    lower = runs["r607-lower"]
    proposed = runs["r606-lower"]
    physical = runs["r606-physical"]
    review = runs["r607-phase"]
    arithmetic = review["arithmetic"]
    coefficient = lower["minimum_C19"]
    require(coefficient == proposed["minimum_C19"] == arithmetic["C19"] == C19, "Degree 19")
    polynomial = lower["P19_low_to_high"]
    require(polynomial == proposed["P19_low_to_high"] == arithmetic["P19_low_to_high"]
            == predecessor["P17_low_to_high"] + [predecessor["C18"], C19], "Degree-18 prefix")
    for field in ("Y10_low_to_high", "Y10_shift", "degree19_extensions", "degree19_gap",
                  "mixed18_zero_through_degree19_checks"):
        require(lower[field] == proposed[field], field)
    require(lower["degree19_gap"] == arithmetic["gap"] == str(Fraction(3, 2**38))
            and lower["Y10_shift"] == "2198109/1048576", "Gap and phase shift")
    minimizers = sorted(row for row, value in lower["pure18_C19_at_Y9"].items() if value == C19)
    require(minimizers == arithmetic["minimizers"] and len(minimizers) == 4, "Minimizers")
    witnesses = review["witnesses"]
    require(set(witnesses) == set(physical["attachments"]) == set(lower["degree19_extensions"])
            and len(witnesses) == 12 and physical["joint_path_cases"] == review["joint_native_paths"] == 1344
            and physical["native_pin"] == native["PIN"] == NATIVE_PIN and len(native["GATES"]) == 64,
            "Native attachment inventory")
    for suffix, witness in witnesses.items():
        addresses = witness["addresses"]
        matrix, rows = native["word_trace"](addresses)
        pullback = native["conjugate"](native["transpose"](matrix), native["READER"])
        require(addresses == physical["attachments"][suffix]["addresses"]
                and rows == witness["rows"] and rows.endswith(suffix)
                and matrix == tuple(tuple(map(Fraction, row)) for row in witness["product"])
                and pullback == native["READER"]
                and witness["centers"] == rows.count("2")
                and witness["sides"] == len(rows) - rows.count("2")
                and witness["parity"] == len(rows) % 2
                and witness["entering_lag"] == native["lag"]("0" + rows), suffix)
    require(Fraction(arithmetic["halving_bank_span_constant"]) >
            Fraction(arithmetic["halving_required_upper_constant"]), "Halving span margin")
    return {
        "C19": C19, "P19_low_to_high": polynomial, "Y10_low_to_high": lower["Y10_low_to_high"],
        "degree19_gap": lower["degree19_gap"], "minimizing_endings": minimizers,
        "mixed18_zero_through_degree19_checks": lower["mixed18_zero_through_degree19_checks"],
        "native_pin": NATIVE_PIN, "attachments": witnesses, "joint_native_paths": 1344,
        "simultaneous_floor_probes": review["exact_simultaneous_floor_probes"],
        "parity_edge_probes": review["parity_edge_probes"],
        "halving_bank_span_constant": arithmetic["halving_bank_span_constant"],
        "halving_required_upper_constant": arithmetic["halving_required_upper_constant"],
        "approved_phase_miss": "O(eta^10)", "approved_word_length": "O(eta^-1)",
        "approved_loss_remainder": "O(eta^20)",
        "unresolved": ["degree-20 coefficient", "fixed-retention global crossing",
                       "finite attainment", "exact fixed-retention switches",
                       "explicit validity window", "shortest passing lengths"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="fresh directory for extracted evidence and receipts")
    parser.add_argument("--dependency-dir", type=Path, help="directory with SymPy 1.14.0 and mpmath 1.3.0")
    args = parser.parse_args()
    require(__debug__, "Run with assertions enabled")
    index = read_json(HERE / "inputs.json")
    family = HERE.parent
    for name, digest in index["dependencies"].items():
        require(pin((family / name).read_bytes()) == digest, name)
    env = {"PATH": os.defpath, "LC_ALL": "C", "PYTHONHASHSEED": "0", "PYTHONNOUSERSITE": "1"}
    if args.dependency_dir:
        env["PYTHONPATH"] = str(args.dependency_dir.resolve())
    subprocess.run([sys.executable, "-B", "-c",
                    "import sympy, mpmath; assert (sympy.__version__, mpmath.__version__) == ('1.14.0', '1.3.0')"],
                   cwd=HERE, env=env, check=True)
    output = args.output.resolve()
    output.mkdir(parents=True)
    archive = output / "originals"
    originals = HERE / "originals.zip"
    require(pin(originals.read_bytes()) == index["originals_archive"], originals)
    helpers = run_path(str(family / "twelfth-order/replay.py"))
    helpers["unpack_archive"](archive, index, originals)
    history = Path(index["historical_evidence_root"])
    check_workers(archive, index, history)
    native_path = archive / index["native"]
    helpers["compare_model"](family / "phase-envelope/model.json", native_path)
    (output / "runs").mkdir()
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = {label: pool.submit(replay_case, label, case, archive, output, history, env)
                for label, case in index["cases"].items()}
        runs = {label: job.result() for label, job in jobs.items()}
    predecessor = read_json(archive / index["predecessor"]["receipt"])
    summary = verify_mathematics(runs, run_path(str(native_path)), predecessor)
    exits = {name: int((archive / name).read_bytes()) for name in index["members"]
             if name.endswith(("/exit", ".exit"))}
    summary.update({
        "original_members": len(index["members"]), "original_exit_counts": dict(Counter(exits.values())),
        "historical_nonzero_receipts": {name: code for name, code in exits.items() if code},
        "byte_identical_receipts": {label: 1 + len(case["compare"]) for label, case in index["cases"].items()},
        "predecessor": index["predecessor"], "worker_records": index["workers"],
    })
    write_json(output / "summary.json", summary)
    sys.stdout.buffer.write((output / "summary.json").read_bytes())


if __name__ == "__main__":
    main()
