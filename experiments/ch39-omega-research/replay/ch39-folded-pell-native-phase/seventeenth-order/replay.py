"""Replay the degree-17 Pell lower bound, native upper construction and review."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
COEFFICIENT = "28779052168727927/562949953421312"
NATIVE_PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
STREAMS = ("stdout", "stderr", "exit")

# Run the archived R604 code from its original source layout. The only
# absolute reads in that checker come from its historical digest inventory.
RELOCATE_REVIEW = """
import sys
from pathlib import Path
from runpy import run_path

source, archive, historical = map(Path, sys.argv[1:])
checker = run_path(str(source))["main"]
checker.__globals__["Path"] = lambda name: archive / Path(name).relative_to(historical)
checker()
"""


def encode(value):
    return json.dumps(value, indent=2, sort_keys=True) + "\n"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    return json.loads(path.read_bytes())


def verify_pin(path, pin):
    raw = path.read_bytes()
    require(len(raw) == pin["bytes"] and sha256(raw).hexdigest() == pin["sha256"], path)


def check_history(archive, index):
    root = Path(index["historical_evidence_root"])
    conclusions = {}
    for role, worker in index["workers"].items():
        source = archive / worker["source"]
        manifest = read_json(source / worker["manifest"])
        for name, pin in manifest.items():
            original = Path(pin.get("source", name)).relative_to(root)
            verify_pin(archive / original, pin)
            if "source" in pin:
                verify_pin(source / "inputs" / name, pin)
        attempt = archive / worker["attempt"]
        status = read_json(attempt / "status.json")
        envelope = read_json(attempt / "result.json")
        stage, verdict = ("thinking", "propose") if role == "upper" else ("review", "approve")
        require(
            set(envelope) == {"conclusion", "log_ref"}
            and isinstance(envelope["log_ref"], str) and envelope["log_ref"]
            and status["status"] == "COMPLETE" and status["carrier_exit"] == 0
            and status["stage"] == stage and status["work_target"] == str(root / worker["source"])
            and status["verdict"] == envelope["conclusion"]["verdict"] == verdict
            and (attempt / "completion.sentinel").read_bytes() == b"complete\n"
            and (attempt / "carrier.exit").read_bytes() == b"0\n",
            attempt,
        )
        conclusions[role] = envelope["conclusion"]
    return conclusions


def fresh_run(output, archive, index, role):
    worker = index["workers"][role]
    source = archive / worker["source"]
    original = source / "runs" / worker["run"]
    entry = source / worker["script"]
    invocation = read_json(original / "invocation.json")
    script_hash = sha256(entry.read_bytes()).hexdigest()
    require(script_hash == invocation["script_sha256"], entry)
    snapshot = original / ("script.py" if role == "upper_review" else entry.name)
    require(snapshot.read_bytes() == entry.read_bytes(), snapshot)
    if "input_manifest_sha256" in invocation:
        require(sha256((source / worker["manifest"]).read_bytes()).hexdigest()
                == invocation["input_manifest_sha256"], source)

    argv = [sys.executable, "-B", str(entry)]
    if role == "upper_review":
        argv = [sys.executable, "-B", "-c", RELOCATE_REVIEW, str(entry),
                str(archive), index["historical_evidence_root"]]
    env = {"PATH": os.defpath, "LC_ALL": "C", "PYTHONHASHSEED": "0", "TMPDIR": str(output)}
    if os.name == "nt" and "SystemRoot" in os.environ:
        env["SystemRoot"] = os.environ["SystemRoot"]
    receipt = output / "runs" / role
    receipt.mkdir(parents=True)
    (receipt / "command.json").write_text(encode({
        "argv": argv, "cwd": str(source), "environment": env, "python": sys.version,
        "script_sha256": script_hash, "historical_invocation": str(original / "invocation.json"),
    }), encoding="utf-8")
    with (receipt / "stdout").open("wb") as stdout, (receipt / "stderr").open("wb") as stderr:
        code = subprocess.run(argv, cwd=source, env=env, stdin=subprocess.DEVNULL,
                              stdout=stdout, stderr=stderr, check=False).returncode
    (receipt / "exit").write_bytes(f"{code}\n".encode())
    require(code == 0, f"{role} exited {code}. See {receipt / 'stderr'}")
    for historical in [original, *(archive / path for path in worker["matching_receipts"])]:
        for stream in STREAMS:
            require((receipt / stream).read_bytes() == (historical / stream).read_bytes(),
                    f"{role} did not reproduce {historical / stream}")
    return read_json(receipt / "stdout")


def check_calculations(runs, reviews, archive, index, compare_model, shared_model):
    lower, upper, review = (runs[role] for role in ("lower", "upper", "upper_review"))
    require(lower["minimum_C17"] == upper["degree17_upper_coefficient"]
            == review["degree17_coefficient"] == reviews["upper_review"]["degree17_coefficient"]
            == COEFFICIENT, "Degree-17 coefficient differs")
    require(upper["native_pin"] == review["table_pin"] == NATIVE_PIN
            and review["gate_row_permutations"] == 64, "Native alphabet differs")
    endings = sorted(lower["degree17_minimizing_sixteen_row_endings"])
    require(endings == sorted(upper["minimizing_suffixes"]) == sorted(review["minimizers"])
            == sorted(reviews["upper_review"]["minimizing_sixteen_row_endings"]),
            "Minimizing endings differ")
    require(all(jet[:17] == lower["P16_low_to_high"]
                for jet in upper["pure_fixed_target_jets_both_charts"].values()), "Degree-16 prefix differs")
    native_path = archive / index["workers"]["upper"]["source"] / "inputs/native.py"
    compare_model(shared_model, native_path)
    native = run_path(str(native_path))
    selected = reviews["upper_review"]["identity_product_minimizing_attachment_rows"]
    witness, = (item for item in upper["attachments"] if item["rows"] == selected)
    product, rows = native["word_trace"](witness["addresses"])
    pullback = native["conjugate"](native["transpose"](product), native["READER"])
    require(len(native["GATES"]) == 64 and native["PIN"] == NATIVE_PIN
            and product == native["I"] and pullback == native["READER"]
            and rows == selected and rows[-16:] == witness["suffix"] and witness["suffix"] in endings
            and native["lag"]("0" + rows) == witness["entering_lag"],
            "Minimizing native attachment differs")
    return {
        "P16_low_to_high": lower["P16_low_to_high"],
        "degree17_coefficient": COEFFICIENT,
        "strict_gap": lower["strict_gap"],
        "minimizing_sixteen_row_endings": endings,
        "attachments_checked": len(upper["attachments"]),
        "identity_product_witness": witness,
        "native_pin": NATIVE_PIN,
        "phase_miss": "O(eta^9)",
        "word_length": "O(eta^-1)",
        "loss_remainder": "O(eta^18)",
        "fixed_retention_global_crossing": "open",
        "finite_attainment": "open",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for evidence and receipts")
    args = parser.parse_args()
    require(__debug__, "Run with assertions enabled")
    index = read_json(HERE / "inputs.json")
    for pin in index["dependencies"].values():
        verify_pin(HERE / pin["path"], pin)
    helpers = run_path(str(HERE / index["dependencies"]["extractor"]["path"]))
    model = HERE / index["dependencies"]["shared_model"]["path"]
    output = args.output.resolve()
    output.mkdir(parents=True)
    archive = output / "originals"
    verify_pin(HERE / "originals.zip", index["originals_archive"])
    helpers["unpack_archive"](archive, index, HERE / "originals.zip")
    reviews = check_history(archive, index)
    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs = {role: pool.submit(fresh_run, output, archive, index, role) for role in reviews}
        runs = {role: job.result() for role, job in jobs.items()}
    summary = check_calculations(runs, reviews, archive, index, helpers["compare_model"], model)
    exit_records = Counter((archive / name).read_text().strip() for name in index["members"]
                           if name.endswith(("/exit", ".exit")))
    summary.update({"original_members": len(index["members"]), "original_exit_counts": dict(exit_records),
                    "byte_identical_runs": {r: 1 + len(w["matching_receipts"])
                                            for r, w in index["workers"].items()}})
    report = encode(summary)
    (output / "summary.json").write_text(report, encoding="utf-8")
    print(report, end="")


if __name__ == "__main__":
    main()
