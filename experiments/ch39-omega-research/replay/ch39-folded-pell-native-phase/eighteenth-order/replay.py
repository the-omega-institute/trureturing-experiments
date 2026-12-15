"""Replay the degree-18 Pell approvals and their original numerical evidence."""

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
C18 = "415450938806449365/4503599627370496"
NATIVE_PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
STREAMS = ("stdout", "stderr", "exit")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def pin(raw):
    return {"bytes": len(raw), "sha256": sha256(raw).hexdigest()}


def read_json(path):
    return json.loads(path.read_bytes())


def write_json(path, record):
    path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def check_history(archive, index):
    history = Path(index["historical_evidence_root"])
    for name in index["source_manifests"]:
        manifest = archive / name
        for path, original in read_json(manifest).items():
            retained = manifest.parent / path
            source = archive / Path(original["source"]).relative_to(history)
            require(pin(retained.read_bytes()) == {k: original[k] for k in ("bytes", "sha256")}
                    and source.read_bytes() == retained.read_bytes(), retained)

    conclusions = {}
    for role, worker in index["workers"].items():
        attempt = archive / worker["attempt"]
        status = read_json(attempt / "status.json")
        result = read_json(attempt / "result.json")
        require(set(result) == {"conclusion", "log_ref"} and isinstance(result["log_ref"], str)
                and result["log_ref"] and status["status"] == status["reason_code"] == "COMPLETE"
                and status["execution_failure"] is None and status["carrier_exit"] == 0
                and status["stage"] == worker["stage"]
                and status["work_target"] == str(history / worker["source"])
                and status["verdict"] == result["conclusion"]["verdict"] == worker["verdict"]
                and (attempt / "carrier.exit").read_bytes() == b"0\n"
                and (attempt / "completion.sentinel").read_bytes() == b"complete\n", attempt)
        conclusions[role] = result["conclusion"]
    return conclusions


def replay_case(label, case, archive, output, history, env):
    historical = archive / case["receipt"]
    invocation = read_json(historical / "invocation.json")
    snapshot = historical / case["snapshot"]
    entry = archive / Path(invocation["argv"][-1]).relative_to(history)
    digest = invocation.get("script_sha256") or invocation["script"]["sha256"]
    require(snapshot.read_bytes() == entry.read_bytes()
            and pin(entry.read_bytes())["sha256"] == digest, snapshot)
    cwd = archive / Path(invocation["cwd"]).relative_to(history)
    # The original Python flags and inline launcher, where present, stay intact.
    argv = [sys.executable, *invocation["argv"][1:-1], str(entry)]
    receipt = output / "runs" / label
    receipt.mkdir(parents=True)
    environment = {**env, "TMPDIR": str(receipt)}
    write_json(receipt / "invocation.json", {
        "argv": argv, "cwd": str(cwd), "environment": environment, "python": sys.version,
        "script_sha256": digest, "historical_receipt": case["receipt"],
    })
    run = subprocess.run(argv, cwd=cwd, env=environment, stdin=subprocess.DEVNULL,
                         capture_output=True, check=False)
    streams = {"stdout": run.stdout, "stderr": run.stderr, "exit": f"{run.returncode}\n".encode()}
    for name, raw in streams.items():
        (receipt / name).write_bytes(raw)
    require(run.returncode == 0, f"{label} exited {run.returncode}. See {receipt / 'stderr'}")
    for previous in [historical, *(archive / ref for ref in case.get("compare", []))]:
        for name, raw in streams.items():
            require(raw == (previous / name).read_bytes(), f"{label} differs from {previous / name}")
    return read_json(receipt / "stdout")


def verify_calculations(runs, conclusions, native, predecessor, phase):
    lower = runs["r605-lower"]
    upper = runs["r605-mesh"]
    jets = runs["r604-jets"]
    lower_review = conclusions["r605-lower"]
    upper_review = conclusions["r605-mesh"]
    require(lower["minimum_C18"] == jets["minimum_C18"] == lower_review["minimum_C18"]
            == upper_review["refined_mesh"]["C18"] == C18, "Degree-18 minimum differs")
    require(lower["P17_low_to_high"] == jets["P17_low_to_high"] == lower_review["P17_low_to_high"]
            == predecessor["P16_low_to_high"] + [predecessor["degree17_coefficient"]],
            "Degree-17 prefix differs")
    require(lower["Y9_low_to_high"] == jets["Y9_low_to_high"]
            == lower_review["phase"]["Y9_low_to_high"], "Ninth-order center differs")
    rankings = {ending: group["value"] for group in lower["degree18_groups"] for ending in group["endings"]}
    require(len(rankings) == 12 and rankings == upper["coefficients_at_y9"], "Ending rankings differ")
    attachments = upper["minimizing_attachments"]
    require(sorted(attachments) == lower_review["minimizing_endings"]
            and attachments == upper_review["native_attachments"]["minimizing_attachments"]
            and phase["native_pin"] == native["PIN"] == NATIVE_PIN
            and phase["root"]["f5_at_x_star"] == "positive" and len(native["GATES"]) == 64,
            "Approved native attachment set differs")
    for ending, witness in attachments.items():
        product, rows = native["word_trace"](witness["addresses"])
        pullback = native["conjugate"](native["transpose"](product), native["READER"])
        require(rows == witness["rows"] and rows.endswith(ending) and rankings[ending] == C18
                and product == tuple(tuple(map(Fraction, row)) for row in witness["product"])
                and pullback == native["READER"]
                and native["lag"]("0" + rows) == witness["entering_lag"], ending)
    return {
        "C18": C18, "P17_low_to_high": lower["P17_low_to_high"],
        "Y9_low_to_high": lower["Y9_low_to_high"], "gap": lower["degree18_gap"],
        "matched_terminal_residuals": lower["matched_full_residuals_checked"],
        "rankings": lower["degree18_groups"], "minimizing_attachments": attachments,
        "native_pin": NATIVE_PIN, "phase_deficit": "O(eta^(19/2))",
        "word_length": "O(eta^-1)", "loss_remainder": "O(eta^19)",
        "fixed_retention_global_crossing": "open", "finite_attainment": "open",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="fresh directory for extracted evidence and receipts")
    parser.add_argument("--dependency-dir", type=Path, help="directory with SymPy 1.14.0 and mpmath 1.3.0")
    args = parser.parse_args()
    require(__debug__, "Run with assertions enabled")
    index = read_json(HERE / "inputs.json")
    for record in index["dependencies"].values():
        require(pin((HERE / record["path"]).read_bytes()) ==
                {key: record[key] for key in ("bytes", "sha256")}, record["path"])
    env = {"PATH": os.defpath, "LC_ALL": "C", "PYTHONHASHSEED": "0", "PYTHONNOUSERSITE": "1"}
    if args.dependency_dir:
        env["PYTHONPATH"] = str(args.dependency_dir.resolve())
    if os.name == "nt" and "SystemRoot" in os.environ:
        env["SystemRoot"] = os.environ["SystemRoot"]
    subprocess.run([sys.executable, "-B", "-c",
                    "import sympy, mpmath; assert (sympy.__version__, mpmath.__version__) == ('1.14.0', '1.3.0')"],
                   cwd=HERE, env=env, check=True)
    output = args.output.resolve()
    output.mkdir(parents=True)
    archive = output / "originals"
    originals = HERE / "originals.zip"
    require(pin(originals.read_bytes()) == index["originals_archive"], originals)
    helpers = run_path(str(HERE / index["dependencies"]["extractor"]["path"]))
    helpers["unpack_archive"](archive, index, originals)
    predecessor = read_json(archive / index["predecessor"]["receipt"])
    conclusions = check_history(archive, index)
    native_path = archive / index["native"]
    helpers["compare_model"](HERE / index["dependencies"]["shared_model"]["path"], native_path)
    (output / "runs").mkdir()
    history = Path(index["historical_evidence_root"])
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = {label: pool.submit(replay_case, label, case, archive, output, history, env)
                for label, case in index["cases"].items()}
        runs = {label: job.result() for label, job in jobs.items()}
    summary = verify_calculations(runs, conclusions, run_path(str(native_path)), predecessor, runs["r604-addressed"])
    exits = {name: int((archive / name).read_bytes()) for name in index["members"]
             if name.endswith(("/exit", ".exit"))}
    summary.update({
        "original_members": len(index["members"]),
        "original_exit_counts": dict(Counter(exits.values())),
        "historical_nonzero_receipts": {name: code for name, code in exits.items() if code},
        "byte_identical_receipts": {label: 1 + len(case.get("compare", []))
                                    for label, case in index["cases"].items()},
        "predecessor": index["predecessor"],
        "worker_statuses": {role: f"{worker['attempt']}/status.json"
                            for role, worker in index["workers"].items()},
    })
    write_json(output / "summary.json", summary)
    sys.stdout.write((output / "summary.json").read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
