"""Replay the independently reviewed degree-16 Pell loss calculations."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
from runpy import run_path
from shutil import copyfile, copytree
import subprocess
import sys

HERE = Path(__file__).resolve().parent
helpers = run_path(str(HERE.parent / "twelfth-order/replay.py"))
digest = helpers["digest"]
read_json = helpers["read_json"]
require = helpers["require"]
COEFFICIENT = "3989643753390221/140737488355328"
GAP = "3/4294967296"
NATIVE_PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
STREAMS = ("stdout", "stderr", "exit")


def encode(value):
    return json.dumps(value, indent=2, sort_keys=True) + "\n"


def verify_context(archive, index):
    reviews = {}
    for role, source in index["sources"].items():
        root = archive / source
        manifest = read_json(root / "inputs/manifest.json")
        if isinstance(manifest, dict):
            manifest = [dict(pin, snapshot=f"inputs/{name}") for name, pin in manifest.items()]
        for pin in manifest:
            snapshot = root / pin["snapshot"]
            name = Path(pin["source"]).relative_to(index["historical_evidence_root"])
            original = archive / name
            require(snapshot.stat().st_size == pin["bytes"]
                    and digest(snapshot) == pin["sha256"] == digest(original), snapshot)

        attempt = archive / index["attempts"][role]
        status = read_json(attempt / "status.json")
        result = read_json(attempt / "result.json")
        stage, verdict = ("review", "approve") if role.endswith("_review") else ("thinking", "propose")
        expected = Path(index["historical_evidence_root"]) / source
        require(set(result) == {"conclusion", "log_ref"} and result["log_ref"]
                and status["stage"] == stage and status["status"] == "COMPLETE"
                and status["work_target"] == str(expected)
                and status["carrier_exit"] == 0
                and status["verdict"] == result["conclusion"]["verdict"] == verdict
                and (attempt / "carrier.exit").read_bytes() == b"0\n"
                and (attempt / "completion.sentinel").read_bytes() == b"complete\n", attempt)
        if stage == "review":
            reviews[role] = result["conclusion"]
    return reviews


def fresh_run(output, root, relative, name, *, script_snapshot=None, python_metadata=False):
    historical = root / relative
    command = read_json(historical / ("invocation.json" if relative.startswith("runs/") else "command.json"))
    argv = command["argv"][1:]
    script_index = int(argv[0] == "-B")
    script = root / Path(argv[script_index]).name
    script_digest = command.get("script_sha256", command.get("checker_sha256"))
    require(digest(root / "inputs/manifest.json") == command["input_manifest_sha256"], name)

    # Use an expendable copy for each run. The phase reviewer writes receipts
    # beside its script, and R601's jets use an earlier exact script snapshot.
    work = output / "work" / name
    def skip_historical_receipts(directory, _names):
        return ("receipts",) if name == "r602-phase" and Path(directory) == root else ()

    copytree(root, work, ignore=skip_historical_receipts)
    entry = work / script.name
    if script_snapshot:
        snapshot = root / script_snapshot
        require(digest(snapshot) == script_digest, snapshot)
        if digest(entry) != script_digest:
            copyfile(snapshot, entry)
    require(digest(entry) == script_digest, entry)
    for filename, expected in command.get("file_argument_sha256", {}).items():
        require(digest(work / filename) == expected, filename)
    argv[script_index] = str(entry)
    argv = [sys.executable, "-B", *argv[script_index:]]
    environment = {"LC_ALL": "C", "PATH": os.defpath, "PYTHONHASHSEED": "0",
                   "TMPDIR": str(output), "PYTHONDONTWRITEBYTECODE": "1"}
    receipt = output / "runs" / name
    receipt.mkdir(parents=True)
    (receipt / "command.json").write_text(encode({
        "argv": argv, "cwd": str(work), "environment": environment,
        "python_version": sys.version, "historical_receipt": str(historical),
        "script_sha256": script_digest, "input_manifest_sha256": command["input_manifest_sha256"],
    }))
    with (receipt / "stdout").open("wb") as stdout, (receipt / "stderr").open("wb") as stderr:
        code = subprocess.run(argv, cwd=work, env=environment, stdin=subprocess.DEVNULL,
                              stdout=stdout, stderr=stderr, check=False).returncode
    (receipt / "exit").write_text(f"{code}\n")
    require(code == 0, f"{name} exited {code}. See {receipt / 'stderr'}")
    for stream in STREAMS:
        fresh = (receipt / stream).read_bytes()
        original = (historical / stream).read_bytes()
        if stream == "stdout" and python_metadata:
            # The archived phase audit includes the interpreter build string.
            observed = json.loads(fresh)["python"]
            require(observed == sys.version, name)
            expected = json.loads(original)["python"]
            fresh = fresh.replace(json.dumps(observed).encode(), json.dumps(expected).encode(), 1)
        require(fresh == original, f"{name} {stream} differs")
    return read_json(receipt / "stdout")


def replay(output, archive, index, model):
    proposals = {role: archive / source for role, source in index["sources"].items()}
    reviews = verify_context(archive, index)
    with ThreadPoolExecutor(max_workers=4) as pool:
        jets_run = pool.submit(fresh_run, output, proposals["matched"], "runs/exact", "r601-matched",
                               script_snapshot="runs/exact/degree16.py")
        native_run = pool.submit(fresh_run, output, proposals["matched"], "runs/native-verified", "r601-native",
                                 script_snapshot="runs/native-verified/degree16.py")
        lower_run = pool.submit(fresh_run, output, proposals["matched_review"], "runs/exact", "r602-matched")
        upper_run = pool.submit(fresh_run, output, proposals["phase_review"], "receipts/independent", "r602-phase",
                                script_snapshot="receipts/independent/audit.input.py", python_metadata=True)
        jets, native, low, high = (run.result() for run in (jets_run, native_run, lower_run, upper_run))

    phase_root = proposals["phase"]
    phase_review = proposals["phase_review"] / "receipts"
    phase_fresh = output / "work/r602-phase/receipts"
    for label in ("r599-replay", "r600-replay", "r601-audit"):
        for stream in STREAMS:
            original = (phase_root / "receipts" / label / stream).read_bytes()
            require(original == (phase_review / label / stream).read_bytes()
                    == (phase_fresh / label / stream).read_bytes(), f"{label} {stream}")

    lower = reviews["matched_review"]
    upper = reviews["phase_review"]
    attachment = high["native"]
    proof_attachment = upper["matching_positive_attachment"]
    best = jets["degree16_minimizing_fifteen_row_endings"]
    reviewed_polynomials = {rows: entry["degree16_polynomial"]
                            for rows, entry in low["matched_phase_polynomials"].items()}
    require(jets["P15_low_to_high"] == low["P15_low_to_high"] == lower["P15_low_to_high"]
            and jets["degree16_polynomials_by_fifteen_row_suffix"] == reviewed_polynomials
            == lower["degree16_polynomials_in_s_low_to_high"]
            and jets["degree16_candidate"] == low["degree16_coefficient"]
            == lower["degree16_coefficient"] == COEFFICIENT
            and jets["degree16_strict_gap"] == low["strict_gap"] == lower["degree16_strict_gap"] == GAP
            and jets["optimized_groups"] == low["all_optimized_groups"] == lower["degree16_optimized_groups"]
            and best == lower["degree16_minimizing_fifteen_row_endings"]
            and jets["optimum_order8_phase"] == low["optimum_W"] == lower["phase"]["optimized_W"]
            == "87001/262144", "Degree-16 jet or phase disagreement")
    require(high["spans"]["final_deficit_exponent"] == 9
            and high["spans"]["strict_margins"] == upper["phase_resolution"]["strict_span_margins_in_tuning_order"]
            and upper["phase_resolution"]["uniform_at_switches"]
            and all(proof_attachment[field] == value for field, value in attachment.items())
            and attachment["pin"] == native["native_pin"] == lower["native_pin"] == NATIVE_PIN
            and attachment["suffix"] in best and attachment["product"] == "I"
            and attachment["pullback"] == "+B", "Reviewed mesh or attachment differs")

    native_path = proposals["matched"] / "inputs/native.py"
    helpers["compare_model"](model, native_path)
    alphabet = run_path(str(native_path))
    product, rows = alphabet["word_trace"](attachment["addresses"])
    pullback = alphabet["conjugate"](alphabet["transpose"](product), alphabet["READER"])
    require(len(alphabet["GATES"]) == 64 and alphabet["PIN"] == NATIVE_PIN
            and product == alphabet["I"] and pullback == alphabet["READER"]
            and rows == attachment["rows"] and rows[-15:] == attachment["suffix"]
            and alphabet["lag"]("0" + rows) == attachment["lag_including_entering_0"]
            and any(witness["addresses"] == attachment["addresses"] and witness["rows"] == rows
                    for witness in native["attachments"][rows[-15:]]["shortest_identity_attachments"]),
            "Native model or witness differs")
    return {
        "approvals": sorted(reviews),
        "P15_low_to_high": low["P15_low_to_high"],
        "coefficient": COEFFICIENT,
        "strict_gap": GAP,
        "matched_suffix_count": len(low["matched_phase_polynomials"]),
        "minimizing_suffixes": best,
        "lower_error": "O(eta^17)",
        "upper_phase_error": "O(eta^9)",
        "upper_loss_error": "O(eta^17)",
        "attachment": attachment,
        "phase_stdout_python_field": high["python"],
        "phase_child_replays": sorted(high["byte_identical_phase_replays"]),
        "global_fixed_retention_crossing": "open",
        "finite_attainment": "open",
        "original_members": len(index["members"]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for evidence and receipts")
    args = parser.parse_args()
    require(__debug__, "Run with assertions enabled")
    output = args.output.resolve()
    index = read_json(HERE / "inputs.json")
    for pin in index["proof_dependencies"].values():
        source = HERE / pin["path"]
        require(source.stat().st_size == pin["bytes"] and digest(source) == pin["sha256"], source)
    model = HERE / index["shared_model"]["path"]
    require(digest(model) == index["shared_model"]["sha256"], model)
    output.mkdir(parents=True)
    archive = output / "originals"
    helpers["unpack_archive"](archive, index, HERE / "originals.zip")
    summary = encode(replay(output, archive, index, model))
    (output / "summary.json").write_text(summary)
    print(summary, end="")


if __name__ == "__main__":
    main()
