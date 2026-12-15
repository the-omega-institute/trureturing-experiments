"""Replay the exact R622 and R623 C27 checks using a C26 replay directory."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from shutil import copytree
from zipfile import ZipFile
import json
import os
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
LOWER = Path("r622/c27-lower")
UPPER = Path("r622/c27-upper/replay")
LOWER_REVIEW = Path("r623/c27-lower-independent/replay")
UPPER_REVIEW = Path("r623/c27-upper-independent")
PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
C27 = Fraction(1373174357077153206768748539, 2**76)
STREAMS = ("stdin", "stdout", "stderr", "exit")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return sha256(data).hexdigest()


def read_json(path):
    return json.loads(path.read_bytes())


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


def relative(name):
    path = Path(name)
    require(path.parts and not path.is_absolute() and ".." not in path.parts
            and "\\" not in name and path.as_posix() == name, f"Invalid relative path {name}")
    return path


def materialize(index, predecessor, output):
    archive_path = HERE / "originals.zip"
    require(digest(archive_path.read_bytes()) == index["originals_zip_sha256"], "C27 archive digest")
    seen = set()
    reused = 0
    with ZipFile(archive_path) as archive:
        inventory = {key for key, item in index["originals"].items() if "c26" not in item}
        require(set(archive.namelist()) == inventory and len(archive.namelist()) == len(inventory),
                "C27 ZIP inventory")
        for key, record in index["originals"].items():
            if "c26" in record:
                source = predecessor / "originals" / relative(record["c26"])
                data = source.read_bytes()
                reused += len(record["paths"])
            else:
                data = archive.read(key)
            require(len(data) == record["bytes"] and digest(data) == key,
                    f"Size or SHA-256 of {record['paths'][0]}")
            for name in record["paths"]:
                path = relative(name)
                require(path not in seen, f"Duplicate original path {name}")
                seen.add(path)
                path = output / path
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(data)
    return {"logical_files": len(seen), "c26_aliases": reused,
            "c26_unique_members": len(index["originals"]) - len(inventory),
            "new_unique_members": len(inventory)}


def capture(fresh, invocation, cwd, argv, stdin, inputs):
    environment = {"PATH": os.defpath, "LC_ALL": "C.UTF-8", "TZ": "UTC",
                   "PYTHONHASHSEED": "0", "PYTHONNOUSERSITE": "1", "TMPDIR": str(fresh)}
    write_json(fresh / "invocation.json", {
        "argv": argv, "cwd": str(cwd), "environment": environment, "python": sys.version,
        "executable_sha256": digest(Path(sys.executable).read_bytes()),
        "historical_invocation_sha256": digest(invocation.read_bytes()),
        "inputs": inputs, "stdin_sha256": digest(stdin), "launcher_sha256": digest(Path(__file__).read_bytes()),
    })
    (fresh / "stdin").write_bytes(stdin)
    with (fresh / "stdout").open("wb") as stdout, (fresh / "stderr").open("wb") as stderr:
        status = subprocess.run(argv, cwd=cwd, env=environment, input=stdin, stdout=stdout, stderr=stderr).returncode
    (fresh / "exit").write_bytes(f"{status}\n".encode())
    return status


def compare_streams(fresh, historical, old_cwd, cwd, exit_code, expected_frames):
    for stream in ("stdin", "stdout", "exit"):
        require((fresh / stream).read_bytes() == (historical / stream).read_bytes(),
                f"{fresh.name} {stream}")
    stderr = (historical / "stderr").read_bytes()
    frame_prefix = rb'^  File "' + re.escape(os.fsencode(old_cwd)) + rb'/'
    expected, frames = re.subn(frame_prefix, lambda _: b'  File "' + os.fsencode(cwd) + b'/',
                               stderr, flags=re.MULTILINE)
    if fresh.name == "jets-initial":
        # The recorded command attempted to execute a directory without __main__.py.
        old_error = os.fsencode(old_cwd / "jets")
        new_error = os.fsencode(cwd / "jets")
        expected = (os.fsencode(sys.executable) + b": can't find '__main__' module in '"
                    + new_error + b"'\n")
        require(stderr.endswith(b": can't find '__main__' module in '" + old_error + b"'\n"),
                "Historical missing __main__ error")
    require((fresh / "exit").read_bytes() == f"{exit_code}\n".encode()
            and frames == expected_frames and (fresh / "stderr").read_bytes() == expected,
            f"{fresh.name} stderr or exit. Raw receipts are under {fresh}")


def replay(originals, runs, group, name, exit_code, frames):
    fresh = runs / group / name
    fresh.mkdir(parents=True)
    if group == "lower":
        historical = cwd = originals / LOWER / name
    elif group == "lower-review":
        historical = originals / LOWER_REVIEW / name
        cwd = fresh / "workspace"
        copytree(historical, cwd)
    elif group == "upper":
        historical = originals / UPPER / name
        cwd = originals / UPPER
        if (historical / "checker.py").is_file():
            cwd = fresh / "workspace"
            copytree(originals / UPPER, cwd)
            (cwd / "jets.py").write_bytes((historical / "checker.py").read_bytes())
            if (historical / "capture.py").is_file():
                (cwd / "capture.py").write_bytes((historical / "capture.py").read_bytes())
    else:
        historical = originals / UPPER_REVIEW / name
        cwd = historical.parent

    invocation = historical / ("command.json" if group == "upper-review" else "invocation.json")
    record = read_json(invocation)
    old_cwd = Path(record["cwd"])
    argv = [sys.executable, *record["argv"][1:]]
    stdin = (historical / "stdin").read_bytes()
    if group == "upper-review":
        inputs = {"audit.py": record["source_sha256"]}
        require(digest((historical / "audit.py").read_bytes()) == inputs["audit.py"], f"{name} checker")
        input_root = (originals / UPPER.parent) if name == "run-1" else cwd / "inputs"
        argv[-2:] = [str(historical / "audit.py"), str(input_root)]
        for field, expected in read_json(historical / "stdout")["input_sha256"].items():
            files = {"pinned": "replay/inputs/r620/replay/inputs/pinned.lean",
                     "prior_jet": "replay/inputs/r620/replay/jets/stdout",
                     "prior_native": "replay/inputs/r620/replay/native/stdout",
                     "r622_claim": "envelope.ready.json"}
            require(digest((input_root / files[field]).read_bytes()) == expected, f"{name} {field} input")
            inputs[files[field]] = expected
    else:
        if group == "upper":
            argv[-1] = str(cwd / Path(argv[-1]).name)
            inputs = record["files_sha256"]
        else:
            require(digest(stdin) == record["stdin"]["sha256"], f"{name} historical stdin")
            inputs = {path: data["sha256"] for path, data in record["inputs"].items()}
        for path, expected in inputs.items():
            require(digest((cwd / relative(path)).read_bytes()) == expected, f"{name} input {path}")

    status = capture(fresh, invocation, cwd, argv, stdin, inputs)
    require(status == exit_code, f"{group}/{name} exit {status}. See {fresh / 'stderr'}")
    compare_streams(fresh, historical, old_cwd, cwd, exit_code, frames)
    return {"exit": status, "checked_invocation_inputs": len(inputs),
            "stderr_frame_relocations": frames, "historical_invocation": str(invocation.relative_to(originals)),
            "fresh_receipt": str(fresh.relative_to(runs.parent))}


def reconcile(c26, runs):
    def result(case):
        return read_json(runs / case / "stdout")

    lower = result("lower/replay-corrected")
    jets = result("upper/jets")
    native = result("upper/native")
    lower_review = result("lower-review/verified")
    upper_review = result("upper-review/run-2")
    upper_jets = upper_review["jets"]
    require(all(item["model_commit"] == c26["native_pin"] == PIN
                for item in (lower, jets, native, lower_review, upper_review)), "Native model commit")
    polynomial = lower["P27_low_to_high"]
    require(len(polynomial) == 28 and polynomial[:-1] == c26["P26_low_to_high"]
            and polynomial == jets["selected_P27_low_to_high"] == lower_review["P27_low_to_high"]
            == upper_jets["selected_P27"] and Fraction(polynomial[27]) == C27
            and str(C27) == lower["C27"] == jets["selected_C27"] == lower_review["C27"]
            == upper_jets["selected_C27"], "All 28 coefficients against the C26 prefix and both reviews")
    require(c26["Y13_low_to_high"] == lower["Y13_low_to_high"] == lower_review["Y13_low_to_high"]
            == jets["terminal_phase_Y13_low_to_high"]
            and c26["degree26_classes"] == lower["fixed_degree26_groups"]
            == lower_review["degree26_classes"], "C26 phase target and suffix frontier")
    groups = lower["degree27_classes"]
    require(groups == jets["degree27_classes"] == lower_review["degree27_classes"] == upper_jets["degree27_classes"]
            and [(Fraction(g["gap_from_minimum"]), len(g["endings"])) for g in groups] ==
            [(0, 4), (Fraction(3, 2**54), 2), (Fraction(5117, 2**50), 4), (Fraction(81875, 2**54), 2)],
            "Degree-27 suffix classes")
    parents = set(c26["degree26_classes"][0]["endings"])
    children = {ending for group in groups for ending in group["endings"]}
    require(len(parents) == 4 and children == {row + parent for row in "012" for parent in parents}
            and children == native["shortest_lifts"].keys() == upper_review["native"]["shortest_lifts"].keys(),
            "Twelve C27 children and native lifts")
    require(parents | children == lower["all_jets"].keys() == jets["records"].keys()
            == lower_review["jets"].keys() == upper_jets["checks"].keys(), "Sixteen matched jets")
    for word, reference in lower["all_jets"].items():
        producer, independent = jets["records"][word], upper_jets["checks"][word]
        require(reference["matched_loss"] == producer["loss_jet"] == lower_review["jets"][word]["matched_loss"]
                == independent["loss"][:28] and len(independent["loss"]) == 29,
                f"Matched loss through degree 27 for {word}")
        derivative = reference["phase_derivative_through_degree_13"]
        require(derivative == producer["derivative_at_Y13_through_degree_13"]
                == lower_review["jets"][word]["phase_derivative_through_degree_13"]
                == independent["phase_derivative_at_Y13"] == ["0"] * 14, f"Stationarity for {word}")

    parent = jets["selected_parent"]
    attachment = lower["attachment_replay"][parent]
    require(attachment == lower_review["attachments"][parent], "Independent lower selected attachment")
    for other in (native["reused_r620_attachments"][parent], upper_review["native"]["selected"]):
        keys = ("addresses", "centers", "doubled_terminal_product", "lag", "reader_pullback", "rows", "sides")
        require(all(other[key] == attachment[key] for key in keys)
                and other["last_26"] == attachment["suffix26"] == jets["selected_last_26"]
                and attachment["suffix26"] in groups[0]["endings"], "Positive minimizing native lift")
    transfer = lower["transfer"]
    require(transfer["mass_constant"] == lower_review["transfer"]["R622_constant"]
            == native["counts"]["depth_26_error_bound_constant"] == upper_review["counts"]["physical_error_constant"]
            == 18 * 3**26 and transfer["remainder_order"] == 28, "Equal-phase transfer")
    anchor = native["eighth_anchor_and_moments"]
    phase = upper_review["phase"]
    require(anchor["tanh_bracket"] == phase["tanh_anchor_bracket"]
            and anchor["eighth_difference_moments"] == phase["eighth_moments"]
            and Fraction(jets["first_r620_witness"]["gap"]) == Fraction(5117, 2**50),
            "Eighth bank and earlier attachment controls")
    return {
        "C27": str(C27), "P27_low_to_high": polynomial, "model_commit": PIN,
        "Y13_low_to_high": c26["Y13_low_to_high"], "degree27_classes": groups,
        "matched_jets": len(lower["all_jets"]), "selected_attachment": attachment,
        "earlier_attachment_gap": jets["first_r620_witness"]["gap"], "transfer": transfer,
        "claim_scope": "Both finite-word infima as eta tends to zero from above in the fixed Pell model",
        "unresolved": ["fixed-retention global crossing", "finite attainment", "exact switches"],
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for the expanded originals and receipts")
    parser.add_argument("--c26-receipts", type=Path, required=True, help="existing portable C26 replay output")
    args = parser.parse_args()
    require(__debug__ and sys.implementation.name == "cpython" and sys.version_info[:3] == (3, 11, 2),
            "Use CPython 3.11.2 with assertions enabled")
    c26, output = args.c26_receipts.resolve(), args.output.resolve()
    index = read_json(HERE / "inputs.json")
    require(index["schema"] == 1, "C27 input schema")
    prior_bytes = (c26 / "summary.json").read_bytes()
    require(digest(prior_bytes) == index["c26"]["summary_sha256"], "C26 replay summary SHA-256")
    output.mkdir()
    originals, runs = output / "originals", output / "runs"
    summary = {"inputs": materialize(index, c26, originals), "c26": index["c26"]}
    cases = {
        "lower": [("replay-initial", 1, 3), ("replay", 1, 3), ("replay-corrected", 0, 0)],
        "upper": [("jets-initial", 1, 0), ("jets-target-initial", 1, 2),
                  ("jets-first-exact", 0, 0), ("jets", 0, 0), ("native", 0, 0)],
        "lower-review": [("exact", 1, 3), ("verified", 0, 0)],
        "upper-review": [("run-1", 0, 0), ("run-2", 0, 0)],
    }
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = {f"{group}/{name}": pool.submit(replay, originals, runs, group, name, status, frames)
                for group, checks in cases.items() for name, status, frames in checks}
        summary["receipts"] = {case: job.result() for case, job in jobs.items()}
    summary.update(reconcile(json.loads(prior_bytes), runs))
    write_json(output / "summary.json", summary)
    print(json.dumps({"summary": str(output / "summary.json"), "C27": summary["C27"],
                      "receipts": len(summary["receipts"]),
                      "historical_failures_reproduced": sum(bool(v["exit"]) for v in summary["receipts"].values())}))


if __name__ == "__main__":
    main()
