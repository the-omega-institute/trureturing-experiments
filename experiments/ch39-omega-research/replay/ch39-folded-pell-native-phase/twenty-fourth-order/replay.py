"""Replay the pinned R617 C23 predecessor and C24 Pell evidence."""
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
PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
C23 = "15846115126991367625575/9223372036854775808"
C24 = "3653751445089615902873721/1180591620717411303424"
WINNER = "00101010101010101010120"
PREDECESSOR_ZIP = {"bytes": 5507816, "sha256": "e2b36935a4c1e6110fa18fd209f8c9e3ac8c9495ab645a0d6897a8c5edb36e14"}
PREDECESSOR_SUMS = "925ee0f661d82c03d7a166e2a964aea8fd502fb7b0105b1050e10db3e992136a"
PREDECESSOR_STDOUT = {
    "standalone": "11e9ab2f4be488db5b31d60c3956e37ab37e35baf272d2a1104e6d92f128039e",
    "full": "909ebd0e86f3794c6c2412799033d2e8e94c4e15976f17f90656dda4a07d02d7",
}
CASES = {
    "slot-first": (["-I", "-B", "audit.py"], "sha256_of_exact_input_bytes", 1, 2),
    "slot-verified": (["-I", "-B", "audit.py"], "sha256_of_exact_input_bytes", 0, 0),
    "slot-final": (["-I", "-B", "audit.py"], "sha256_of_exact_input_bytes", 0, 0),
    "slot-repeat": (["-I", "-B", "audit.py"], "sha256_of_exact_input_bytes", 0, 0),
    "lower": (["-I", "-B", "verify.py", "inputs"], "input_index", 0, 0),
    "upper-first": (["-B", "check.py"], "input_sha256", 1, 4),
    "upper-corrected": (["-B", "check.py"], "input_sha256", 0, 0),
    "upper-repeat": (["-B", "check.py"], "input_sha256", 0, 0),
}
STREAMS = ("stdin", "stdout", "stderr", "exit")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def pin(raw):
    return {"bytes": len(raw), "sha256": sha256(raw).hexdigest()}


def read_json(path):
    return json.loads(path.read_bytes())


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


def safe_relative(name):
    path = Path(name)
    require(not path.is_absolute() and ".." not in path.parts and path.as_posix() == name, name)
    return path


def unpack_originals(destination, index):
    source = HERE / "originals.zip"
    require(pin(source.read_bytes()) == index["originals_archive"], "Originals ZIP digest")
    with ZipFile(source) as archive:
        names = archive.namelist()
        require(len(names) == len(set(names)) and set(names) == index["members"].keys(),
                "Originals ZIP inventory")
        for name, item in index["members"].items():
            path = destination / safe_relative(name)
            raw = archive.read(name)
            require(pin(raw) == item, name)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(raw)


def predecessor_hashes(raw_manifest):
    require(pin(raw_manifest)["sha256"] == PREDECESSOR_SUMS, "Original R617 SHA256SUMS")
    entries = [line.split(maxsplit=1) for line in raw_manifest.decode("ascii").splitlines()]
    expected = {name: digest for digest, name in entries}
    require(len(entries) == len(expected) == 27
            and expected.pop("degree23-certificate.zip") == PREDECESSOR_ZIP["sha256"],
            "Original C23 distribution inventory")
    return expected


def capture(destination, argv, cwd, stdin, inputs):
    destination.mkdir(parents=True)
    env = {"PATH": os.defpath, "LANG": "C.UTF-8", "LC_ALL": "C.UTF-8", "TZ": "UTC",
           "PYTHONHASHSEED": "0", "PYTHONNOUSERSITE": "1", "PYTHONDONTWRITEBYTECODE": "1",
           "TMPDIR": str(destination)}
    (destination / "stdin").write_bytes(stdin)
    write_json(destination / "invocation.json", {
        "argv": argv, "cwd": str(cwd), "environment": env,
        "python_version": sys.version, "stdin": "stdin", "inputs": inputs,
    })
    with (destination / "stdout").open("wb") as stdout, (destination / "stderr").open("wb") as stderr:
        result = subprocess.run(argv, cwd=cwd, env=env, input=stdin, stdout=stdout, stderr=stderr)
    (destination / "exit").write_bytes(f"{result.returncode}\n".encode())
    return result.returncode


def same_streams(fresh, original, streams=STREAMS):
    for stream in streams:
        require((fresh / stream).read_bytes() == (original / stream).read_bytes(),
                f"{fresh.name} {stream} differs from the original")


def replay_predecessor(output, originals, index, python313, dependency_dir):
    base = HERE.parent.parent
    refs = index["predecessor"]
    require(refs["archive"] == PREDECESSOR_ZIP, "Original C23 ZIP pin")
    historical_manifest = originals / safe_relative(refs["manifest"])
    hashes = predecessor_hashes(historical_manifest.read_bytes())
    delivered = refs["delivered"]
    changed = delivered["changed_members"]
    require(len(changed) == 7 and changed.keys() <= hashes.keys(),
            "Delivered C23 member differences")
    inputs = {name: pin((base / safe_relative(name)).read_bytes()) for name in hashes}
    require(all(inputs[name] == changed[name] if name in changed
                else inputs[name]["sha256"] == digest for name, digest in hashes.items()),
            "Delivered and historical C23 member digests")
    for mode, expected_digest in PREDECESSOR_STDOUT.items():
        original = originals / safe_relative(refs[mode])
        require(pin((original / "stdout").read_bytes())["sha256"] == expected_digest
                and (original / "stderr").read_bytes() == b""
                and (original / "exit").read_bytes() == b"0\n", f"R617 C23 {mode} receipt")

    mode = "full" if python313 else "standalone"
    original = originals / safe_relative(refs[mode])
    old_script = HERE.parent / "twenty-third-order/replay.py"
    argv = [sys.executable, "-B", str(old_script), str(output / "c23")]
    if python313:
        argv.extend(["--replay-predecessor", "--python313", str(python313.resolve())])
    if dependency_dir:
        argv.extend(["--dependency-dir", str(dependency_dir.resolve())])
    fresh = output / "runs/c23-predecessor"
    status = capture(fresh, argv, base, (original / "stdin").read_bytes(), inputs)
    require(status == 0, f"C23 predecessor exit {status}. See {fresh / 'stderr'}")
    same_streams(fresh, original, ("stdin", "stderr", "exit"))
    actual = (fresh / "stdout").read_bytes()
    require(pin(actual) == delivered["summary"][mode], "Delivered C23 stdout")
    require((output / "c23/summary.json").read_bytes() == actual,
            "Delivered C23 summary equals stdout")
    historical = read_json(original / "stdout")
    for key in delivered["summary_removed_keys"]:
        del historical[key]
    historical.update(delivered["summary_added_fields"])
    fresh_summary = json.loads(actual)
    require(fresh_summary == historical, "C23 mathematics and receipts match R617")
    return mode, fresh_summary


def replay_case(label, source, output):
    argv_tail, index_key, expected_exit, expected_frames = CASES[label]
    invocation = read_json(source / "invocation.json")
    script = next(arg for arg in argv_tail if arg.endswith(".py"))
    require(invocation["argv"][1:] == argv_tail, label)
    require(invocation.get("python_version", invocation.get("python", "")).split()[0]
            == platform.python_version(), f"{label} historical runtime")
    inputs = {name: pin((source / safe_relative(name)).read_bytes()) for name in invocation[index_key]}
    for name, original in invocation[index_key].items():
        expected = original if isinstance(original, str) else original["sha256"]
        require(inputs[name]["sha256"] == expected, f"{label} input {name}")
        if isinstance(original, dict):
            require(inputs[name]["bytes"] == original["bytes"], f"{label} input size {name}")
    require(script in inputs and "stdin" in inputs
            and {path.relative_to(source).as_posix() for path in source.rglob("*") if path.is_file()}
            == inputs.keys() | {"invocation.json", "stdout", "stderr", "exit"}, f"{label} input inventory")
    for stream, digest in invocation.get("result_sha256", {}).items():
        require(pin((source / safe_relative(stream)).read_bytes())["sha256"] == digest,
                f"{label} original {stream}")

    fresh = output / "runs" / label
    status = capture(fresh, [sys.executable, *argv_tail], source, (source / "stdin").read_bytes(), inputs)
    require(status == expected_exit, f"{label} exit {status}. See {fresh / 'stderr'}")
    same_streams(fresh, source, ("stdin", "stdout", "exit"))
    stderr = (source / "stderr").read_bytes()
    old_frame = b'  File "' + os.fsencode(Path(invocation["cwd"]) / script) + b'", line '
    new_frame = b'  File "' + os.fsencode(source / script) + b'", line '
    relocated, frames = re.subn(rb"^" + re.escape(old_frame), lambda _: new_frame, stderr,
                                flags=re.MULTILINE)
    require(frames == expected_frames and relocated == (fresh / "stderr").read_bytes(),
            f"{label} stderr after traceback relocation")
    return {"exit": status, "traceback_paths_relocated_for_comparison": frames,
            "exact_original_and_fresh_streams_retained": True}


def verify_slot_and_lower(predecessor, slot, lower, upper):
    require(predecessor["native_pin"] == lower["model_commit"] == PIN and predecessor["C23"] == C23,
            "Fixed model and original C23 minimum")
    p23 = predecessor["P23_low_to_high"]
    p24 = lower["P24_lower_low_to_high"]
    require(len(p23) == 24 and p23[-1] == C23 and p24 == [*p23, C24] == upper["losses"]["P24_low_to_high"]
            and slot["terminal"]["P23_low_to_high"] == p23 and slot["terminal"]["C24"] == C24,
            "Exact predecessor and matching degree-24 loss")
    shift = lower["phase_shift_at_eta12"]
    recenter = str(-Fraction(shift)**2 / 8)
    require(shift == str(-4 * Fraction(predecessor["degree12_phase_derivative"]))
            == slot["terminal"]["Y12_eta12_shift"]
            and lower["Y12_low_to_high"] == upper["losses"]["Y12_low_to_high"]
            == [*predecessor["Y11_low_to_high"], shift]
            and recenter == lower["loss_shift_at_eta24"]
            == upper["losses"]["loss_coefficient_shift_from_Y11"] == slot["terminal"]["recenter_correction"],
            "Phase lift and exact loss recentering")

    seams = {"2->2": 8, "2->3": 10, "3->2": 10, "3->3": 12}
    require(upper["addresses"]["common_address_rows"] == seams
            and slot["addresses"]["seams_common_address_and_minimum_zero_rows"]
            == {key: [value, value + 1] for key, value in seams.items()}
            and upper["addresses"]["per_seventh_tile"] == {
                "rows": 17408, "rows_0": 13312, "rows_1": 4096, "lag": 1024},
            "Identity-return slot seams and seventh tile")
    probes = slot["slot_jet_probes"]
    require(len(probes) == 5 and all(p["eta5_phase_coefficients_divided_by_sech2"]
                                     == ["0", "64", "2", "62"] for p in probes)
            and slot["stencil"]["moments_of_V7_minus_U7"] == [0]*7 + [-10569646080]
            and Fraction(slot["stencil"]["P8_monotonic_monomial_upper_bound"]) < 0,
            "Fifth jets, signed moments and sixth-anchor sign")
    require((16384-2)//256 == 63 and upper["packing"]["cutoff_arithmetic_floor"] == 16384
            and upper["addresses"]["lift_guard_contacts"] == 104, "Repaired packing and guard contacts")

    parents = predecessor["degree23_groups"]
    groups = lower["degree24_classes"]
    jets = lower["degree24_loss_jets_at_Y12"]
    increments = lower["degree24_predecessor_increments"]
    candidates = {row + parent for row in "012" for parent in parents[0]["endings"]}
    require(lower["degree23_classes"] == parents and groups == upper["losses"]["groups"]
            and len(candidates) == 12 and candidates == jets.keys() == increments.keys()
            == upper["addresses"]["shortest_positive_lifts"].keys()
            == {ending for group in groups for ending in group["endings"]}, "Complete C24 suffix cut")
    require([group["gap_from_minimum"] for group in groups] ==
            ["0", "3/281474976710656", "2045/17592186044416", "32723/281474976710656"]
            and [len(group["endings"]) for group in groups] == [4, 2, 4, 2], "Four degree-24 classes")
    for group in groups:
        coefficient = group["coefficient"]
        require(Fraction(coefficient) - Fraction(C24) == Fraction(group["gap_from_minimum"])
                and all(jets[ending] == [*p23, coefficient] for ending in group["endings"]),
                "Exact suffix ranking")
    require(WINNER in groups[0]["endings"] and all(
        Fraction(increments[ending]) == Fraction(1, 2**(46 if ending[0] == "2" else 48))
        for ending in candidates), "Center and side predecessor increments")
    constant = lower["length_and_transfer_checks"]["equal_phase_transfer_constant"]
    require(constant == 18 * 3**23, "Word-uniform equal-phase loss transfer")
    return {
        "C23": C23, "C24": C24, "P24_low_to_high": p24, "Y12_low_to_high": lower["Y12_low_to_high"],
        "exact_slot_seam": {"common_addresses": seams, "eta5_probes": len(probes),
                            "pairs_at_cutoff": 63, "guard_to_attachment_contacts": 104},
        "lower": {"losses": ["signed", "absolute"], "suffix_classes": groups,
                  "equal_phase_transfer_constant": constant, "word_uniform_remainder": "O(eta^25)"},
    }


def replay_upper(mode, output, upper_source):
    files = [HERE / "check_upper.py", upper_source / "inputs/pinned.lean",
             upper_source / "inputs/r615_recompute.py", upper_source / "inputs/r616_seams.py",
             output / "runs/upper-corrected/stdout"]
    fresh = output / "runs" / f"upper-{mode}"
    status = capture(fresh, [sys.executable, "-B", str(files[0]), mode, str(files[-1]),
                             str(upper_source / "inputs")], HERE, b"",
                     {str(path): pin(path.read_bytes()) for path in files})
    require(status == 0 and (fresh / "stderr").read_bytes() == b"",
            f"Upper {mode} check. See {fresh / 'stderr'}")
    return read_json(fresh / "stdout")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="fresh directory for replay receipts")
    parser.add_argument("--python313", type=Path, help="also rerun inherited C22 and earlier checks")
    parser.add_argument("--dependency-dir", type=Path, help="optional directory for inherited dependencies")
    args = parser.parse_args()
    if args.dependency_dir and not args.python313:
        parser.error("--dependency-dir requires --python313")
    require(__debug__ and platform.python_implementation() == "CPython"
            and platform.python_version() == "3.11.2", "Use CPython 3.11.2 with assertions enabled")
    index = read_json(HERE / "inputs.json")
    require(index["schema_version"] == 1 and index["cases"].keys() == CASES.keys(), "Receipt inventory")
    output = args.output.resolve()
    output.mkdir(parents=True)
    originals = output / "originals"
    unpack_originals(originals, index)

    predecessor_mode, predecessor = replay_predecessor(
        output, originals, index, args.python313, args.dependency_dir)
    sources = {label: originals / safe_relative(path) for label, path in index["cases"].items()}
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = {label: pool.submit(replay_case, label, source, output) for label, source in sources.items()}
        receipts = {label: job.result() for label, job in jobs.items()}

    runs = output / "runs"
    same_streams(runs / "slot-final", runs / "slot-repeat")
    same_streams(runs / "slot-final", runs / "slot-verified")
    same_streams(runs / "upper-corrected", runs / "upper-repeat")
    summary = verify_slot_and_lower(predecessor, read_json(runs / "slot-final/stdout"),
                                    read_json(runs / "lower/stdout"), read_json(runs / "upper-corrected/stdout"))
    for mode in ("signed", "absolute"):
        result = replay_upper(mode, output, sources["upper-corrected"])
        require(result["C24"] == C24 and result["P24_low_to_high"] == summary["P24_low_to_high"]
                and result["suffix23"] == WINNER and result["loss"] == mode, f"{mode} upper bound")
        summary[f"{mode}_upper"] = result
    summary.update({
        "native_pin": PIN, "original_members": len(index["members"]), "receipts": receipts,
        "predecessor": {"mode": predecessor_mode, "archive": PREDECESSOR_ZIP,
                        "historical_members_verified": 26,
                        "delivered_commit": index["predecessor"]["delivered"]["commit"],
                        "delivered_member_differences": 7},
        "scope": "Both finite-word infima have the degree-24 expansion as eta tends to zero from above.",
        "unresolved": ["fixed-retention global crossing", "finite attainment", "exact fixed-retention switches"],
    })
    write_json(output / "summary.json", summary)
    sys.stdout.buffer.write((output / "summary.json").read_bytes())


if __name__ == "__main__":
    main()
