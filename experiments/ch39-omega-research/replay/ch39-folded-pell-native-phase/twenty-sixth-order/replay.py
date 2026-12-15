"""Replay the R620 producer and R621 independent C26 receipts."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
import io
import json
import os
from pathlib import Path
import platform
import re
from runpy import run_path
from shutil import copytree
import subprocess
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
LOWER = "r620/c26-lower"
UPPER = "r620/c26-upper"
INDEPENDENT_LOWER = "r621/c26-lower-independent"
INDEPENDENT_UPPER = "r621/c26-upper-independent"
PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
C25_MANIFEST = "53e8ad494fa2473f54e67a10eac7d14f3b50e37424ad2b73a76d5e82b2b05aec"
C25_ARCHIVE = "70c0c09afa023a3cea8ae403dc50dcadafda2908fec583f11e47edb8edfb0d46"
C26 = Fraction(381729128261329194155258345, 2**75)
CASE_LAYOUT = {
    "lower": (f"{LOWER}/replay", f"{LOWER}/replay", 0, 0),
    "lower-verification": (LOWER, f"{LOWER}/verification", 0, 0),
    "upper-jets": (f"{UPPER}/replay", f"{UPPER}/replay/jets", 0, 0),
    "upper-native": (f"{UPPER}/replay", f"{UPPER}/replay/native", 0, 0),
    "independent/lower-exact": (f"{INDEPENDENT_LOWER}/replay", f"{INDEPENDENT_LOWER}/replay/exact", 0, 0),
    "independent/lower-comparison": (f"{INDEPENDENT_LOWER}/replay", f"{INDEPENDENT_LOWER}/replay/comparison", 0, 0),
    "independent/upper-jets": (INDEPENDENT_UPPER, f"{INDEPENDENT_UPPER}/independent-receipts/jets", 0, 0),
    "independent/native-first": (INDEPENDENT_UPPER, f"{INDEPENDENT_UPPER}/independent-receipts/native", 1, 5),
    "independent/native-second": (INDEPENDENT_UPPER, f"{INDEPENDENT_UPPER}/independent-receipts/native-verified", 1, 3),
    "independent/native-final": (INDEPENDENT_UPPER, f"{INDEPENDENT_UPPER}/independent-receipts/native-final", 0, 0),
}
ADAPTERS = {"lower-verification", "independent/lower-comparison"}


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def digest(data):
    return sha256(data).hexdigest()


def pin(data):
    return {"bytes": len(data), "sha256": digest(data)}


def read_json(path):
    return json.loads(path.read_bytes())


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")


def extract(data, inventory, destination):
    destination.mkdir()
    with ZipFile(io.BytesIO(data)) as archive:
        members = archive.namelist()
        require(len(members) == len(inventory) and set(members) == inventory.keys(),
                f"Archive inventory for {destination.name}")
        for name in members:
            relative = Path(name)
            require(relative.as_posix() == name and not relative.is_absolute()
                    and ".." not in relative.parts and "\\" not in name, f"Unsafe archive path {name}")
            contents = archive.read(name)
            require(digest(contents) == inventory[name], f"Member SHA-256 of {name}")
            path = destination / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(contents)


def verify_dependency_dir(directory, inventory):
    require(directory.is_dir(), f"Dependency directory {directory}")
    actual = set()
    for root, dirs, files in os.walk(directory):
        if "__pycache__" in dirs:
            dirs.remove("__pycache__")
        root = Path(root)
        for name in dirs:
            require(not (root / name).is_symlink(), f"Symlinked dependency directory {root / name}")
        for name in files:
            path = root / name
            require(path.is_file() and not path.is_symlink(), f"Dependency file {path}")
            actual.add(path.relative_to(directory).as_posix())
    require(actual == inventory.keys(), f"Dependency source inventory in {directory}")
    for name, expected in inventory.items():
        require(digest((directory / name).read_bytes()) == expected, f"Dependency SHA-256 of {name}")


def historical_inputs(case, invocation, cwd, originals):
    workspace_pins = invocation.get("input_sha256_from_workspace")
    if workspace_pins is not None:
        locations = {cwd.parent / name: expected for name, expected in workspace_pins.items()}
    elif "inputs" in invocation:
        locations = {cwd / name: item["sha256"] for name, item in invocation["inputs"].items()}
    elif case.startswith("independent/"):
        historical_root = Path(invocation["cwd"])
        locations = {
            cwd / Path(name).relative_to(historical_root): expected
            for name, expected in invocation["input_sha256"].items()
            if name != invocation["executable_realpath"]
        }
    else:
        locations = {cwd / name: expected for name, expected in invocation["input_sha256"].items()}
    results = {}
    for path, expected in locations.items():
        data = path.read_bytes()
        require(digest(data) == expected, f"{case} input {path}")
        results[path.relative_to(originals).as_posix()] = pin(data)
    return results


def adapted_verification(mode, script, producer):
    """Translate the archived workspace identity in memory for two metadata checks."""
    if mode == "lower-verification":
        verify = run_path(str(script))["verify"]
        state = verify.__globals__
        read = state["read_json"]

        def read_relocated(path):
            result = read(path)
            if path == state["RUN"] / "invocation.json":
                old_root = read(producer / "verification/invocation.json")["cwd"]
                require(Path(result["cwd"]) == Path(old_root) / "replay", "Historical lower replay cwd")
                result["cwd"] = str(state["RUN"])
            return result

        state["read_json"] = read_relocated
        result = verify()
    else:
        audit = run_path(str(script))["audit"]
        state = audit.__globals__
        archive, historic = state["ARCHIVE"], state["ORIGIN"]
        local = script.parent / "exact"
        cwd_map = {
            archive / "replay/invocation.json": (historic / "replay", producer / "replay"),
            archive / "verification/invocation.json": (historic, producer),
            local / "invocation.json": (None, local.parent),
        }
        read = state["read"]

        def read_relocated(path):
            result = read(path)
            if path in cwd_map:
                old, new = cwd_map[path]
                if old is None:
                    old = Path(result["capture_cwd"]) / "replay"
                require(Path(result["cwd"]) == old, f"Historical cwd of {path}")
                result["cwd"] = str(new)
            return result

        state.update(ORIGIN=producer, read=read_relocated)
        result = audit()
    print(json.dumps(result, indent=2, sort_keys=mode != "lower-verification", allow_nan=False))


def replay_case(case, originals, output, dependencies, dependency_input, index):
    cwd_member, recorded_member, expected_exit, expected_frames = CASE_LAYOUT[case]
    cwd, recorded = originals / cwd_member, originals / recorded_member
    invocation_file = recorded / "invocation.json"
    historical = read_json(invocation_file)
    inputs = historical_inputs(case, historical, cwd, originals)
    old_argv = historical["argv"]
    script = cwd / Path(old_argv[-1]).name
    require(old_argv[1:-1] == ["-B"] and script.is_file(), f"Historical script for {case}")
    require(str(script.relative_to(originals)) in inputs, f"Historical script digest for {case}")
    source_label = "/".join(cwd_member.split("/")[:2])
    historical_cwd = Path(index["sources"][source_label]) / Path(cwd_member).relative_to(source_label)
    require(Path(historical["cwd"]) == historical_cwd, f"Historical invocation cwd for {case}")
    require(Path(old_argv[-1]) in (Path(script.name), historical_cwd / script.name),
            f"Historical invocation script for {case}")

    fresh = output / "runs" / case
    fresh.mkdir(parents=True)
    stdin = (recorded / "stdin").read_bytes()
    (fresh / "stdin").write_bytes(stdin)
    env = {"PATH": os.defpath, "LC_ALL": "C.UTF-8", "TZ": "UTC",
           "PYTHONHASHSEED": "0", "PYTHONNOUSERSITE": "1", "TMPDIR": str(fresh)}
    if Path(old_argv[-1]).is_absolute():
        argv = [sys.executable, "-B", str(script)]
    else:
        argv = [sys.executable, "-B", script.name]
    if case in ADAPTERS:
        if case == "lower-verification":
            cwd = fresh / "workspace"
            copytree(script.parent, cwd)
            script = cwd / script.name
        argv = [sys.executable, "-B", str(Path(__file__).resolve()), "--adapt",
                case, str(script), str(originals / LOWER)]
    if case == "independent/upper-jets":
        env.update(PYTHONPATH=str(dependencies), SYMPY_GROUND_TYPES="python",
                   PYTHONPYCACHEPREFIX=str(fresh / "pycache"))
    write_json(fresh / "invocation.json", {
        "argv": argv, "cwd": str(cwd), "environment": env, "python": sys.version,
        "executable_realpath": str(Path(sys.executable).resolve()),
        "executable_sha256": digest(Path(sys.executable).read_bytes()),
        "historical_invocation": pin(invocation_file.read_bytes()),
        "historical_receipt": recorded_member, "original_member_inputs": inputs,
        "launcher_sha256": digest(Path(__file__).read_bytes()), "stdin": pin(stdin),
        "dependencies": dependency_input if "PYTHONPATH" in env else None,
    })
    with (fresh / "stdout").open("wb") as stdout, (fresh / "stderr").open("wb") as stderr:
        status = subprocess.run(argv, cwd=cwd, input=stdin, stdout=stdout, stderr=stderr, env=env).returncode
    (fresh / "exit").write_bytes(f"{status}\n".encode())

    require(status == expected_exit, f"{case} exited {status}. See {fresh / 'stderr'}")
    for stream in ("stdin", "stdout", "exit"):
        require((fresh / stream).read_bytes() == (recorded / stream).read_bytes(), f"{case} {stream}")
    old_stderr = (recorded / "stderr").read_bytes()
    frame_prefix = rb'^  File "' + re.escape(os.fsencode(historical_cwd)) + rb'/'
    expected_stderr, frames = re.subn(frame_prefix, lambda _: b'  File "' + os.fsencode(cwd) + b'/',
                                      old_stderr, flags=re.MULTILINE)
    require(frames == expected_frames and (fresh / "stderr").read_bytes() == expected_stderr,
            f"{case} traceback path relocation and stderr")
    return {"exit": status, "traceback_frames_relocated_for_comparison": frames,
            "metadata_adapter": case in ADAPTERS, "historical_receipt": recorded_member,
            "fresh_receipt": f"runs/{case}"}


def compare(originals, fresh, index):
    def result(case):
        return read_json(fresh / "runs" / case / "stdout")

    producer, upper, native = map(result, ("lower", "upper-jets", "upper-native"))
    lower, jets, addresses = map(result, ("independent/lower-exact", "independent/upper-jets",
                                         "independent/native-final"))
    prior = originals / "predecessor/c25"
    predecessor = read_json(prior / "summary.json")
    require(index["predecessor"]["archive"]["sha256"] == C25_ARCHIVE
            and index["predecessor"]["manifest_sha256"] == C25_MANIFEST
            and digest((prior / "SHA256SUMS").read_bytes()) == C25_MANIFEST
            and (prior / "replay/exit").read_bytes() == b"0\n"
            and (prior / "replay/stderr").read_bytes() == b"", "Frozen C25 receipt and manifest")
    require(predecessor["native_pin"] == producer["model_commit"] == upper["model_commit"]
            == lower["model_commit"] == PIN, "Model pin")
    polynomial = lower["P26_low_to_high"]
    require(len(polynomial) == 27 and Fraction(polynomial[-1]) == C26
            and predecessor["P25_low_to_high"] == polynomial[:-1]
            and producer["P26_lower_low_to_high"] == upper["P26_low_to_high"]
            == jets["P26_low_to_high"] == polynomial, "All 27 coefficients")
    parent_groups = lower["degree25_groups"]
    require(predecessor["degree25_classes"] == parent_groups == upper["degree25_classes"]
            and [[group["coefficient"], group["endings"]] for group in parent_groups]
            == jets["parent_rankings"]["25"], "C25 parent groups")
    phase = lower["Y13_low_to_high"]
    require(phase == producer["Y13_low_to_high"] == upper["Y13_low_to_high"]
            == jets["Y13_low_to_high"], "Common phase target")
    groups = lower["eligible_degree26_groups"]
    require(groups == upper["degree26_classes"] == producer["degree26_groups_with_minimal_C25"]
            and [Fraction(group["gap_from_minimum"]) for group in groups]
            == [0, Fraction(3, 2**52), Fraction(4093, 2**48), Fraction(65491, 2**52)]
            and [len(group["endings"]) for group in groups] == [4, 2, 4, 2], "C26 suffix classes")
    candidates = {suffix for group in groups for suffix in group["endings"]}
    require(candidates == jets["suffixes"].keys() == native["positive_lifts"].keys()
            == addresses["address"]["lifts"].keys(), "Twelve jets and positive lifts")
    require(lower["jets"] == producer["loss_coefficients_low_to_high"]
            and len(lower["jets"]) == 48
            and all(len(jet) == 28 for record in lower["jets"].values() for jet in record.values()),
            "Lower jets for 12 parents and 36 children at two phase targets")
    lifts = {}
    for suffix in sorted(candidates):
        jet, exact = jets["suffixes"][suffix], lower["jets"][suffix]["Y13"]
        require(jet["C26"] == exact[26] and Fraction(jet["gap"]) == Fraction(exact[26]) - C26
                and jet["slope_at_Y12"] == lower["phase_derivative_at_Y12_eta13"]
                and all(jet["displacement_controls"][sign] == "1/8" for sign in ("-1", "1")),
                f"Cross-gauge coefficient and phase controls for {suffix}")
        lift = native["positive_lifts"][suffix]
        independent_lift = addresses["address"]["lifts"][suffix]
        require(all(lift[key] == independent_lift[key]
                    for key in ("addresses", "rows", "sides", "centers", "lag", "parity"))
                and lift["doubled_terminal_product"] == independent_lift["doubled_product"]
                and lift["reader_pullback"] == "+B" and lift["rows"].endswith(suffix),
                f"Positive attachment for {suffix}")
        if suffix in groups[0]["endings"]:
            lifts[suffix] = lift

    bank, root = addresses["bank"], native["root_and_stencil"]
    require(root["P8_at_bracket_ends"] == bank["P8_sign_values_on_eighth_bracket"]
            and root["P9_lower_on_bracket"] == bank["P9_lower_on_eighth_bracket"]
            and root["eighth_difference_moments"] == bank["stencil_moments"]["8"]
            and bank["dyadic_packing"]["8"]["minimum"] == native["arithmetic_cutoff_floor"] == 8192
            and bank["dyadic_packing"]["8"]["final_deficit_order"] == 14, "Eighth bank arithmetic")
    require(bank["matched_25_row_transfer_constant"] == native["equal_phase_transfer"]["constant"]
            == lower["transfer"]["R620_constant"] == 18 * 3**25, "Matched 25-row transfer")
    require(jets["dependency"] == "1.14.0"
            and addresses["switches"]["all_lift_minimum_terminal_cut_coefficient"] == "147/2",
            "Upper processor dependency and corrected terminal-cut bound")
    for label in ("jets", "native"):
        for stream in ("stdin", "stdout", "stderr", "exit"):
            require((originals / INDEPENDENT_UPPER / "R620-rerun" / label / stream).read_bytes()
                    == (originals / UPPER / "replay" / label / stream).read_bytes(),
                    f"R621 historical R620 rerun {label} {stream}")

    return {"native_pin": PIN, "P26_low_to_high": polynomial, "C26": str(C26),
            "Y13_low_to_high": phase, "degree26_classes": groups, "minimizing_lifts": lifts,
            "lower_jets_per_phase": 48, "upper_displacement_controls_per_sign": len(candidates),
            "eighth_bank": bank["dyadic_packing"]["8"],
            "phase_scope": {"seventh_one_sided_miss_order": 13, "eighth_one_sided_miss_order": 14,
                            "O_eta27_loss_phase_tolerance": "27/2",
                            "pure_phase_cost_order": 28, "physical_transfer_order": 27,
                            "combined_small_eta_cutoff": "existential"},
            "claim_scope": "Expansion of both finite-word infima as eta tends to zero from above",
            "unresolved": ["fixed-retention global crossing", "finite attainment at fixed retention",
                           "exact fixed-retention switches"],
            "predecessor_scope": "Frozen C25 receipt, polynomial and frontier checked",
            "books_verification": "hosted CI only"}


def main():
    if sys.argv[1:2] == ["--adapt"]:
        _, _, mode, script, producer = sys.argv
        require(mode in ADAPTERS, "Known historical adapter")
        adapted_verification(mode, Path(script), Path(producer))
        return

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--dependency-dir", type=Path,
                        help="external pinned SymPy 1.14.0 and mpmath 1.3.0 source tree")
    args = parser.parse_args()
    output = args.output.resolve()
    require(__debug__ and platform.python_implementation() == "CPython"
            and sys.version_info[:3] == (3, 11, 2),
            "Replay requires CPython 3.11.2 with assertions enabled")
    output.mkdir()
    index = read_json(HERE / "inputs.json")
    original_bytes = (HERE / "originals.zip").read_bytes()
    require(pin(original_bytes) == index["archives"]["originals.zip"], "Originals archive pin")
    originals = output / "originals"
    extract(original_bytes,
            {name: item["sha256"] for name, item in index["originals"].items()}, originals)
    require(all((originals / name).stat().st_size == item["bytes"]
                for name, item in index["originals"].items()), "Original member sizes")
    vendor_path = originals / INDEPENDENT_UPPER / "vendor-sha256.json"
    inventory = read_json(vendor_path)["sha256"]
    if args.dependency_dir is None:
        dependency_bytes = (HERE / "dependencies.zip").read_bytes()
        archive_pin = index["archives"]["dependencies.zip"]
        require(pin(dependency_bytes) == archive_pin, "Dependency archive pin")
        dependencies = output / "dependencies"
        extract(dependency_bytes, inventory | index["dependency_licenses"], dependencies)
        dependency_input = {"archive": archive_pin}
    else:
        dependencies = args.dependency_dir.resolve()
        verify_dependency_dir(dependencies, inventory)
        dependency_input = {"source_dir": str(dependencies), "members_verified": len(inventory),
                            "inventory": pin(vendor_path.read_bytes())}
    with ThreadPoolExecutor(max_workers=4) as pool:
        tasks = {case: pool.submit(replay_case, case, originals, output, dependencies,
                                   dependency_input, index)
                 for case in CASE_LAYOUT}
        receipts = {case: future.result() for case, future in tasks.items()}

    summary = compare(originals, output, index)
    summary["receipts"] = receipts
    summary["original_members_verified"] = len(index["originals"])
    summary["dependency_members_verified"] = len(inventory)
    write_json(output / "summary.json", summary)
    print(json.dumps({"summary": str(output / "summary.json"), "receipts": len(receipts),
                      "expected_failures": sum(bool(receipt["exit"]) for receipt in receipts.values())}))


if __name__ == "__main__":
    main()
