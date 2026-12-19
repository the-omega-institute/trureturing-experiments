"""Replay R618 producer and R619 independent C25 receipts."""
import argparse
from fractions import Fraction
import os
from pathlib import Path
import platform
import re
from runpy import run_path
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
REGISTRY = HERE.parent.parent
C24_REPLAY = HERE.parent / "twenty-fourth-order/replay.py"
C24_REPLAY_SHA256 = "7d458f5f5bd4d12acb89e001298793b305fc03aa22a7cc2dd341e9bdbe8f9d1b"
C24_ZIP = {"bytes": 5914583, "sha256": "11f28f78c01df2a7ef5b842888d8c21d0f86ce490bab45fcb28436d37e9bada0"}
C24_SUMS = "9ddf91dbc0d7a194fa1fcd7b48cb6caf8440f5da2e41e8c18d2e92553239e373"
PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
C25 = "6602135370126709463648755/1180591620717411303424"
CASES = {
    "lower-first": ("c25-lower/replay", "input.py", 1),
    "lower-corrected": ("c25-lower/replay-verified", "input.py", 0),
    "upper-exact": ("c25-seventh-bank-upper/replay/exact", "check.py", 0),
    "upper-expanded": ("c25-seventh-bank-upper/replay/verified", "check.py", 0),
}
INDEPENDENT = {
    "lower/verify": ("lower/replay", "verify.py", 0, 0, 0),
    "native-upper/addresses-first": ("native-upper/replay/addresses-first", "addresses.py", 1, 3, 0),
    "native-upper/addresses-second": ("native-upper/replay/addresses-second", "addresses.py", 0, 0, 0),
    "native-upper/jets-first": ("native-upper/replay/jets-first", "jets.py", 1, 4, 3),
    "native-upper/jets-second": ("native-upper/replay/jets-second", "jets.py", 0, 0, 0),
    "native-upper/jets-final": ("native-upper/replay/jets-final", "jets.py", 0, 0, 0),
    "native-upper/switches-first": ("native-upper/replay/switches-first", "switches.py", 1, 3, 0),
    "native-upper/switches-second": ("native-upper/replay/switches-second", "switches.py", 1, 2, 0),
    "native-upper/switches-final": ("native-upper/replay/switches-final", "switches.py", 0, 0, 0),
    "native-upper/switches-certified": ("native-upper/replay/switches-certified", "switches.py", 0, 0, 0),
    "native-upper/remainder-final": ("native-upper/replay/remainder-final", "remainder.py", 0, 0, 0),
}


def verify_predecessor(index, originals, helpers):
    require, pin, safe_relative = (helpers[key] for key in ("require", "pin", "safe_relative"))
    prior = index["predecessor"]
    require(prior["archive"] == C24_ZIP, "R618 C24 archive pin")
    manifest = (originals / safe_relative(prior["manifest"])).read_bytes()
    require(pin(manifest)["sha256"] == C24_SUMS, "R618 C24 manifest pin")
    entries = [line.split(maxsplit=1) for line in manifest.decode("ascii").splitlines()]
    hashes = {name: digest for digest, name in entries}
    require(len(entries) == len(hashes) == 32
            and hashes.pop("degree24-certificate.zip") == C24_ZIP["sha256"], "R618 C24 inventory")
    changed = prior["delivered"]["changed_members"]
    require(len(changed) == 10 and changed.keys() <= hashes.keys(),
            "Delivered C24 member differences")
    inputs = {name: pin((REGISTRY / safe_relative(name)).read_bytes()) for name in hashes}
    require(all(inputs[name] == changed[name] if name in changed
                else inputs[name]["sha256"] == historical for name, historical in hashes.items()),
            "C24 historical and delivered member hashes")
    return inputs


def verify_receipt_inputs(source, script, helpers):
    require, pin, safe_relative, read_json = (
        helpers[key] for key in ("require", "pin", "safe_relative", "read_json")
    )
    invocation = read_json(source / "invocation.json")
    require(invocation["argv"][1:] == ["-B", script], f"{source}: invocation")
    expected = invocation["input_sha256"]
    inputs = {name: pin((source / safe_relative(name)).read_bytes()) for name in expected}
    require({name: item["sha256"] for name, item in inputs.items()} == expected,
            f"{source}: input hashes")
    require({script, "stdin"} <= inputs.keys()
            and {p.relative_to(source).as_posix() for p in source.rglob("*") if p.is_file()}
            == inputs.keys() | {"invocation.json", "stdout", "stderr", "exit"},
            f"{source}: receipt inventory")
    for name, digest in invocation.get("result_sha256", {}).items():
        require(pin((source / safe_relative(name)).read_bytes())["sha256"] == digest,
                f"{source}: archived {name}")
    return invocation, inputs


def replay_case(label, originals, output, helpers):
    relative, script, expected_exit = CASES[label]
    source = originals / relative
    require, capture, same_streams = (
        helpers[key] for key in ("require", "capture", "same_streams")
    )
    invocation, inputs = verify_receipt_inputs(source, script, helpers)
    fresh = output / "runs" / label
    status = capture(fresh, [sys.executable, *invocation["argv"][1:]], source,
                     (source / "stdin").read_bytes(), inputs)
    require(status == expected_exit, f"{label}: exit {status}. See {fresh / 'stderr'}")
    same_streams(fresh, source, ("stdin", "stdout", "exit"))
    original_stderr = (source / "stderr").read_bytes()
    if label == "lower-first":
        old = rb'^  File "' + re.escape(os.fsencode(invocation["cwd"])) + rb'/'
        replacement = b'  File "' + os.fsencode(source) + b'/'
        expected_stderr, frames = re.subn(old, lambda _: replacement, original_stderr,
                                          flags=re.MULTILINE)
        require(frames == 3, "Three historical lower traceback frames")
    else:
        expected_stderr, frames = original_stderr, 0
    require((fresh / "stderr").read_bytes() == expected_stderr, f"{label}: stderr comparison")
    return {"exit": status, "traceback_frames_relocated_in_comparison": frames}


def compare_producers(previous, lower, exact, upper, require):
    p24 = previous["P24_low_to_high"]
    p25 = [*p24, C25]
    require(previous["native_pin"] == lower["model_commit"] == exact["model_commit"]
            == upper["model_commit"] == PIN, "Fixed native model pin")
    require(len(p24) == 25 and p25 == lower["P25_lower_low_to_high"]
            == exact["P25_low_to_high"] == upper["P25_low_to_high"]
            and p24 == lower["P24_low_to_high"] and exact["C25"] == upper["C25"] == C25,
            "Agreement through degree 25")
    classes24 = previous["lower"]["suffix_classes"]
    classes25 = lower["degree25_classes"]
    require(classes24 == lower["degree24_classes"] == exact["degree24_classes"] == upper["degree24_classes"]
            and classes25 == exact["degree25_classes"] == upper["degree25_classes"],
            "Original C24 classes and producer agreement on C25 classes")
    candidates = {row + suffix for row in "012" for suffix in classes24[0]["endings"]}
    lower_jets = lower["degree25_loss_jets_at_Y12"]
    upper_jets = upper["candidate_jets_at_Y12"]
    require(len(candidates) == 12 and candidates == lower_jets.keys() == upper_jets.keys()
            == upper["shortest_positive_lifts"].keys()
            == {suffix for group in classes25 for suffix in group["endings"]}
            and exact["candidate_jets_at_Y12"] == upper_jets, "Twelve candidate jets and lifts")
    for group in classes25:
        coefficient = group["coefficient"]
        require(Fraction(coefficient) - Fraction(C25) == Fraction(group["gap_from_minimum"])
                and all(lower_jets[suffix][:26] == upper_jets[suffix][:26] == [*p24, coefficient]
                        for suffix in group["endings"]), "Producer jet and coefficient agreement")
    winners = upper["degree25_minimizing_lifts"]
    require(len(winners) == 4 and winners.keys() == set(classes25[0]["endings"])
            and winners == exact["degree25_minimizing_lifts"]
            and all(lift["reader_pullback"] == "+B" and lift["suffix24"] == suffix
                    for suffix, lift in winners.items()), "Four minimizing positive lifts")
    require(previous["Y12_low_to_high"] == lower["Y12_low_to_high"]
            == exact["Y12_low_to_high"] == upper["Y12_low_to_high"]
            and lower["Y13_low_to_high"] == exact["Y13_low_to_high"] == upper["Y13_low_to_high"]
            and lower["loss_shift_at_eta26"] == upper["eta26_loss_recenter_from_Y12"]
            and lower["scalar_checks"]["transfer_constant"] == upper["terminal_transfer"]["bound_constant"],
            "Phase and equal-terminal-phase transfer agreement")
    sample = upper["lift_counts_at_shared_floor"]
    require(sample["eta"] == "1/6327518887936" and sample["counts"].keys() == candidates,
            "Count sample at one shared retention")
    return {
        "native_pin": PIN, "C25": C25, "P25_low_to_high": p25,
        "losses": ["signed", "absolute"], "degree25_classes": classes25,
        "minimizing_lifts": winners,
        "count_sample": {"eta": sample["eta"], "attachments": len(candidates)},
        "claim_scope": "Expansion of both finite-word infima as eta tends to zero from above.",
        "unresolved": ["fixed-retention global crossing", "finite attainment at fixed retention",
                       "exact fixed-retention switches", "degree-26 loss coefficient"],
    }


def independent_inputs(receipt, script, helpers):
    if script == "verify.py":
        invocation, inputs = verify_receipt_inputs(receipt, script, helpers)
        return invocation, receipt, inputs
    require, pin, safe_relative, read_json = (
        helpers[key] for key in ("require", "pin", "safe_relative", "read_json")
    )
    invocation = read_json(receipt / "invocation.json")
    source = receipt / "snapshot"
    require(invocation["argv"][1:] == ["-B", script] and invocation["stdin"] == "stdin"
            and bool(invocation["pythonpath"]) == (script == "jets.py"), str(receipt))
    expected = invocation["sha256"]
    inputs = {name: pin((source / safe_relative(name)).read_bytes()) for name in expected}
    require({name: item["sha256"] for name, item in inputs.items()} == expected
            and script in inputs
            and {p.relative_to(source).as_posix() for p in source.rglob("*") if p.is_file()}
            == inputs.keys(), f"{receipt}: exact upper snapshot")
    return invocation, source, inputs


def independent_case(label, originals, output, dependencies, helpers):
    relative, script, status, source_frames, dependency_frames = INDEPENDENT[label]
    receipt = originals / "independent" / relative
    require, pin, same_streams, write_json = (
        helpers[key] for key in ("require", "pin", "same_streams", "write_json")
    )
    original, cwd, inputs = independent_inputs(receipt, script, helpers)
    fresh = output / "runs/independent" / label
    fresh.mkdir(parents=True)
    stdin = (receipt / "stdin").read_bytes()
    (fresh / "stdin").write_bytes(stdin)
    argv = [sys.executable, *original["argv"][1:]]
    env = {"PATH": os.defpath, "LANG": "C.UTF-8", "LC_ALL": "C.UTF-8", "TZ": "UTC",
           "PYTHONHASHSEED": "0", "PYTHONNOUSERSITE": "1", "PYTHONDONTWRITEBYTECODE": "1",
           "TMPDIR": str(fresh), "SYMPY_GROUND_TYPES": "python"}
    if script == "jets.py":
        env["PYTHONPATH"] = str(dependencies)
    write_json(fresh / "invocation.json", {
        "argv": argv, "cwd": str(cwd), "environment": env, "python_version": sys.version,
        "stdin": "stdin", "stdin_pin": pin(stdin), "inputs": inputs,
        "historical_invocation": pin((receipt / "invocation.json").read_bytes()),
    })
    with (fresh / "stdout").open("wb") as stdout, (fresh / "stderr").open("wb") as stderr:
        result = subprocess.run(argv, cwd=cwd, env=env, input=stdin, stdout=stdout, stderr=stderr)
    (fresh / "exit").write_bytes(f"{result.returncode}\n".encode())
    require(result.returncode == status, f"{label}: exit {result.returncode}. See {fresh / 'stderr'}")
    same_streams(fresh, receipt, ("stdin", "stdout", "exit"))
    expected_stderr = (receipt / "stderr").read_bytes()
    mappings = [(original["cwd"], cwd, source_frames)]
    if script == "jets.py":
        mappings.append((original["pythonpath"], dependencies, dependency_frames))
    for old, new, count in mappings:
        pattern = rb'^  File "' + re.escape(os.fsencode(old)) + rb'/'
        replacement = b'  File "' + os.fsencode(new) + b'/'
        expected_stderr, frames = re.subn(pattern, lambda _: replacement, expected_stderr,
                                          flags=re.MULTILINE)
        require(frames == count, f"{label}: historical traceback frame count")
    require((fresh / "stderr").read_bytes() == expected_stderr, f"{label}: stderr comparison")
    return {"exit": status, "traceback_source_frames_relocated": source_frames,
            "traceback_dependency_frames_relocated": dependency_frames}


def compare_independent(originals, output, index, producer_lower, producer_upper, summary, helpers):
    read_json, require = (helpers[key] for key in ("read_json", "require"))
    runs = output / "runs/independent"
    lower, jets, addresses, switches, remainder = (
        read_json(runs / label / "stdout") for label in ("lower/verify", "native-upper/jets-final",
        "native-upper/addresses-second", "native-upper/switches-certified", "native-upper/remainder-final")
    )
    reviews = {name: read_json(originals / check["completion"] / "result.json")["conclusion"]
               for name, check in index["independent_checks"].items()}
    lower_review, upper_review = reviews["lower"], reviews["native_upper"]
    classes = summary["degree25_classes"]
    p25 = summary["P25_low_to_high"]
    upper_coefficient = upper_review["C25"]
    require(all(review["verdict"] == "approve" for review in reviews.values())
            and lower["model_commit"] == jets["model_pin"] == upper_review["model_commit"] == PIN
            and lower["P25_lower_low_to_high"] == jets["P25"] == upper_review["P25_low_to_high"] == p25
            and Fraction(upper_coefficient["numerator"], upper_coefficient["denominator"]) == Fraction(C25)
            and upper_coefficient["denominator"] == 2**upper_coefficient["denominator_power_of_two"] == 2**70
            and lower_review["lower_bound"]["coefficient_C25_lower"] == C25,
            "R619 review verdicts, model pin and all twenty-six P25 coefficients")
    require(lower["degree25_classes"] == jets["rank25"] == upper_review["degree25_classes"] == classes
            and lower["degree24_classes"] == jets["rank24"] == producer_lower["degree24_classes"]
            and [Fraction(group["gap_from_minimum"]) for group in classes]
            == [0, Fraction(3, 2**50), Fraction(2557, 2**46), Fraction(40915, 2**50)],
            "R619 classes and exact degree-25 gaps")
    require(lower["Y12_low_to_high"] == jets["Y12"] == producer_upper["Y12_low_to_high"]
            and lower["Y13_low_to_high"] == producer_upper["Y13_low_to_high"]
            and lower["degree25_predecessor_increments"] == jets["increments"]
            == producer_upper["degree25_predecessor_increments"]
            and jets["slope_at_Y12"] == producer_upper["eta13_phase_slopes_at_Y12"],
            "R619 phase targets and exact predecessor increments")
    producer_jets = producer_lower["degree25_loss_jets_at_Y12"]
    child_jets = lower["child_loss_jets_at_Y12"]
    require(len(child_jets) == 12 and child_jets.keys() == producer_jets.keys()
            and all(child_jets[name][:26] == jet[:26] for name, jet in producer_jets.items()),
            "R619 twelve phase-matched jets through degree 25")
    transfer = 18 * 3**24
    require(remainder["mass_transfer_constant"] == producer_upper["terminal_transfer"]["bound_constant"]
            == lower["scalar_checks"]["suffix_checks"]["24"]["R618_transfer_constant"] == transfer
            and lower_review["lower_bound"]["one_sided_common_K"] == 9 * 3**24,
            "R619 equal-terminal-phase transfer and lower one-sided bound")
    lifts = summary["minimizing_lifts"]
    require(addresses["lifts"] == upper_review["positive_lifts"] == lifts
            and addresses["tile_lift_contacts"] == upper_review["seventh_bank"]["tile_lift_contacts_tested"] == 64
            and addresses["coarse_composites"] == upper_review["switches"]["actual_coarse_composites"] == 896
            and switches["parity_and_floor_symbolic_cases"] == upper_review["switches"]["combinatorial_cases"] == 576
            and addresses["old_rows"][-24:] in classes[2]["endings"]
            and upper_review["old_attachment_gap"] == classes[2]["gap_from_minimum"]
            and jets["bank_sign"]["gamma_range"] == upper_review["seventh_bank"]["gamma_interval"],
            "R619 matching addressed lifts, contact checks and seventh-bank gain")
    samples = switches["simultaneous_K_N_B0"]
    center = samples[1]
    counts = producer_upper["lift_counts_at_shared_floor"]["counts"]
    for name in lifts:
        row = counts[name]
        require(center["attachments_m_n_clusters_free"][name]
                == [row["m"], row["n"], row["clusters"], row["free_sides"]],
                f"R619 simultaneous-floor attachment {name}")
    require(len(samples) == 3 and set(center["attachments_m_n_clusters_free"]) == lifts.keys()
            and center["eta"] == summary["count_sample"]["eta"]
            and Fraction(samples[0]["eta"]) < Fraction(center["eta"]) < Fraction(samples[2]["eta"])
            and all(samples[0][key] == center[key] == samples[2][key] + 1 for key in ("K", "N", "B0")),
            "R619 finite floor probes on both sides of 136^-6")
    return {
        "claim_status": "R619 independent lower and upper reviews approved. Candidate for root acceptance.",
        "independent_checks": index["independent_checks"],
        "equal_phase_transfer_constant": transfer,
        "independent_floor_sample": {"eta": [row["eta"] for row in samples],
                                     "attachments": sorted(lifts)},
        "lower_one_sided_remainder_constant": lower_review["lower_bound"]["one_sided_common_K"],
        "upper_remainder_constant": upper_review["effective_remainder"]["K_up"],
        "uniformity": {"lower": "One constant for both losses and every finite length, including zero.",
                       "upper": "Positive native word of length below 31/eta for every sufficiently small real eta > 0, including coincident count changes.",
                       "cutoff": "Inherited coarse through sixth bracket and placement smallness remains uninstantiated numerically."},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="fresh directory for exact replay receipts")
    parser.add_argument("--dependency-dir", type=Path, required=True,
                        help="directory containing SymPy 1.14.0 and mpmath 1.3.0")
    parser.add_argument("--python313", type=Path,
                        help="also run the inherited C23 through C19 checks")
    args = parser.parse_args()
    if not (__debug__ and platform.python_implementation() == "CPython"
            and platform.python_version() == "3.11.2"):
        parser.error("Use CPython 3.11.2 with assertions enabled")
    from hashlib import sha256
    if sha256(C24_REPLAY.read_bytes()).hexdigest() != C24_REPLAY_SHA256:
        raise ValueError("Pinned C24 replay digest")
    helpers = run_path(str(C24_REPLAY))
    require, pin, same_streams, capture, write_json, read_json, safe_relative = (
        helpers[key] for key in ("require", "pin", "same_streams", "capture",
                                 "write_json", "read_json", "safe_relative")
    )
    index = read_json(HERE / "inputs.json")
    require(index["schema_version"] == 2 and index["cases"] == {
        name: str(case[0]) for name, case in CASES.items()
    }, "C25 input index")
    output = args.output.resolve()
    output.mkdir(parents=True)
    dependencies = args.dependency_dir.resolve()
    probe = (
        "from pathlib import Path; import sys, sympy, mpmath; "
        "assert (sympy.__version__, mpmath.__version__) == ('1.14.0', '1.3.0'); "
        "assert all(Path(module.__file__).resolve().is_relative_to(sys.argv[1]) "
        "for module in (sympy, mpmath)); print(sympy.__version__, mpmath.__version__)"
    )
    probe_dir = output / "runs/dependency-check"
    probe_dir.mkdir(parents=True)
    probe_env = {"PATH": os.defpath, "PYTHONPATH": str(dependencies), "PYTHONNOUSERSITE": "1",
                 "SYMPY_GROUND_TYPES": "python", "TMPDIR": str(probe_dir)}
    probe_argv = [sys.executable, "-B", "-c", probe, str(dependencies)]
    write_json(probe_dir / "invocation.json", {"argv": probe_argv, "cwd": str(probe_dir),
                                            "environment": probe_env, "python_version": sys.version})
    result = subprocess.run(probe_argv, cwd=probe_dir, env=probe_env, input=b"", capture_output=True)
    for name, raw in {"stdin": b"", "stdout": result.stdout, "stderr": result.stderr,
                      "exit": f"{result.returncode}\n".encode()}.items():
        (probe_dir / name).write_bytes(raw)
    require(result.returncode == 0, f"Dependency check failed. See {probe_dir / 'stderr'}")
    originals = output / "originals"
    archive_path = HERE / "originals.zip"
    require(pin(archive_path.read_bytes()) == index["originals_archive"], "C25 originals ZIP digest")
    with ZipFile(archive_path) as archive:
        names = archive.namelist()
        require(len(names) == len(set(names)) and set(names) == index["members"].keys(),
                "C25 originals inventory")
        for name, expected in index["members"].items():
            raw = archive.read(name)
            require(pin(raw) == expected, name)
            destination = originals / safe_relative(name)
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_bytes(raw)

    predecessor_inputs = verify_predecessor(index, originals, helpers)
    predecessor = index["predecessor"]
    delivered = predecessor["delivered"]
    historical = originals / safe_relative(predecessor["receipt"])
    fresh = output / "runs/c24-predecessor"
    mode = "full" if args.python313 else "standalone"
    argv = [sys.executable, "-B", str(C24_REPLAY), str(output / "c24")]
    if args.python313:
        argv.extend(["--python313", str(args.python313.resolve()),
                     "--dependency-dir", str(dependencies)])
    status = capture(fresh, argv, REGISTRY, (historical / "stdin").read_bytes(), predecessor_inputs)
    require(status == 0, f"C24 predecessor exit {status}. See {fresh / 'stderr'}")
    same_streams(fresh, historical, ("stdin", "stderr", "exit"))
    actual = (fresh / "stdout").read_bytes()
    require(pin(actual) == delivered["summary"][mode]["pin"], "Delivered C24 stdout")
    require((output / "c24/summary.json").read_bytes() == actual,
            "Delivered C24 summary equals stdout")
    expected = read_json(historical / "stdout")
    expected["predecessor"] = delivered["summary"][mode]["lineage"]
    require(read_json(fresh / "stdout") == expected, "C24 mathematics and receipts match R618")
    with ThreadPoolExecutor(max_workers=len(CASES)) as pool:
        jobs = {label: pool.submit(replay_case, label, originals, output, helpers) for label in CASES}
        receipts = {label: job.result() for label, job in jobs.items()}
    lower, exact, upper = (read_json(output / "runs" / label / "stdout") for label in
                           ("lower-corrected", "upper-exact", "upper-expanded"))
    summary = compare_producers(read_json(fresh / "stdout"), lower, exact, upper, require)
    with ThreadPoolExecutor(max_workers=6) as pool:
        jobs = {label: pool.submit(independent_case, label, originals, output, dependencies, helpers)
                for label in INDEPENDENT}
        independent = {label: job.result() for label, job in jobs.items()}
    summary.update(compare_independent(originals, output, index, lower, upper, summary, helpers))
    summary.update({"predecessor": C24_ZIP,
                    "c24_historical_members_verified": len(predecessor_inputs),
                    "c24_delivered_commit": delivered["commit"],
                    "c24_delivered_member_differences": len(delivered["changed_members"]),
                    "c24_predecessor_mode": mode,
                    "receipts": receipts, "independent_receipts": independent})
    write_json(output / "summary.json", summary)
    sys.stdout.buffer.write((output / "summary.json").read_bytes())


if __name__ == "__main__":
    main()
