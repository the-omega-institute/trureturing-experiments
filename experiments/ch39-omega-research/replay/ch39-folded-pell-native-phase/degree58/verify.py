"""Verify the Chapter 39 package and replay its exact certificates."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys


DEGREE58 = Path(__file__).resolve().parent
ROOT = DEGREE58.parent
POSITIVE = DEGREE58 / "c58-positive-tile"
PRIOR = POSITIVE / "inputs/sshx-r656-forward-models.3kzpVUKf"
JET = POSITIVE / "inputs/sshx-r657-portable-boundaries.oDCY95ku/c58-separating-jet"
AUDIT = DEGREE58 / "c58-uniform-audit"
ENVIRONMENT = {"PATH": os.defpath, "LC_ALL": "C", "TZ": "UTC", "PYTHONHASHSEED": "0"}
PYTHON = [sys.executable, "-s", "-B"]


def run(stage, capture):
    name, cwd, argv, expected = stage
    result = subprocess.run(argv, cwd=cwd, env=ENVIRONMENT, stdin=subprocess.DEVNULL,
                            capture_output=True, check=False)
    expected_bytes = expected.read_bytes() if expected is not None else None
    matches = result.stdout == expected_bytes if expected is not None else None
    if capture is not None:
        (capture / f"{name}.stdout").write_bytes(result.stdout)
        (capture / f"{name}.stderr").write_bytes(result.stderr)
        receipt = dict(
            argv=argv, cwd=str(cwd), environment=ENVIRONMENT,
            exit_code=result.returncode, stderr_empty=not result.stderr,
            stdout_sha256=sha256(result.stdout).hexdigest(),
            expected_stdout=str(expected) if expected is not None else None,
            expected_stdout_sha256=sha256(expected_bytes).hexdigest() if expected is not None else None,
            stdout_matches_expected=matches,
        )
        (capture / f"{name}.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    if result.returncode or result.stderr or matches is False:
        sys.stderr.buffer.write(result.stderr)
        if expected is None:
            sys.stderr.buffer.write(result.stdout)
        print(f"{name}: replay failed" + (" (stdout differs)" if matches is False else ""), file=sys.stderr)
        return False
    print(f"{name}: {'byte-identical stdout' if matches else 'passed'}", flush=True)
    return True


def check_overlap():
    copies = [
        (PRIOR / "c57-positive/certificate.json", "expected-positive.json"),
        (PRIOR / "c57-positive/inputs/c57-ranking/certificate.json", "expected-ranking.json"),
        (PRIOR / "c57-uniform-audit/ranking.json", "expected-audit-ranking.json"),
    ]
    for archived, vetted in copies:
        if archived.read_bytes() != (ROOT / "degree57" / vetted).read_bytes():
            raise ValueError(f"Degree-57 reference differs: {vetted}")

    witness = json.loads((POSITIVE / "certificate.json").read_bytes())
    jet = json.loads((JET / "c58-certificate.json").read_bytes())
    audit = json.loads((AUDIT / "exact-audit.json").read_bytes())
    loss = witness["loss"]
    checks = {
        "model revision": witness["model_revision"] == jet["model_revision"],
        "all 59 coefficients": loss["P58_low_to_high"] == jet["P58_low_to_high"] == audit["P58_low_to_high"],
        "C58": loss["C58"] == jet["C58"] == audit["C58"],
        "phase through degree 30": (
            loss["Y29_low_to_high"] == audit["Y30_low_to_high"][:30]
            and loss["stationary_c30"] == audit["Y30_low_to_high"][30]
            and jet["Y30_low_to_high"] == audit["Y30_low_to_high"]
            and loss["c29"] == jet["Y29_coefficient"] == audit["degree29_phase"]
        ),
        "side transfer": (
            loss["depth57_equal_phase_mass_C59"] == jet["physical"]["depth57_side_correction"]
            == audit["depth57_side_transfer"]
        ),
        "strict suffix": witness["native"]["matched_suffix"] == jet["strict_reference"] == audit["strict_reference"],
        "attachment": all(
            witness["native"]["attachment"][key] == audit["native"]["attachment"][key]
            for key in ("addresses", "rows")
        ),
    }
    failures = [label for label, passed in checks.items() if not passed]
    if failures:
        raise ValueError(f"Certificate disagreement: {', '.join(failures)}")
    print("Three degree-57 reference copies and seven degree-58 cross-checks agree", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture", type=Path, help="fresh directory for per-stage execution evidence")
    args = parser.parse_args()
    capture = args.capture.resolve() if args.capture is not None else None
    if capture is not None:
        capture.mkdir()
    print(f"Python {sys.version.split()[0]}", flush=True)

    manifests = [
        ("package-manifest", ROOT, ["sha256sum", "--check", "--strict", "degree58/SHA256SUMS"], None),
        ("positive-input-manifest", POSITIVE, ["sha256sum", "--check", "--strict", "exact-inputs.sha256"], None),
        ("uniform-audit-manifest", AUDIT, ["sha256sum", "--check", "--strict", "audit.sha256"], None),
    ]
    if not all([run(stage, capture) for stage in manifests]):
        return 1
    check_overlap()

    stages = [
        ("degree56", ROOT, [*PYTHON, "degree56/verify_c56.py"], ROOT / "degree56/expected.json"),
        ("degree57-ranking", ROOT, [*PYTHON, "degree57/replay_c57.py"], ROOT / "degree57/expected-ranking.json"),
        ("degree57-positive", ROOT, [*PYTHON, "degree57/verify_c57_positive.py"], ROOT / "degree57/expected-positive.json"),
        ("degree57-audit-ranking", ROOT, [*PYTHON, "degree57/rank_audit.py"], ROOT / "degree57/expected-audit-ranking.json"),
        ("degree57-audit", ROOT, [*PYTHON, "degree57/assemble_audit.py"], ROOT / "degree57/expected-audit.json"),
        ("degree58-separating", POSITIVE, [*PYTHON, "replay.py", "--separating"], JET / "c58-certificate.json"),
        ("degree57-archived-positive", PRIOR / "c57-positive", [*PYTHON, "verify_c57_positive.py"],
         PRIOR / "c57-positive/certificate.json"),
        ("degree58-positive", POSITIVE, [*PYTHON, "verify_c58_positive.py"], POSITIVE / "certificate.json"),
        ("degree58-uniform-audit", DEGREE58, [*PYTHON, "replay_audit.py"], AUDIT / "exact-audit.json"),
    ]
    with ThreadPoolExecutor() as executor:
        outcomes = list(executor.map(lambda stage: run(stage, capture), stages))
    return 0 if all(outcomes) else 1


if __name__ == "__main__":
    sys.exit(main())
