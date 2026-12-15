"""Check input bytes and replay the three exact certificates."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
PRIOR_NAME = "sshx-r656-forward-models.3kzpVUKf"
ORIGINAL_PRIOR = Path("/tmp/ch39-8453-evidence") / PRIOR_NAME
PRIOR = HERE / "inputs" / PRIOR_NAME
POSITIVE = PRIOR / "c57-positive"
SEPARATING = HERE / "inputs/sshx-r657-portable-boundaries.oDCY95ku/c58-separating-jet"
ENVIRONMENT = {"LC_ALL": "C", "PYTHONHASHSEED": "0", "TZ": "UTC"}


def separating_jet():
    source_path = SEPARATING / "derive_c58.py"
    source = source_path.read_text()
    binding = f'INPUT = Path("{ORIGINAL_PRIOR}")'
    assert source.count(binding) == 1
    source = source.replace(binding, f"INPUT = Path({str(PRIOR)!r})", 1)
    namespace = {"__file__": str(source_path), "__name__": "archived_separating_jet"}
    exec(compile(source, str(source_path), "exec"), namespace)
    report = namespace["derive"]()
    # Preserve the archived provenance labels for byte comparison.
    report["input_sha256"] = {
        str(ORIGINAL_PRIOR / Path(path).relative_to(PRIOR)): digest
        for path, digest in report["input_sha256"].items()
    }
    print(json.dumps(report, default=str, allow_nan=False, indent=2))


def replay(capture):
    python = [sys.executable, "-B", "-E"]
    stages = [
        ("python-version", HERE, [*python, "--version"], None),
        ("input-hashes", HERE, ["sha256sum", "--check", "--strict", "exact-inputs.sha256"], None),
        ("separating-jet", HERE, [*python, "replay.py", "--separating"], SEPARATING / "c58-certificate.json"),
        ("degree57-positive", POSITIVE, [*python, "verify_c57_positive.py"], POSITIVE / "certificate.json"),
        ("degree58-positive", HERE, [*python, "verify_c58_positive.py"], HERE / "certificate.json"),
    ]
    capture_dir = HERE / "replay-evidence/final" if capture else None
    if capture_dir is not None:
        capture_dir.mkdir(parents=True)
    env = os.environ | ENVIRONMENT
    for name, cwd, argv, expected in stages:
        result = subprocess.run(argv, cwd=cwd, env=env, capture_output=True, check=False)
        matches = expected is None or result.stdout == expected.read_bytes()
        if capture_dir is not None:
            (capture_dir / f"{name}.stdout").write_bytes(result.stdout)
            (capture_dir / f"{name}.stderr").write_bytes(result.stderr)
            receipt = dict(argv=argv, cwd=str(cwd), environment_overrides=ENVIRONMENT,
                           exit_code=result.returncode, stderr_empty=not result.stderr,
                           expected_stdout=str(expected) if expected is not None else None,
                           stdout_matches_expected=matches if expected is not None else None)
            (capture_dir / f"{name}.json").write_text(json.dumps(receipt, indent=2) + "\n")
        if result.returncode or result.stderr or not matches:
            sys.stderr.buffer.write(result.stderr)
            if expected is None:
                sys.stderr.buffer.write(result.stdout)
            sys.exit(f"{name} did not pass replay")
        print(f"{name}: {'byte-identical stdout' if expected is not None else 'passed'}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--capture", action="store_true", help="create a fresh replay-evidence/final directory")
    modes.add_argument("--separating", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.separating:
        separating_jet()
    else:
        replay(args.capture)
