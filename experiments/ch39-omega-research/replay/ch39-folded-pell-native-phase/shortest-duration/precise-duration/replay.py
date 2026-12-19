"""Replay the physical-window packet and the three precise-budget certificates."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from shutil import copyfile
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PACKET = HERE.parent
R644 = HERE / "r644"
R646 = HERE / "r646"
R645 = R646 / "inputs/r645"
AUDIT = HERE / "r645-audit"
ARTIFACTS = ("stdin", "stdout", "stderr", "exit")


def read_json(path):
    return json.loads(path.read_bytes())


def capture(destination, script, references, *args):
    destination.mkdir()
    argv = [sys.executable, "-I", "-B", script.name, *map(str, args)]
    stdin = (references[0] / "stdin").read_bytes()
    source_digest = sha256(script.read_bytes()).hexdigest()
    (destination / "invocation.json").write_text(json.dumps({
        "argv": argv,
        "cwd": str(script.parent),
        "python": sys.version,
        "source_sha256": source_digest,
        "reference_records": [str(ref.relative_to(HERE)) for ref in references],
    }, indent=2) + "\n", encoding="utf-8")
    run = subprocess.run(argv, cwd=script.parent, input=stdin, capture_output=True)
    for name, content in zip(ARTIFACTS, (stdin, run.stdout, run.stderr,
                                        f"{run.returncode}\n".encode()), strict=True):
        (destination / name).write_bytes(content)
    for reference in references:
        receipt = read_json(reference / "invocation.json")
        if receipt.get("source_sha256", source_digest) != source_digest:
            raise SystemExit(f"{destination.name}: source differs from {reference}")
        for name in ARTIFACTS:
            if (destination / name).read_bytes() != (reference / name).read_bytes():
                raise SystemExit(f"{destination.name}: {name} differs from {reference}")
    if run.returncode != 0:
        raise SystemExit(f"{destination.name}: unexpected exit {run.returncode}")
    print(f"{destination.name}: byte-identical stdin, stdout, stderr and exit")


def check_endpoints(output):
    """Check that the two strict endpoint bounds yield one common closed window."""
    first, second, last = (read_json(output / name / "stdout") for name in
                           ("least-budget-replay", "r645-window", "r646-precise"))
    eta = Fraction(first["eta"])
    witness_unit = eta**4 / 2**80
    lower_budget = Fraction(3443, 2**200)
    former_upper = eta**4 / 2**11
    if first["n"] != second["n"] or first["n"] != last["duration"]:
        raise SystemExit("duration differs across certificates")
    for degree in ("38", "39"):
        retuned = first["witnesses"]["retuned"]["loss_minus_Pd_in_units_eta4_times_2_to_minus_80"]
        lower, upper = retuned[degree]
        r645_bounds = second["shorter_word_minimum_error_bounds"][degree]
        r646_lower = last["strict_shorter_word_lower_in_eta^4_over_10^16"][degree]
        if not (0 < lower <= upper and upper * witness_unit <= lower_budget
                < eta**4 / 2**56 < former_upper
                < r645_bounds["strict_lower"] * eta**4 / 10**12
                < r646_lower * eta**4 / 10**16
                < r645_bounds["strict_upper"] * eta**4 / 10**12):
            raise SystemExit(f"P{degree}: inconsistent endpoint bounds")
    print("both polynomials: consistent witness and shorter-word endpoint bounds")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for replay records")
    output = parser.parse_args().output.resolve()
    output.mkdir(parents=True)

    capture(output / "r646-archive", R646 / "verify.py", (R646 / "verification/final",))
    capture(output / "packet-replay", PACKET / "replay.py",
            (AUDIT / "runs/packet-replay",), output / "packet-replay/runs")
    # Recheck all four files per child, including the counterexample's exit 3.
    packet_runs = output / "packet-replay/runs"
    if len(list(packet_runs.iterdir())) != 10:
        raise SystemExit("expected ten physical-window packet checks")
    for name in ARTIFACTS:
        if (packet_runs / "physical-window" / name).read_bytes() != (
                PACKET / "runs/physical-window" / name).read_bytes():
            raise SystemExit(f"physical-window: retained {name} differs")

    capture(output / "least-budget-replay", R644 / "certify.py", (
        R644 / "runs/certificate", R644 / "runs/replay", AUDIT / "runs/least-budget-replay"))
    # The archived R645 audit reads its two coefficient inputs from this layout.
    audit_inputs = output / "original-r644/duration-least-budget/inputs"
    audit_inputs.mkdir(parents=True)
    for filename in ("c38-jets.json", "c39-jets.json"):
        copyfile(R644 / "inputs" / filename, audit_inputs / filename)
    capture(output / "r645-independent", AUDIT / "check_duration.py", (AUDIT / "runs/check",), output)
    capture(output / "r645-window", R645 / "certify.py", (
        R645 / "runs/certificate", R645 / "runs/replay", R646 / "runs/r645-replay"))
    capture(output / "r646-precise", R646 / "certify.py", (
        R646 / "runs/certificate-final", R646 / "runs/certificate-repeat"))
    check_endpoints(output)


if __name__ == "__main__":
    main()
