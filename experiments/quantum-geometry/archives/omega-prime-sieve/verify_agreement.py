"""Compare exact rows and outward Arb endpoints without rounding."""
import argparse
import csv
import hashlib
import json
from fractions import Fraction
from pathlib import Path


SUITES = ("suite1", "suite2", "suite3")
AXIOM_REPORT = "'cycle15_omega_prime_sieve_check' does not depend on any axioms"


def read_records(path, header):
    with path.open(encoding="utf-8", newline="") as file:
        reader = csv.reader(file)
        assert next(reader) == list(header), path
        records = {}
        for key, *fields in reader:
            assert key not in records and len(fields) == len(header) - 1, (path, key)
            records[key] = fields
        return records


def dyadic(mantissa, exponent):
    mantissa, exponent = int(mantissa), int(exponent)
    if exponent >= 0:
        return Fraction(mantissa << exponent)
    return Fraction(mantissa, 1 << -exponent)


def ball_endpoints(fields):
    lo_m, lo_e, hi_m, hi_e, _ = fields
    lo, hi = dyadic(lo_m, lo_e), dyadic(hi_m, hi_e)
    assert lo < hi, fields
    return lo, hi


def report(directory):
    csv.field_size_limit(2_000_000)
    exact_header = ("key", "value")
    ball_header = ("key", "lower_m", "lower_e", "upper_m", "upper_e", "mid_display")
    counts = ("exact_records", "exact_identical", "ball_records", "ball_overlap", "ball_strictly_contained")
    totals = dict.fromkeys(counts, 0)
    suites = {}
    exact_mismatches, overlap_only, disjoint = [], [], []
    for suite in SUITES:
        exact_low = read_records(directory / f"{suite}_256_exact.csv", exact_header)
        exact_high = read_records(directory / f"{suite}_320_exact.csv", exact_header)
        balls_low = read_records(directory / f"{suite}_256_balls.csv", ball_header)
        balls_high = read_records(directory / f"{suite}_320_balls.csv", ball_header)
        assert exact_low.keys() == exact_high.keys(), suite
        assert balls_low.keys() == balls_high.keys(), suite
        matched = 0
        for key, low in exact_low.items():
            if low == exact_high[key]:
                matched += 1
            else:
                exact_mismatches.append(f"{suite}/{key}")
        contained, overlapping = 0, 0
        for key, low in balls_low.items():
            lo_256, hi_256 = ball_endpoints(low)
            lo_320, hi_320 = ball_endpoints(balls_high[key])
            if lo_256 < lo_320 < hi_320 < hi_256:
                contained += 1
                overlapping += 1
            elif lo_256 <= hi_320 and lo_320 <= hi_256:
                overlap_only.append(f"{suite}/{key}")
                overlapping += 1
            else:
                disjoint.append(f"{suite}/{key}")
        values = (len(exact_low), matched, len(balls_low), overlapping, contained)
        suites[suite] = dict(zip(counts, values))
        for key, value in suites[suite].items():
            totals[key] += value
    return {
        "precisions_bits": [256, 320],
        "totals": totals,
        "suites": suites,
        "exact_mismatch_keys": exact_mismatches,
        "overlap_only_keys": overlap_only,
        "disjoint_keys": disjoint,
    }


def summary(directory, agreement):
    version, axioms = (directory / "lean_audit.txt").read_text(encoding="utf-8").splitlines()
    assert version.startswith("Lean (version 4.35.0,") and axioms == AXIOM_REPORT
    artifacts = [*directory.glob("suite[123]_*.csv"), directory / "agreement.json", directory / "lean_audit.txt"]
    return {
        "research_issue": "https://github.com/the-omega-institute/trureturing-books/issues/1102",
        "chapter_branch": "docs/ch22-s03-prime-clocks-waiting-times-and-rh-euler-strip",
        "chapter_base": "3021c54228efdfac1f037495f84ba756eca158e0",
        "frozen_dev_resolved": "daa97a2b46bddab654b8b1068dd32b93f6731ee5",
        "toolchain": {
            "python_flint": "0.9.0", "flint": "3.6.0", "sympy": "1.14.0",
            "mpmath": "1.3.0", "flint_threads": 1, "lean": "4.35.0",
        },
        "agreement": agreement["totals"],
        "lean_axiom_report": axioms,
        "sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(artifacts)},
    }


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--manifest", action="store_true")
    args = parser.parse_args()
    agreement = report(args.directory)
    write_json(args.directory / "agreement.json", agreement)
    for key in ("exact_mismatch_keys", "overlap_only_keys", "disjoint_keys"):
        assert not agreement[key], (key, agreement[key])
    if args.manifest:
        write_json(args.directory / "summary_manifest.json", summary(args.directory, agreement))


if __name__ == "__main__":
    main()
