"""Compare the serialized ball endpoints as exact rational numbers."""

import argparse
import csv
from fractions import Fraction
import json
from pathlib import Path


def read(path):
    records = {}
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            key = row["key"]
            assert key not in records
            kind, value = row["kind"], row["value_or_mid"]
            if kind == "exact":
                assert row["radius"] == row["exponent"] == ""
                records[key] = (kind, value)
            else:
                assert kind == "ball"
                midpoint, radius, exponent = map(int, (value, row["radius"], row["exponent"]))
                assert radius > 0
                scale = Fraction(10)**exponent
                records[key] = (kind, ((midpoint-radius)*scale, (midpoint+radius)*scale))
    return records


def compare(low, high):
    assert low.keys() == high.keys()
    summary = dict(exact_records=0, exact_matches=0, balls=0, overlapping_balls=0,
                   strictly_contained_balls=0, overlap_only_keys=[], disjoint_keys=[],
                   exact_mismatch_keys=[])
    for key in sorted(low):
        kind, earlier = low[key]
        other_kind, later = high[key]
        assert kind == other_kind, key
        if kind == "exact":
            summary["exact_records"] += 1
            if earlier == later:
                summary["exact_matches"] += 1
            else:
                summary["exact_mismatch_keys"].append(key)
            continue
        a, b = earlier
        c, d = later
        summary["balls"] += 1
        if c <= b and a <= d:
            summary["overlapping_balls"] += 1
            if a < c <= d < b:
                summary["strictly_contained_balls"] += 1
            else:
                summary["overlap_only_keys"].append(key)
        else:
            summary["disjoint_keys"].append(key)
    return summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Python assertions are required")
    directory = args.directory
    sections = {}
    totals = dict(exact_records=0, exact_matches=0, balls=0, overlapping_balls=0,
                  strictly_contained_balls=0, overlap_only_keys=[], disjoint_keys=[],
                  exact_mismatch_keys=[])
    for suite in ("suite1", "suite2", "suite3"):
        counts = compare(read(directory/f"{suite}-256.csv"), read(directory/f"{suite}-320.csv"))
        sections[suite] = counts
        for key, count in counts.items():
            if isinstance(count, list):
                totals[key].extend(f"{suite}.{record}" for record in count)
            else:
                totals[key] += count
    output = dict(precisions=[256, 320], suites=sections, totals=totals)
    (directory/"agreement.json").write_text(json.dumps(output, indent=2, sort_keys=True)+"\n", encoding="utf-8")
    for key in ("exact_mismatch_keys", "overlap_only_keys", "disjoint_keys"):
        assert not totals[key], (key, totals[key])


if __name__ == "__main__":
    main()
