"""Prepare the R517 inputs and audit the exact R518 branch and witness ledgers."""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
from itertools import groupby
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
Q = 10**16
LIFT = 10**4
RETENTION = (8_128_804_000_000_000, 8_128_990_990_000_000)
MIRROR = str.maketrans("12", "21")


def read_phases():
    phases = {}
    necklaces = set()
    inherited = (HERE / "inputs/r516-inherited-phases.tsv").read_text().splitlines()
    assert inherited.pop(0).split() == [
        "ordinal", "suffix_132", "suffix_231", "unresolved_boxes", "k", "f"
    ]
    r517 = (HERE / "inputs/r517-phases.tsv").read_text().splitlines()
    previous = -1
    for new_line, old_line in zip(r517, inherited, strict=True):
        ordinal, word, leaves = new_line.split()
        index, old, mirror, _, k, f = old_line.split()
        assert index == ordinal and previous < int(index) < 6_115_200
        assert word == old and mirror == word.translate(MIRROR)
        assert word.endswith("132") and mirror.endswith("231")
        assert len(word) == 26 and word.count("3") == 9 and "33" in word
        for marked in (word, mirror):
            rotations = {marked[i:]+marked[:i] for i in range(26)}
            assert len(rotations) == 26
            representative = min(rotations)
            assert representative not in necklaces
            necklaces.add(representative)
        phases[int(index)] = (word, mirror, int(leaves), int(k), int(f))
        previous = int(index)
    assert len(phases) == 40 and len(necklaces) == 80
    return phases


def make_box(values, lift=1):
    values = [int(x)*lift for x in values]
    assert len(values) == 10
    box = tuple(zip(values[::2], values[1::2], strict=True))
    assert all(lo <= hi for lo, hi in box)
    assert RETENTION[0] <= box[0][0] <= box[0][1] <= RETENTION[1]
    return box


def input_boxes(phases):
    with gzip.open(HERE / "inputs/r517-boxes.tsv.gz", "rt") as archive:
        groups = groupby((line.split() for line in archive), key=lambda row: int(row[0]))
        for (ordinal, rows), (expected, phase) in zip(groups, phases.items(), strict=True):
            assert ordinal == expected
            origins = set()
            leaves = set()
            previous = (0, 0)
            for number, (_, leaf, old, *bounds) in enumerate(rows, 1):
                pair = int(leaf), int(old)
                assert 4096 <= pair[0] < 8192 and 256 <= pair[1] < 512
                assert pair > previous and pair not in origins
                previous = pair
                origins.add(pair)
                leaves.add(pair[0])
                yield ordinal, number, phase[0], pair, make_box(bounds, LIFT)
            assert len(leaves) == phase[2]
    assert sum(p[2] for p in phases.values()) == 11_830


def prepare():
    for ordinal, number, word, _, box in input_boxes(read_phases()):
        print(ordinal, number, word, *(v//LIFT for axis in box for v in axis), sep="\t")


def contains(outer, inner):
    return all(a <= c <= d <= b for (a, b), (c, d) in zip(outer, inner, strict=True))


def read_witnesses(directory):
    witnesses = {}
    with (directory/"witnesses.tsv").open() as stream:
        for line in stream:
            index, root, node, image, score, *bounds = map(int, line.split())
            assert index not in witnesses and image > 0 and score > 0
            box = make_box(bounds)
            c, (r0, r1), w, t, h = [(Fraction(lo, Q), Fraction(hi, Q)) for lo, hi in box]
            assert r0 == r1 and r0 > 0
            assert RETENTION[0] < box[0][0] <= box[0][1] < RETENTION[1]
            assert 0 < w[0] <= w[1] <= 1 and 0 < t[0] <= t[1] < Fraction(137, 10_000)
            assert 0 < h[0] <= h[1] < Fraction(137, 10_000)
            angle = (1+r0)**2/(1+r0*r0)
            assert 25*w[0]*angle-49*(1+t[1])**2 >= Fraction(score, Q) > 0
            assert t[0]**2-h[1]**2*w[1]*r0*r0/(1+r0*r0) > 0
            assert c[0] <= c[1]
            witnesses[index] = (root, node, image, score, box)
    return witnesses


def verify(directory):
    phases = read_phases()
    summary = json.loads((directory/"summary.json").read_text())
    witnesses = read_witnesses(directory)
    matched = set()
    counts = Counter()
    reasons, minima, depth_counts = Counter(), {}, Counter()
    open_by_phase, open_roots = Counter(), Counter()
    witness_origins = {}

    with (directory/"tree.tsv").open() as tree, (directory/"boxes.tsv").open() as boxes:
        def walk(ordinal, root, node, depth, parent, origin):
            row = next(tree).split()
            assert tuple(map(int, row[:3])) == (ordinal, root, node)
            kind, *fields = row[3:]
            if kind in {"score", "return", "contraction"}:
                margin, = map(int, fields)
                assert margin > 0
                counts["strict_leaves"] += 1
                reasons[kind] += 1
                minima[kind] = min(minima.get(kind, margin), margin)
                return False
            if kind == "open":
                enclosure = make_box(fields)
                assert contains(parent, enclosure)
                lo, hi = enclosure[1]
                assert depth == summary["depth_limit"] or hi-lo < 2
                assert next(boxes).split() == row[:3]+fields
                counts["open_leaves"] += 1
                open_by_phase[ordinal] += 1
                depth_counts[depth] += 1
                if ordinal in witnesses:
                    witness = witnesses[ordinal]
                    if (root, node) == witness[:2]:
                        assert ordinal not in matched and contains(enclosure, witness[4])
                        matched.add(ordinal)
                        witness_origins[ordinal] = origin
                return True
            assert kind == "split" and depth < summary["depth_limit"]
            middle = int(fields[0])
            contracted = make_box(fields[1:])
            assert contains(parent, contracted)
            lo, hi = contracted[1]
            assert lo < middle < hi and middle == lo+(hi-lo)//2
            counts["splits"] += 1
            left = walk(ordinal, root, node*2, depth+1,
                        (contracted[0], (lo, middle), *contracted[2:]), origin)
            right = walk(ordinal, root, node*2+1, depth+1,
                         (contracted[0], (middle, hi), *contracted[2:]), origin)
            return left or right

        for ordinal, root, _, origin, box in input_boxes(phases):
            counts["input_boxes"] += 1
            open_roots[ordinal] += walk(ordinal, root, 1, 0, box, origin)
        assert next(tree, None) is None and next(boxes, None) is None

    assert matched == set(witnesses) == set(open_by_phase)
    assert counts["input_boxes"] == 11_872
    assert counts["input_boxes"]+counts["splits"] == counts["strict_leaves"]+counts["open_leaves"]
    assert summary["scale"] == Q and tuple(summary["retention"]) == RETENTION
    counts["input_phases"] = len(phases)
    assert all(summary[key] == value for key, value in counts.items())
    remaining = len(open_by_phase)
    assert sum(open_by_phase.values()) == counts["open_leaves"]

    strata = Counter((p[3], p[4]) for p in phases.values())
    open_strata = Counter((phases[i][3], phases[i][4]) for i in open_by_phase)
    with (directory/"phases.tsv").open("w") as roster:
        print("ordinal", "suffix_132_tag_10", "suffix_231_tag_4", "k", "f",
              "open_r517_boxes", "open_r518_leaves", "r517_leaf_of_witness",
              "r516_node_of_witness", "status", sep="\t", file=roster)
        for index, (word, mirror, _, k, f) in phases.items():
            if index in open_by_phase:
                origin = witness_origins[index]
                status = "fixed_point_certified_reachability_open"
            else:
                origin = ("", "")
                status = "excluded"
            print(index, word, mirror, k, f, open_roots[index], open_by_phase[index],
                  *origin, status, sep="\t", file=roster)

    return {
        "checked_summary": summary,
        "phases_per_orientation": {
            "r517_input": len(phases),
            "r518_excluded": len(phases)-remaining,
            "r518_remaining": remaining,
            "fixed_point_witnesses": len(witnesses),
            "reachability_unresolved": remaining,
        },
        "strict_leaves_by_reason": reasons,
        "minimum_positive_grid_margin_by_reason": minima,
        "open_leaves_by_depth": depth_counts,
        "input_distinct_rotation_classes_both_orientations": 2*len(phases),
        "remaining_distinct_rotation_classes_both_orientations": 2*remaining,
        "minimum_witness_self_map_margin_numerator": min(w[2] for w in witnesses.values()),
        "minimum_witness_score_margin_numerator": min(w[3] for w in witnesses.values()),
        "strata_k_f_input_excluded_remaining": [
            [k, f, n, n-open_strata[k, f], open_strata[k, f]]
            for (k, f), n in sorted(strata.items())
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?")
    options = parser.parse_args()
    if options.directory is None:
        prepare()
    else:
        print(json.dumps(verify(options.directory), sort_keys=True, indent=2))
