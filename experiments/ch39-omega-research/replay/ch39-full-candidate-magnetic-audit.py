"""Audit the fixed candidate list against complete magnetic scanner JSONL output."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

SCALE = 10**12
MANIFEST = "bb37365629841148e8c177eace2554afc9d66b776734ae388a9e819d4d9151aa"
PREFIX_ROWS = "e41a7d96250b95b5cbfe0ace93d6de3878742f095b591ae98c269abaa45180d2"
TOTAL_ZEROS = 77152
GAUGE_SINGLES = {34, 94, 125, 318, 442, 614, 663, 707, 995, 1042, 1094, 1141,
                 1189, 1236, 1242, 1491}


def digest(value):
    compact = json.dumps(value, separators=(",", ":"), sort_keys=True).encode("ascii")
    return sha256(compact).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_manifest(path):
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == MANIFEST, f"{path}: candidate manifest SHA-256")
    source = json.loads(raw)
    indices = source["frozen"]["candidate_indices"] + source["extension"]["candidate_indices"]
    require(len(indices) == 3625 and indices == sorted(set(indices)), "candidate sequence")
    return indices


def audit_shard(path, indices):
    records = [json.loads(line) for line in path.read_text(encoding="ascii").splitlines()]
    require(len(records) >= 3, f"{path}: incomplete shard")
    head, rows, footer = records[0], records[1:-1], records[-1]
    first, last = head["first"], head["last"]
    require(type(first) is int and type(last) is int and 1 <= first <= last <= len(indices),
            f"{path}: invalid rank range")
    expected_header = dict(first=first, last=last, free_inertia=[518,518],
                           free_wilson_gap_lower="1/10", gap_scale=SCALE,
                           inverse_error_upper="1e-9")
    require(head == expected_header and len(rows) == last-first+1, f"{path}: header or coverage")
    histogram, statuses = Counter(), Counter()
    for rank, row in enumerate(rows, first):
        label = f"{path}: candidate {rank}"
        require(type(row["rank"]) is int and type(row["zero"]) is int and
                row["rank"] == rank and row["zero"] == indices[rank-1], label + " identity")
        status = row["status"]
        statuses[status] += 1
        if status == "uncertified":
            require(set(row) == {"rank", "zero", "status"}, label + " uncertified fields")
            continue
        require(status == "invertible", label + " unsupported status")
        numbers = ("I", "negative", "positive", "schur_ticks", "wilson_ticks")
        require(set(row) == {"rank", "zero", "status", *numbers} and
                all(type(row[k]) is int for k in numbers), label + " numerical fields")
        minus, plus = row["negative"], row["positive"]
        require(min(minus, plus) >= 0 and minus+plus == 1036 and row["I"] == minus-518,
                label + " inertia")
        schur = row["schur_ticks"]
        require(schur in {9*10**j for j in range(4,12)}, label + " certified Schur shift")
        ticks = SCALE*schur // (2010*schur + 40000*SCALE)
        require(0 < row["wilson_ticks"] == ticks, label + " full Wilson gap")
        histogram[str(row["I"])] += 1
    expected_footer = dict(indices=dict(histogram), statuses=dict(statuses),
                           new_exclusions=statuses["invertible"]-histogram["3"])
    require(footer == expected_footer, f"{path}: shard footer")
    return first, rows


def audit(manifest, paths, controller=None):
    indices = read_manifest(manifest)
    shards = sorted((audit_shard(path, indices) for path in paths), key=lambda pair: pair[0])
    rows = []
    for first, block in shards:
        require(first == len(rows)+1, f"gap or overlap before candidate {first}")
        rows.extend(block)
    require(len(rows) == len(indices), f"covered {len(rows)} of {len(indices)} candidates")
    require(digest(rows[:64]) == PREFIX_ROWS, "first 64 rows differ from the published replay")

    certified = [row for row in rows if row["status"] == "invertible"]
    histogram = Counter(str(row["I"]) for row in certified)
    statuses = Counter(row["status"] for row in rows)
    three = [row["zero"] for row in certified if row["I"] == 3]
    unknown = [row["zero"] for row in rows if row["status"] == "uncertified"]
    survivors = sorted(three + unknown)
    result = dict(tested=len(rows), indices=dict(histogram), statuses=dict(statuses),
                  surviving_numbers=survivors, rows_sha256=digest(rows),
                  magnetic_and_cell_exclusions=TOTAL_ZEROS-len(survivors))
    if controller is not None:
        original = json.loads(controller.read_text(encoding="ascii"))
        for key,value in result.items():
            require(original.get(key) == value, f"{controller}: mismatch in {key}")
    result.update(index_three_numbers=three, index_three_sha256=digest(three),
                  uncertified_numbers=unknown, cell_exclusions=TOTAL_ZEROS-len(rows),
                  magnetic_exclusions=len(certified)-len(three))
    require(GAUGE_SINGLES <= set(three), "published single-target gauge checks outside +3 list")
    result["after_sixteen_single_target_exclusions"] = len(survivors)-len(GAUGE_SINGLES)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("shards", nargs="+", type=Path, help="complete scanner JSONL outputs")
    parser.add_argument("--controller-summary", type=Path,
                        help="also compare the original controller's terminal JSON")
    args = parser.parse_args()
    print(json.dumps(audit(args.manifest, args.shards, args.controller_summary),
                     ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
