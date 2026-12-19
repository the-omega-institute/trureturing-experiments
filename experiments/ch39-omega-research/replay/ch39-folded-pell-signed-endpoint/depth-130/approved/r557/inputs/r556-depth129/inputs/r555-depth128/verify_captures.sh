#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"

env -i PATH=/usr/bin:/bin LC_ALL=C python3 -IBS verify_depth128.py | cmp - depth128.stdout
env -i PATH=/usr/bin:/bin LC_ALL=C python3 -IBS inputs/depth124/reference-L/replay.py | cmp - reference124.stdout
cmp reference124.stdout inputs/depth124/reference-L/receipt.json
env -i PATH=/usr/bin:/bin LC_ALL=C python3 -IBS trial_depth128.py | cmp - trial.stdout

for capture in depth128 reference124 trial; do
  test "$(cat "$capture.exit")" = 0
  test ! -s "$capture.stderr"
done

env -i PATH=/usr/bin:/bin LC_ALL=C python3 -IBS - <<'PY'
from hashlib import sha256
import json
from math import comb
from pathlib import Path

primary = json.loads(Path("depth128.stdout").read_bytes())
trial = json.loads(Path("trial.stdout").read_bytes())
assert primary["closed_window_numerators"] == trial["ratio_window_numerators"]
assert primary["strength_bracket"] == trial["strength_bracket"]
assert primary["frontier_prefix_tag_counts"] == trial["inlet_tags_and_prefix_counts"]
assert primary["accepted_joins_in_cover"] == trial["frontier_accepted_joins"]
assert not trial["center_candidates"]
assert primary["accepted_joins_overlapping"] == trial["residual_upper"] == 0
per_suffix = trial["coarse_ratio"]["per_suffix"]
assert set(per_suffix) == set(primary["physical_frontier_suffixes"])
for word, receipt in per_suffix.items():
    counts = receipt["words"]
    above = sum(comb(54, k)*2**(54-k) for k in range(44-word.count("3")))
    assert counts == {"above": above, "below": 3**54-above}
    assert min(receipt["minimum_gap_numerators"].values()) > 0
assert trial["coarse_ratio"]["words"] == {
    "above": primary["accepted_joins_above"],
    "below": primary["accepted_joins_below"],
}
assert sum(trial["coarse_ratio"]["classes"].values()) == 81432
pins = json.loads(Path("inputs/trial-origin.json").read_text())
assert pins == trial["input_sha256"]
for name, expected in sorted(pins.items()):
    copied = Path("inputs/trial-archive") / Path(name).relative_to("/tmp/ch39-8453-evidence")
    assert sha256(copied.read_bytes()).hexdigest() == expected

proof = Path("PROOF.md").read_bytes()
assert not set(proof).intersection(range(9))
assert b"\r" not in proof and b"\t" not in proof
assert proof.count(b"\\(") == proof.count(b"\\)")
assert proof.count(b"\\[") == proof.count(b"\\]")
print("Primary depth 128, original reference 124, and the three-row replay matched original stdout byte for byte.")
print("All 58 per-suffix counts agree. All 81,432 context classes are strictly separated.")
print("Copied trial inputs pass SHA-256. Each capture exited 0 with empty stderr.")
PY
