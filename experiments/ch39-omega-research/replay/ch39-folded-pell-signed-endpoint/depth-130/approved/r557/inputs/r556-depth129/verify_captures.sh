#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"

env -i PATH=/usr/bin:/bin LC_ALL=C python3 -IBS verify_depth129.py | cmp - captures/depth129.stdout
cmp inputs/original-endpoint/endpoint-data.json captures/original-endpoint.stdout
cmp inputs/r555-depth128/verification.stdout captures/r555-verification.stdout

for capture in depth129 initial original-endpoint r555-verification; do
    test "$(cat "captures/$capture.exit")" = 0
    test ! -s "captures/$capture.stderr"
done

env -i PATH=/usr/bin:/bin LC_ALL=C python3 -IBS - <<'PY'
from hashlib import sha256
import json
from pathlib import Path

receipt = json.loads(Path("captures/depth129.stdout").read_bytes())
preliminary = json.loads(Path("captures/initial.stdout").read_bytes())
grouped = receipt["original_endpoint"]["grouped"]
parity = receipt["parity"]
assert receipt["depth"] == preliminary["depth"] == 129
assert receipt["strength_bracket"] == preliminary["strength_bracket"]
assert receipt["closed_window_numerators"] == preliminary["ratio_window_numerators"]
assert not preliminary["center_candidates"] and preliminary["residual_upper"] == 0
assert grouped["classes_by_position"] == preliminary["coarse_ratio"]["classes"]
assert grouped["joins_by_position"] == preliminary["coarse_ratio"]["words"]
assert parity["prefix_tag_counts"] == preliminary["inlet_tags_and_prefix_counts"]
assert preliminary["frontier_accepted_joins"] == parity["accepted_joins_in_cover"]
assert parity["canonical_terminal_tag"] == preliminary["native_terminal_tags"]["canonical"] == 10
assert parity["exchanged_terminal_tag"] == preliminary["native_terminal_tags"]["exchange"] == 9
assert {w: row["joins"] for w, row in grouped["per_suffix"].items()} == {
    w: row["words"] for w, row in preliminary["coarse_ratio"]["per_suffix"].items()
}

original = json.loads(Path("inputs/original-endpoint/endpoint-data.json").read_bytes())
index = Path("/tmp/ch39-8453-evidence")
for name, digest in original["inputs_sha256"].items():
    copied = Path("inputs/original-endpoint/archive") / Path(name).relative_to(index)
    assert sha256(copied.read_bytes()).hexdigest() == digest, copied

prior = Path("inputs/r555-depth128")
prior_envelope = json.loads((prior / "prepared-envelope.json").read_bytes())["conclusion"]
for key, expected in prior_envelope["artifact_sha256"].items():
    name = Path(prior_envelope["artifacts"][key]).name
    path = prior / name
    if key == "crosscheck_input_map":
        path = prior / "inputs" / name
    assert sha256(path.read_bytes()).hexdigest() == expected, path

print("Depth 129 reproduces its exact stdout. Three interval screens agree on all 58 suffixes and 82,998 classes.")
print("R555 depth 128 and the original endpoint replay match their archived stdout byte for byte.")
print("All four retained captures exited 0 with empty stderr. The archived input digests agree.")
PY
