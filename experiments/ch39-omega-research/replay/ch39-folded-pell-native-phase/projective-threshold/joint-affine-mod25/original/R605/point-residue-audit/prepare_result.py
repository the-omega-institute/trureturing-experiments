from hashlib import sha256
import json
from pathlib import Path

workspace = Path.cwd()
attempt = workspace.parent / "native-run-root/6b206a2f60aff1ade5f21ffa/attempt-1"
inputs = json.loads(Path("inputs/manifest.json").read_text())
for record in inputs:
    snapshot = Path(record["snapshot"]).read_bytes()
    assert snapshot == Path(record["original"]).read_bytes()
    assert sha256(snapshot).hexdigest() == record["sha256"]

runs = {}
for name, expected in (("snapshot", 0), ("initial", 1), ("second", 1), ("third", 0),
                       ("final", 0), ("repeat", 0)):
    folder = Path("runs") / name
    assert int((folder / "exit").read_text()) == expected
    runs[name] = {
        "exit": expected,
        **{artifact: str(workspace / folder / artifact)
           for artifact in ("argv.json", "cwd", "stdout", "stderr", "exit")},
    }
for name in ("final", "repeat"):
    assert (Path("runs") / name / "stderr").stat().st_size == 0
data = Path("runs/final/stdout").read_bytes()
assert data == Path("runs/repeat/stdout").read_bytes()
report = json.loads(data)

for modulus in (5, 25):
    entries = report[f"mod{modulus}"]
    assert [entry["residue"] for entry in entries] == list(range(modulus))
    assert sum(entry["all_sides_nonzero"] for entry in entries) == {5: 1, 25: 13}[modulus]
    assert sum(w["modulus"] == modulus for w in report["shortest_addressed_collisions"]) == {5: 4, 25: 12}[modulus]
    for entry in entries:
        fields = [str(entry[name]) for name in
                  ("residue", "states_seen", "full_projective_states", "full_raw_states")]
        for key in ("shortest_zero_side", "addressable_matching_zero"):
            word = entry[key]
            fields.append("—" if word is None else "\x60" + "".join(map(str, word)) + "\x60")
        assert "| " + " | ".join(fields) + " |" in Path("REVIEW.md").read_text()

source = Path("inputs/root/residue-followup.md")
proof_receipts = {
    str(workspace / path): int(path.read_text()) for path in sorted(Path("inputs/root").glob("*.exit"))
}
assert {value for value in proof_receipts.values()} == {0, 1}
assert all((workspace / problem).is_file() for problem in ("REVIEW.md", "check.py", "snapshot.py"))
conclusion = {
    "verdict": "comment",
    "issue": "trureturing-books #8453",
    "reviewed_source": {
        "path_pointer": str(workspace.parent.parent / "43990-mod25-unit-quotient.path"),
        "original": str(Path(Path("inputs/43990-mod25-unit-quotient.path").read_text().strip()) / source.name),
        "snapshot": str(workspace / source),
        "sha256": sha256(source.read_bytes()).hexdigest(),
    },
    "disposition": "The sweep, both joint affine closures, and every listed type of collision witness reproduce. Clarify the draft's nonempty finite score scope and shortest-side-word convention.",
    "findings": [
        {
            "line": 7,
            "severity": "proof scope",
            "detail": "The Lean conclusion quantifies nonempty finite addressed words with a single physical retention c in [0,1]. At c=0 the empty word ties, and the primitive irreducible relation 2X-1 has real root t=1/2 and residue root 3 modulo 5. Define t=(1-c)/2 and require that Q is primitive over the integers and irreducible over the rationals.",
        },
        {
            "line": 5,
            "severity": "clarification",
            "detail": "Shortest refers to chronological words ending in side row 1 or 2. At residues 0 and 1 modulo either modulus, row 1 is the first shortest side zero in ascending order. Row 2 at address [2] gives the shortest signed matching zero.",
        },
        {
            "line": 11,
            "severity": "evidence update",
            "detail": "Cite the independent sweep and joint affine replay. The modulo-25 Lean declaration remains scoped to residue 12, and the modulo-5 Lean declaration covers point 3 and therefore its five lifts by reduction.",
        },
    ],
    "scope": {
        "model": "Native commit 33b070763fe518b562f133e8d4abe9b2ea54f734; fixed seed (2,1,1,-2), fixed Bell reader, fixed 64 addressed gates, chronological rows, shared c, and t=(1-c)/2.",
        "comparison": "H = 10z - 2u - 12v - 7(h+k); the comparison is tested after a final row in {1,2}. The seed is (4,1,2,0,0).",
        "score_transfer": "For nonempty finite addressed words and c in [0,1], a real squared-score tie at 196/25 forces the signed matching side polynomial to vanish. Its primitive integer minimal polynomial divides that polynomial, so a residue root at a point with no side zero excludes a tie.",
        "collisions": "Cleared congruences evaluated with the same point on every row. The listed modular laboratory traces vanish. A real tie requires the real recurrence at a shared physical retention and a signed matching terminal.",
        "open": ["global crossing arithmetic type", "finite attainment at the global crossing", "strict finite overshoot"],
    },
    "nonzero_side_points": {
        str(modulus): [row["residue"] for row in report[f"mod{modulus}"] if row["all_sides_nonzero"]]
        for modulus in (5, 25)
    },
    "mod5": report["mod5"],
    "mod25": report["mod25"],
    "joint_affine": report["joint_affine"],
    "lean_tables": report["lean_tables"],
    "shortest_row_collisions": report["shortest_row_collisions"],
    "shortest_addressed_collisions": report["shortest_addressed_collisions"],
    "prior_witnesses": report["prior_witnesses"],
    "verification": {
        "inputs_byte_checked": len(inputs),
        "native_frames": report["native_frames"],
        "native_edges": report["native_edges"],
        "frame_subset_states": report["frame_subset_states"],
        "method": "Raw closure and full unit-orbit enumeration; independent bounded breadth-first stopping replay; full joint affine closure and exact projected set comparison; frame-subset product search and doubled-gate full-matrix witness replay.",
        "lean": "Source-level proof scope audit, independent arithmetic table replay, and preserved root proof receipts.",
        "books": "Hosted CI only.",
        "stdout_sha256": sha256(data).hexdigest(),
        "runs": runs,
        "failed_independent_runs": {
            "initial": "Overbroad pivot assertion at all points. The final sweep handles every unit orbit by enumeration.",
            "second": "Attempted to attach a signed matching address to row word 1. The final sweep checks the address condition with the independently constructed frame subsets.",
        },
        "original_root_exit_receipts": proof_receipts,
    },
    "artifacts": {
        "review": str(workspace / "REVIEW.md"),
        "checker": str(workspace / "check.py"),
        "snapshot_script": str(workspace / "snapshot.py"),
        "input_manifest": str(workspace / "inputs/manifest.json"),
        "independent_output": str(workspace / "runs/final/stdout"),
    },
}
envelope = {"conclusion": conclusion, "log_ref": str(attempt / "worker.stdout.log")}
assert set(envelope) == {"conclusion", "log_ref"}
assert conclusion["verdict"] in ("approve", "comment", "reject")
encoded = json.dumps(envelope, indent=2, allow_nan=False) + "\n"
assert json.loads(encoded) == envelope
assert not any((attempt / name).exists() for name in
               ("result.json.tmp", "result.json", "completion.sentinel.tmp", "completion.sentinel"))
Path("result-ready.json").write_text(encoded)
print("Validated the complete review envelope and all original snapshots.")
