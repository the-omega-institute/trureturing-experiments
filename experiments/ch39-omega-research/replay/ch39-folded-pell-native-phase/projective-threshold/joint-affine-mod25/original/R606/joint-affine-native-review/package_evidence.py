from hashlib import sha256
import json
from pathlib import Path

root = Path(__file__).resolve().parent
evidence = root.parents[1]
r605 = evidence / "sshx-r605-c18-residue-followup.qjrvdkLH"
joint = r605 / "joint-affine-lean"
prior = evidence / "43990-mod25-unit-quotient.oMgxBYM4"
delivery = evidence / "43990-mod25-native-delivery.C0X7UFj8"
registered = Path("/home/heca/trureturing-ch39-mod25-threshold-43990")
module = Path("D5/S3/Quantum/AURICOmega/SheetBeat")
previous_run = r605 / "native-run-root/6b206a2ff5803cda17b55140/attempt-1"
attempt = root.parent / "native-run-root/6b206dcf58d046452c0aa7d5/attempt-1"


def file_record(path):
    data = path.read_bytes()
    return {"path": str(path), "bytes": len(data), "sha256": sha256(data).hexdigest()}


def receipt(name):
    path = root / "runs" / name
    status = int((path / "exit").read_text())
    return {"exit_code": status, **{key: file_record(path / key)
            for key in ("invocation.json", "stdout", "stderr", "exit")}}


pass_runs = ("version", "side-deps", "full-deps-retry", "side", "full", "pinned-digests",
             "bridge-retry", "one-point-retry", "typed-comparison-retry", "root-original",
             "table-audit", "addressed-audit-retry")
failed_runs = ("full-deps", "bridge", "one-point", "typed-comparison", "addressed-audit")
runs = {name: receipt(name) for name in (*pass_runs, *failed_runs)}
assert all(runs[name]["exit_code"] == 0 and runs[name]["stderr"]["bytes"] == 0 for name in pass_runs)
assert all(runs[name]["exit_code"] == 1 for name in failed_runs)
for name, original in (
    ("side", joint / "runs/lean-chunks/stdout"),
    ("full", joint / "runs/consumer-chunks/stdout"),
    ("root-original", prior / "affine-residue-closure.original.json"),
    ("addressed-audit-retry", r605 / "point-residue-audit/runs/final/stdout"),
):
    assert (root / "runs" / name / "stdout").read_bytes() == original.read_bytes()
for name in ("side", "full", "typed-comparison-retry"):
    stdout = (root / "runs" / name / "stdout").read_text()
    assert "sorryAx" not in stdout
assert "Iff.rfl" in (root / "runs/typed-comparison-retry/stdout").read_text()
assert (previous_run / "carrier.exit").read_text().strip() == "0"
assert json.loads((previous_run / "status.json").read_text())["status"] == "COMPLETE"

resolved = [Path(line) for name in ("side-deps", "full-deps-retry")
            for line in (root / "runs" / name / "stdout").read_text().splitlines()]
for filename in ("PellLaboratoryDyadicBlockTransport.olean", "PellLaboratoryDyadicThreshold.olean"):
    assert prior / "bridge-objects" / module / filename in resolved
old_module = "PellLaboratoryMod25Threshold"
bridge_module = "PellLaboratoryDyadicThreshold"
for local, original in (
    (root / "JointAffine.olean", joint / "JointAffine.olean"),
    (root / "fresh" / module / (bridge_module + ".olean"), prior / "bridge-objects" / module / (bridge_module + ".olean")),
    (root / "fresh" / module / (old_module + ".olean"), prior / "bridge-objects" / module / (old_module + ".olean")),
    (root / "fresh" / module / (old_module + ".lean"), registered / module / (old_module + ".lean")),
    (root / "fresh" / module / (bridge_module + ".lean"), joint / "inputs/native" / (bridge_module + ".lean")),
):
    assert local.read_bytes() == original.read_bytes()

original_paths = [
    prior / "affine-residue-closure.py", prior / "affine-residue-closure.original.json",
    prior / "affine-residue-closure.exit", prior / "affine-residue-closure.stderr",
    joint / "JointAffine.lean", joint / "JointAffine.olean", joint / "NativeConsumer.lean",
    joint / "inputs/manifest.json", joint / "runs/dependencies.sha256",
    *(joint / "runs" / name / file for name in ("lean-chunks", "consumer-chunks", "lean-first")
      for file in ("argv.json", "cwd", "stdout", "stderr", "exit")),
    *(r605 / "point-residue-audit/runs/final" / file for file in ("argv.json", "cwd", "stdout", "stderr", "exit")),
    previous_run / "result.json", previous_run / "status.json", previous_run / "carrier.exit",
    prior / "consolidated-inputs.sha256", delivery / "registered-inputs.sha256",
    registered / module / (old_module + ".lean"), registered / module / (bridge_module + ".lean"),
    prior / "PellLaboratoryMod25Threshold.consolidated.stdout",
    prior / "PellLaboratoryMod25Threshold.consolidated.stderr",
    prior / "PellLaboratoryMod25Threshold.consolidated.exit",
    evidence / "sshx-r597-thirteenth-and-native.TonxuZZo/mod25-primitive-transfer/PROOF.md",
    joint / "inputs/prior/R604-first-factor.md", joint / "inputs/prior/R604-second-factor.md",
]
local_paths = [root / name for name in (
    "JointAffine.lean", "JointAffine.olean", "NativeConsumer.lean", "NativeConsumer.olean",
    "ReviewTypes.lean", "ReviewTypes.olean", "audit.py", "capture.py", "REVIEW.md", "package_evidence.py",
)]
manifest = {
    "originals": [file_record(path) for path in original_paths],
    "produced": [file_record(path) for path in local_paths],
    "resolved_objects": [{**file_record(path), "resolved_path": str(path.resolve())}
                         for path in dict.fromkeys(resolved)],
    "rebuilds": [file_record(root / "fresh" / module / (stem + extension))
                 for stem in (bridge_module, old_module) for extension in (".lean", ".olean")],
    "runs": runs,
}
(root / "evidence.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")

sweep = json.loads((root / "runs/table-audit/stdout").read_text())
addressed_sweep = json.loads((root / "runs/addressed-audit-retry/stdout").read_text())
for point in (4, 22):
    witness = next(w for w in addressed_sweep["shortest_row_collisions"]
                   if w["modulus"] == 25 and w["point"] == point)
    assert witness["matching_addresses_zero_based"] == [8, 8]
    assert witness["row_word"] == "31" and witness["comparison"] == 0
result = {
    "conclusion": {
        "verdict": "approve",
        "issue": "trureturing-books #8453",
        "summary": "The unchanged R605 side certificate and full native theorem compile and exclude the finite squared Bell threshold under the stated point-root hypotheses at eight residues modulo 25.",
        "theorems": {
            "side": "PellJointAffine.side_for_successful_point",
            "full": "PellJointAffine.no_hit_at_successful_point",
            "exact_side_domain": "JointAffineReview.exact_side_domain",
            "first_submission_comparison": "JointAffineReview.old_condition_at_twelve",
        },
        "certified_points_mod25": [2, 7, 12, 17, 9, 14, 19, 24],
        "arithmetic": sweep,
        "exception_addressed_witness": {
            "points": [4, 22], "chronological_rows": [3, 1], "addresses_zero_based": [8, 8],
            "terminal_sign": 1, "comparison_mod25": 0,
            "receipt": str(root / "runs/addressed-audit-retry/stdout"),
        },
        "unit_semantics": "A unit has nonzero reduction modulo 5. The affine increments vanish pairwise on multiplication modulo 25, and a common pivot index across the five lifts gives an affine inverse. Each checked edge has a unit factor f. Raw scale u propagates as u^2*f and is cancelled with its inverse in the linear side read. The independent audit also exercised every unit on every lane edge.",
        "model_dependencies": {
            "seed": "ww^T/10 with w=(2,1,1,-2), block coordinates (4,1,2,0,0)",
            "reader_and_words": "Fixed laboratory Bell reader and chronological List (Fin 64), nonempty. Any of the three rows may occur in the prefix, and only labels 1 and 2 are signed matching terminal rows.",
            "retention": "One shared real c in [0,1], with X=(1-c)/2 at every row.",
            "algebraic_hypothesis": "The same primitive Q in Z[X], irreducible after rational base change, vanishes at the real X and at a certified point r in ZMod 25.",
            "native_transfer": "Positive trace, the real bound for nonmatching readers, the signed matching identity and integral divisibility of the comparison by Q.",
        },
        "first_submitted_condition": "The registered one-point condition is definitionally equal to HasHitAtRoot 12. The joint theorem adds seven possible roots. The same primitive polynomial, rational irreducibility, real retention, nonempty word and threshold conditions apply. The earlier R597 mathematical writeup separately treats transcendental X.",
        "exact_dependency_consumption": {
            "lean_version": "4.35.0",
            "axioms": ["propext", "Classical.choice", "Quot.sound"],
            "direct_proof_dependencies": [
                "PellJointAffine.side_for_successful_point",
                "PellLaboratoryDyadicThreshold.no_hit_of_side_certificate",
            ],
            "bridge_object": file_record(prior / "bridge-objects" / module / (bridge_module + ".olean")),
            "transport_object": file_record(prior / "bridge-objects" / module / "PellLaboratoryDyadicBlockTransport.olean"),
            "record": str(root / "runs/typed-comparison-retry/stdout"),
            "rebuild": "JointAffine, the shared overlay bridge and the registered one-point module each rebuilt to byte-identical objects.",
        },
        "unresolved": [
            "Real equality at the exceptional or other uncovered point classes remains outside this certificate. A modulo-5 root in these classes alone need not lift to a point root modulo 25.",
            "The modulo-5 root-3 and R603/R604 quadratic quotient obstructions retain their separate hypotheses.",
            "The global crossing, its arithmetic type, finite attainment and strict finite overshoot remain open.",
        ],
        "verification_scope": "Native Lean certificates and arithmetic replay in the assigned target. Book validation is hosted CI only.",
        "artifacts": {"review": str(root / "REVIEW.md"), "evidence": str(root / "evidence.json"),
                      "side_compile": runs["side"], "full_compile": runs["full"],
                      "typed_comparison": runs["typed-comparison-retry"], "independent_replay": runs["table-audit"],
                      "root_replay": runs["root-original"], "addressed_replay": runs["addressed-audit-retry"]},
        "retained_failed_attempts": {key: runs[key] for key in failed_runs},
    },
    "log_ref": str(attempt / "worker.stdout.log"),
}
payload = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
assert set(json.loads(payload)) == {"conclusion", "log_ref"}
(root / "result-ready.json").write_text(payload)
print(f"Verified {len(original_paths)} original evidence files, {len(pass_runs)} passing receipts and {len(failed_runs)} retained failures.")
