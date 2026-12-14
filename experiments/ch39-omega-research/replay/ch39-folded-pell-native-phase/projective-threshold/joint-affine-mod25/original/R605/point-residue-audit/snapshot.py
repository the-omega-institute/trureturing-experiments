from hashlib import sha256
import json
from pathlib import Path

workspace = Path.cwd()
round_dir = workspace.parent
evidence = round_dir.parent
pointer = evidence / "43990-mod25-unit-quotient.path"
root = Path(pointer.read_text().strip())
r603 = evidence / "sshx-r603-c17-and-crossing.NEZ741dw"
r604 = evidence / "sshx-r604-c18-and-open-windows.PVUzXzWo"
records = []


def keep(source, target):
    data = source.read_bytes()
    destination = workspace / "inputs" / target
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("xb") as file:
        file.write(data)
    records.append({
        "original": str(source),
        "snapshot": str(destination.relative_to(workspace)),
        "bytes": len(data),
        "sha256": sha256(data).hexdigest(),
    })


keep(pointer, "43990-mod25-unit-quotient.path")
keep(round_dir / "goal.json", "goal.json")
root_names = [
    "residue-followup.md",
    "followup.original-inputs.sha256",
    "residue-sweep.original.json",
    "residue-sweep-mod5.original.json",
    "affine-residue-closure.original.json",
    "Mod5RootThree.initial.lean",
    "Mod5RootThree.lean",
    "Mod25UnitClosure.lean",
    "consolidated-inputs.sha256",
    "residue-sweep.exit",
    "residue-sweep-mod5.exit",
    "affine-residue-closure.exit",
    "mod5-proof.exit",
    "mod5-proof-retry.exit",
    "closure.initial.exit",
    "closure.repaired.exit",
    "closure.normalized.exit",
    "PellLaboratoryDyadicThreshold.bridge.exit",
    "PellLaboratoryMod25Threshold.consolidated.exit",
]
for name in root_names:
    keep(root / name, f"root/{name}")

proofs = root / "consolidated-src/D5/S3/Quantum/AURICOmega/SheetBeat"
for name in ("PellLaboratoryDyadicThreshold.lean", "PellLaboratoryMod25Threshold.lean"):
    keep(proofs / name, f"root/{name}")

for label, previous, targets in (
    ("r603", r603, ("mod25-suffix-independent", "mod25-second-factor")),
    ("r604", r604, ("first-factor-lift-residual", "second-factor-review")),
):
    for name in ("goal.json", "manifest.json", "batch-report.json", "batch.exit"):
        keep(previous / name, f"{label}/{name}")
    batch = json.loads((previous / "batch-report.json").read_text())
    for entry in batch["workers"]:
        directory = Path(entry["run_dir"])
        status = json.loads((directory / "status.json").read_text())
        target = Path(status["work_target"]).name
        if target in targets:
            assert entry["receipt_error"] is None and entry["runner_exit_code"] == 0
            for name in ("status.json", "carrier.exit", "result.json", "completion.sentinel"):
                keep(directory / name, f"{label}/{target}/receipt/{name}")

suffix_inputs = r603 / "mod25-suffix-independent/inputs"
for name in ("frame-model.json", "r597-primitive.md", "manifest.json"):
    keep(suffix_inputs / name, f"r603/mod25-suffix-independent/{name}")
for label, previous, names in (
    ("r603", r603, ("mod25-suffix-independent/REVIEW.md", "mod25-second-factor/PROOF.md")),
    ("r604", r604, ("first-factor-lift-residual/PROOF.md", "second-factor-review/REVIEW.md")),
):
    for name in names:
        keep(previous / name, f"{label}/{name}")

with (workspace / "inputs/manifest.json").open("x") as file:
    json.dump(records, file, indent=2)
    file.write("\n")
print(f"Preserved {len(records)} input files and receipts.")
