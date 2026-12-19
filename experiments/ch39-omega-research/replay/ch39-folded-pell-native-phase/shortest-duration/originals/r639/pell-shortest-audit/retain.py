"""Retain proof inputs and receipt metadata, leaving diagnostic streams opaque."""
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess

target = Path(__file__).resolve().parent
batch = target.parent
old = batch.parent / "sshx-r638-c42-and-finite-carrier.MnTuvxGe"
shortest = old / "pell-native-shortest"
attempt = Path("/home/heca/.sshx/6b20f84223939f55570c4ae3/attempt-1")
model = Path("/home/heca/trureturing")
model_pin = "33b070763fe518b562f133e8d4abe9b2ea54f734"
model_path = "D5/S3/Quantum/AURICOmega/SheetBeat/Klein64NineMatrixSquare.lean"
inputs = target / "inputs"
origins = {}


def retain(source, name):
    dest = inputs / name
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, dest)
    origins[name] = {"source": str(source), "sha256": sha256(dest.read_bytes()).hexdigest()}


for source, name in [
    (batch / "goal.json", "goal.json"),
    (batch / "manifest.json", "manifest.json"),
    (target / "brief.md", "brief.original.md"),
    (attempt / "brief.md", "worker-brief.original.md"),
    (old / "goal.json", "r638/goal.json"),
    (old / "manifest.json", "r638/manifest.json"),
    (old / "batch-report.json", "r638/batch-report.json"),
    (old / "batch.exit", "r638/batch.exit"),
    (old / "parallel-measured.utc", "r638/parallel-measured.utc"),
    (old / "native-active-pids.txt", "r638/native-active-pids.txt"),
    (old / "native-codex-pids.txt", "r638/native-codex-pids.txt"),
]:
    retain(source, name)
for source in sorted(shortest.rglob("*")):
    if source.is_file():
        retain(source, "r638/pell-native-shortest/" + str(source.relative_to(shortest)))

report = json.loads((old / "batch-report.json").read_bytes())
for worker in report["workers"]:
    run = Path(worker["run_dir"])
    receipt = json.loads((run / "status.json").read_bytes())
    retain(run / "status.json", f'r638/receipts/{worker["flight_id"]}/status.json')
    retain(run / "carrier.exit", f'r638/receipts/{worker["flight_id"]}/carrier.exit')
    if Path(receipt["work_target"]).name == "pell-native-shortest":
        for name in ("result.json", "completion.sentinel", "brief.md"):
            retain(run / name, f'r638/receipts/{worker["flight_id"]}/{name}')
        diagnostic_bytes = {
            name: Path(ref).stat().st_size
            for name, ref in receipt["log_refs"].items()
        }
        (inputs / "r638/diagnostic-sizes.json").write_text(json.dumps(diagnostic_bytes, indent=2) + "\n")

model_bytes = subprocess.check_output(["git", "-C", str(model), "show", f"{model_pin}:{model_path}"])
(inputs / "pinned-model.lean").write_bytes(model_bytes)
origins["pinned-model.lean"] = {
    "source": f"{model}:{model_pin}:{model_path}",
    "sha256": sha256(model_bytes).hexdigest(),
}
assert model_bytes == (inputs / "r638/pell-native-shortest/inputs/pinned.lean").read_bytes()
(inputs / "origins.json").write_text(json.dumps(origins, indent=2, sort_keys=True) + "\n")
