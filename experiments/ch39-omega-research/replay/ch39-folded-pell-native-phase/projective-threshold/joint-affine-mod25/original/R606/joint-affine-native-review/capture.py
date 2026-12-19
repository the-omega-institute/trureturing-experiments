import json
import os
from pathlib import Path
import subprocess
import sys
import time

root = Path(__file__).resolve().parent
r605 = root.parents[1] / "sshx-r605-c18-residue-followup.qjrvdkLH" / "joint-affine-lean"
prior = root.parents[1] / "43990-mod25-unit-quotient.oMgxBYM4"
base = Path("/home/heca/trureturing-ch39-dyadic-threshold-43990/.lake")
lean = Path("/home/heca/.cache/trureturing-pinned-runtime/lean-4.35.0-linux/bin/lean")
mode, name, *args = sys.argv[1:]
runs = root / "runs" / name
runs.mkdir(parents=True, exist_ok=False)
tmp = root / "tmp"
tmp.mkdir(exist_ok=True)
env = os.environ.copy()
env["TMPDIR"] = str(tmp)
env.pop("LEAN_SRC_PATH", None)
cwd = root
if mode in {"pinned", "fresh"}:
    overlays = [root, prior / "bridge-objects"] if mode == "pinned" else [root / "fresh", root]
    paths = overlays + [base / "build/lib/lean"] + sorted(base.glob("packages/*/.lake/build/lib/lean"))
    env["LEAN_PATH"] = os.pathsep.join(map(str, paths))
    args = [str(lean), *args]
    if mode == "fresh":
        cwd = root / "fresh"
else:
    if mode == "addressed":
        cwd = root / "addressed"
    env.pop("LEAN_PATH", None)
(runs / "invocation.json").write_text(json.dumps({
    "argv": args, "cwd": str(cwd),
    "environment": {k: env[k] for k in ("TMPDIR", "LEAN_PATH") if k in env},
}, indent=2) + "\n")
started = time.monotonic()
with (runs / "stdout").open("wb") as out, (runs / "stderr").open("wb") as err:
    result = subprocess.run(args, cwd=cwd, env=env, stdout=out, stderr=err)
(runs / "exit").write_text(f"{result.returncode}\n")
print(f"{name} exited {result.returncode} in {time.monotonic() - started:.2f}s")
sys.exit(result.returncode)
