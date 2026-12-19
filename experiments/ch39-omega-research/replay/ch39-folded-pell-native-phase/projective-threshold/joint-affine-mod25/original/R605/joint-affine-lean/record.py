"""Run one invocation and preserve argv, cwd, stdout, stderr, and exit."""

import json
import subprocess
import sys
from pathlib import Path

label, *argv = sys.argv[1:]
run = Path("runs", label)
run.mkdir()
(run / "argv.json").write_text(json.dumps(argv) + "\n")
(run / "cwd").write_text(str(Path.cwd()) + "\n")
with (run / "stdout").open("wb") as out, (run / "stderr").open("wb") as err:
    exit_code = subprocess.run(argv, stdout=out, stderr=err, check=False).returncode
(run / "exit").write_text(f"{exit_code}\n")
raise SystemExit(exit_code)
