from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
target = root / sys.argv[1]
target.mkdir()
files = [root / "verify.py", root / "capture.py", *sorted((root / "inputs").rglob("*"))]
argv = [sys.executable, "-B", str(root / "verify.py")]
(target / "invocation.json").write_text(json.dumps({
    "argv": argv,
    "cwd": str(root),
    "inputs_sha256": {
        str(path.relative_to(root)): sha256(path.read_bytes()).hexdigest()
        for path in files if path.is_file()
    },
}, indent=2) + "\n")
(target / "stdin").touch(exist_ok=False)
with (target / "stdin").open("rb") as stdin, (target / "stdout").open("wb") as stdout, (target / "stderr").open("wb") as stderr:
    result = subprocess.run(argv, cwd=root, stdin=stdin, stdout=stdout, stderr=stderr)
(target / "exit").write_text(f"{result.returncode}\n")
sys.exit(result.returncode)
