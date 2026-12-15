"""Keep the exact invocation, code, streams and status of a verification run."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

name, directory, filename, *arguments = sys.argv[1:]
root = Path(__file__).resolve().parent
destination = root / "runs" / name
destination.mkdir(parents=True)
directory = (root / directory).resolve()
source = directory / filename
shutil.copyfile(source, destination / "source.py")
argv = [sys.executable, "-I", "-B", filename, *arguments]
record = {
    "argv": argv,
    "cwd": str(directory),
    "python_version": sys.version,
    "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
}
(destination / "invocation.json").write_text(json.dumps(record, indent=2) + "\n")
stdin = destination / "stdin"
stdin.write_bytes(b"")
with stdin.open("rb") as incoming, (destination / "stdout").open("wb") as out, (
    destination / "stderr"
).open("wb") as err:
    result = subprocess.run(argv, stdin=incoming, stdout=out, stderr=err, cwd=directory)
(destination / "exit").write_text(f"{result.returncode}\n")
sys.exit(result.returncode)
