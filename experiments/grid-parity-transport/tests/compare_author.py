"""Exercise default, explicit and invalid output paths against the paper's program."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

source, executable, historical = (Path(arg).resolve() for arg in sys.argv[1:])
assert sha256(source.read_bytes()).hexdigest() == "9356bd14bba1f256015b4c1d023915dc30c4ffe71ad4e3eab01d0292cce898eb"
expected = json.loads(historical.read_bytes())
default = Path("parity-transport-verification.json")
nested = Path("result directory/report.json")

with TemporaryDirectory() as temp:
    root = Path(temp)
    for label, args, report, status in (
        ("default", [], default, 0),
        ("nested", ["--output", str(nested)], nested, 0),
        ("missing", ["--output"], None, 2),
        ("unknown", ["--wrong"], None, 2),
        ("unwritable", ["--output", "file/child.json"], None, 1),
    ):
        copies = []
        for name, command in (("author", [sys.executable, "-I", "-B", source]), ("release", [executable])):
            work = root / label / name
            work.mkdir(parents=True)
            (work / "file").write_text("preserve")
            run = subprocess.run([*command, *args], cwd=work, capture_output=True, timeout=600)
            assert run.returncode == status, (label, name, run.returncode, run.stderr)
            assert bool(run.stderr) == bool(status), (label, name, run.stderr)
            content = (work / report).read_bytes() if report else None
            if content:
                assert json.loads(content) == expected
                assert json.loads(run.stdout.splitlines()[-1]) == expected
            else:
                assert set(work.iterdir()) == {work / "file"}
            assert (work / "file").read_text() == "preserve"
            copies.append((run.stdout, content))
        assert copies[0] == copies[1], label
        print(label, status, flush=True)
