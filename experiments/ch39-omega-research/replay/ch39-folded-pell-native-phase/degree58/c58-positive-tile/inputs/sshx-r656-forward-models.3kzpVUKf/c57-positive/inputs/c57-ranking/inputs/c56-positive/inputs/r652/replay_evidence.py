"""Capture archived checker replays with their input streams and return codes."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SOURCES = ROOT / "sources"
R650 = "sshx-r650-depth807-and-native.wKR4n6kA"
R651 = "sshx-r651-frontier-delivery.UQ8qMVoQ"
PYTHON = "/usr/bin/python3.11"
ENV = {"PATH": "/usr/bin:/bin", "LC_ALL": "C", "PYTHONHASHSEED": "0", "TZ": "UTC"}


def digest(data):
    return sha256(data).hexdigest()


def capture(output, argv, cwd, stdin=b"", inputs=()):
    output.mkdir()
    metadata = {
        "argv": argv,
        "cwd": str(cwd),
        "environment": ENV,
        "program_sha256": digest(Path(argv[0]).read_bytes()),
        "inputs_sha256": {str(path): digest(path.read_bytes()) for path in inputs},
    }
    (output / "invocation.json").write_text(json.dumps(metadata, indent=2) + "\n")
    (output / "stdin").write_bytes(stdin)
    completed = subprocess.run(argv, cwd=cwd, env=ENV, input=stdin, capture_output=True)
    (output / "stdout").write_bytes(completed.stdout)
    (output / "stderr").write_bytes(completed.stderr)
    (output / "exit").write_text(f"{completed.returncode}\n")
    return completed


def check_uniform_relocation(fresh, archived, origin):
    computed, expected = map(json.loads, (fresh, archived))
    computed_paths = computed.pop("input_sha256")
    expected_paths = expected.pop("input_sha256")
    assert computed == expected
    assert {
        str(Path(name).relative_to(origin)): sha for name, sha in computed_paths.items()
    } == {
        str(Path(name).relative_to("/tmp/ch39-8453-evidence")): sha
        for name, sha in expected_paths.items()
    }


def replay(output, origin, label, relative, entry, archived, expected_exit=0):
    directory = origin / relative
    run = capture(output / label, [PYTHON, "-B", entry], directory,
                  inputs=(directory / entry,))
    assert run.returncode == expected_exit
    archived_stdout, archived_stderr = (path.read_bytes() for path in archived)
    byte_match = run.stdout == archived_stdout and run.stderr == archived_stderr
    if label == "r650-initial":
        assert run.stdout == archived_stdout == b""
        assert run.stderr.splitlines()[-3:] == archived_stderr.splitlines()[-3:]
        assert run.stderr.endswith(b"AssertionError\n")
    elif label == "r650-uniform" and origin == SOURCES:
        assert run.stderr == archived_stderr == b""
        check_uniform_relocation(run.stdout, archived_stdout, origin)
    else:
        assert byte_match
    return label, {"exit": run.returncode, "stdout_sha256": digest(run.stdout),
                   "stderr_sha256": digest(run.stderr), "byte_identical": byte_match}


def main():
    output = (ROOT / sys.argv[1]).resolve()
    assert output.parent == ROOT
    output.mkdir()
    origin = SOURCES if len(sys.argv) == 2 else Path(sys.argv[2]).resolve()
    positive = Path(R650) / "c54-positive"
    uniform = Path(R650) / "c54-uniform"
    interrupted = Path(R651) / "c55-positive"
    for label, relative, count in (("manifest-positive", positive, 17),
                                    ("manifest-uniform", uniform, 63)):
        directory = SOURCES / relative
        manifest = directory / "evidence.sha256"
        run = capture(output / label,
                      ["/usr/bin/sha256sum", "--check", "--strict", "--quiet", manifest.name],
                      directory, inputs=(manifest,))
        assert run.returncode == 0 and run.stdout == run.stderr == b""
        assert len(manifest.read_bytes().splitlines()) == count
    p = SOURCES / positive
    u = SOURCES / uniform / "replay/c54-final"
    w = SOURCES / interrupted / "replay/c55-positive"
    jobs = (
        ("r650-initial", positive, "verify_c54.initial.py",
         (p / "c54-initial.stdout", p / "c54-initial.stderr"), 1),
        ("r650-positive", positive, "verify_c54.py",
         (p / "coefficients.json", p / "c54.stderr")),
        ("r650-uniform", uniform, "check_c54.py", (u / "stdout", u / "stderr")),
        ("r651-positive", interrupted, "verify_c55.py", (w / "stdout", w / "stderr")),
    )
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(replay, output, origin, *job) for job in jobs]
        receipts = dict(future.result() for future in futures)
    (output / "receipts.json").write_text(json.dumps(receipts, indent=2) + "\n")


if __name__ == "__main__":
    main()
