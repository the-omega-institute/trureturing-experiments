"""Replay the archived R612 checks and independently verify the two addressed ties."""

from hashlib import sha256
import json
from pathlib import Path, PurePosixPath
import subprocess
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
CASES = {
    "classify": "classify-repeat",
    "relations": "relations-repeat",
    "terminal-tables-fixed": "terminal-tables-repeat",
    "focused": None,
    "focused-fixed": None,
    "terminal-tables": None,
}


def pin(raw):
    return {"bytes": len(raw), "sha256": sha256(raw).hexdigest()}


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


def verify_originals(archive, index):
    members = index["members"]
    names = archive.namelist()
    assert len(names) == len(set(names)) and set(names) == set(members)
    for name in names:
        path = PurePosixPath(name)
        assert not path.is_absolute() and ".." not in path.parts
        assert pin(archive.read(name)) == members[name], name

    worker = index["original_worker_path"]
    upstream = index["landed_source"]["inputs"]
    assert upstream == json.loads(archive.read(f"{worker}/inputs/manifest.json"))
    for name, attest in upstream.items():
        assert members[f"{worker}/inputs/{name}"] == {key: attest[key] for key in ("bytes", "sha256")}

    attempt = index["original_attempt_path"]
    status = json.loads(archive.read(f"{attempt}/status.json"))
    batch = json.loads(archive.read(index["original_batch_report"]))
    carrier, = (record for record in batch["workers"] if record["flight_id"] == status["flight_id"])
    assert carrier["receipt_error"] is None and carrier["runner_exit_code"] == 0
    assert status["status"] == "COMPLETE" and status["verdict"] == "propose"
    assert status["work_target"] == f"{index['fixed_evidence_root']}/{worker}"
    assert carrier["run_dir"] == status["run_dir"] == f"{index['fixed_evidence_root']}/{attempt}"
    assert archive.read(f"{attempt}/carrier.exit") == b"0\n"
    assert archive.read(f"{attempt}/completion.sentinel") == b"complete\n"
    assert archive.read(f"{attempt}/result.json") == archive.read(f"{worker}/envelope-ready.json")

    for name, receipt in index["original_runs"].items():
        original = receipt["directory"]
        command = json.loads(archive.read(f"{original}/command.json"))
        assert command["cwd"] == status["work_target"] and command["stdin"] == "empty"
        assert archive.read(f"{original}/exit") == f"{receipt['expected_exit']}\n".encode(), name
        assert command["inputs"] == {
            filename: members[member] for filename, member in receipt["input_snapshots"].items()
        }, name


def install_inputs(archive, work, inputs):
    for filename, member in inputs.items():
        path = work / filename
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(archive.read(member))


def capture(output, argv, cwd, inputs, original=None):
    output.mkdir()
    write_json(output / "invocation.json", {
        "argv": argv, "cwd": str(cwd), "stdin": "empty", "python": sys.version,
        "inputs": {filename: {"source": source, **pin((cwd / filename).read_bytes())}
                   for filename, source in inputs.items()},
        "original_receipt": original,
    })
    ran = subprocess.run(argv, cwd=cwd, input=b"", capture_output=True, check=False)
    (output / "stdout").write_bytes(ran.stdout)
    (output / "stderr").write_bytes(ran.stderr)
    (output / "exit").write_bytes(f"{ran.returncode}\n".encode())
    return ran


def compare_original(archive, receipt, ran, cwd):
    original = receipt["directory"]
    original_command = json.loads(archive.read(f"{original}/command.json"))
    # An isolated replay produces new absolute filenames in tracebacks.
    stderr = ran.stderr.replace(str(cwd).encode(), original_command["cwd"].encode())
    assert ran.returncode == receipt["expected_exit"], original
    assert ran.stdout == archive.read(f"{original}/stdout"), original
    assert stderr == archive.read(f"{original}/stderr"), original


def main(output):
    assert sys.flags.optimize == 0, "Run with assertions enabled."
    out = Path(output).resolve()
    out.mkdir()
    work_root = out / "work"
    work_root.mkdir()
    index = json.loads((HERE / "inputs.json").read_bytes())
    archive_path = HERE / "originals.zip"
    assert pin(archive_path.read_bytes()) == index["originals_archive"]
    runs = index["original_runs"]
    replay_summary = {}

    with ZipFile(archive_path) as archive:
        verify_originals(archive, index)
        for name, repeat in CASES.items():
            receipt = runs[name]
            work = work_root / name
            work.mkdir()
            inputs = receipt["input_snapshots"]
            install_inputs(archive, work, inputs)
            original = receipt["directory"]
            command = json.loads(archive.read(f"{original}/command.json"))
            assert command["argv"][:2] == ["python3", "-IBS"]
            ran = capture(out / name, [sys.executable, *command["argv"][1:]], work, inputs, original)
            compare_original(archive, receipt, ran, work)
            if repeat:
                compare_original(archive, runs[repeat], ran, work)
            replay_summary[name] = {"exit": ran.returncode, "matched_original": True, "matched_repeat": repeat}

        target = index["original_worker_path"]
        work = work_root / "addressed-audit"
        work.mkdir()
        relation_output = "runs/relations/stdout"
        inputs = {**runs["classify"]["input_snapshots"], **runs["relations"]["input_snapshots"],
                  relation_output: f"{target}/{relation_output}"}
        install_inputs(archive, work, inputs)
        (work / "audit.py").write_bytes((HERE / "audit.py").read_bytes())
        inputs["audit.py"] = "packet/audit.py"
        audit = capture(out / "addressed-audit", [sys.executable, "-IBS", "audit.py"], work, inputs)
        assert audit.returncode == 0 and not audit.stderr, audit.stderr.decode()

    summary = {
        "original_members_verified": len(index["members"]),
        "original_exit_codes": {name: receipt["expected_exit"] for name, receipt in runs.items()},
        "fresh_standard_library_replays": replay_summary,
        "direct_matrix_and_language_audit": json.loads(audit.stdout),
    }
    write_json(out / "summary.json", summary)
    print((out / "summary.json").read_text(), end="")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python3 -IBS replay.py NEW_OUTPUT_DIRECTORY")
    main(sys.argv[1])
