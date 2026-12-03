"""Recompute the four-sector certificates using only small, immutable input files."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import flint


HERE = Path(__file__).resolve().parent
RAW = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
CENSUS = "ch39-shell-zero-alias-height-300b.json"
MARGINS = "ch39-reflected-shared-radius"
RESOLVER = "ch39-prime19-zero-alias"
OLD_ZERO = "ch39-difference-clock-event-fft-certify.stdout.json"


def fetch(item):
    path, pin = item
    commit = pin["commit"]
    with urlopen(f"{RAW}/{commit}/{path}", timeout=45) as response:
        data = response.read()
    if sha256(data).hexdigest() != pin["sha256"]:
        raise ValueError(f"SHA-256 mismatch at {commit}:{path}")
    return Path(path).name, data


def compare(folder, expected, *command):
    process = run([sys.executable, "-B", *map(str, command)], cwd=folder, capture_output=True)
    if process.returncode or process.stdout != expected:
        sys.stderr.buffer.write(process.stderr)
        sys.stderr.buffer.write(process.stdout)
        cause = f"exit {process.returncode}" if process.returncode else "certificate differs"
        raise RuntimeError(f"{command[0]}: {cause}")


def main():
    if (flint.__version__, flint.__FLINT_VERSION__) != ("0.9.0", "3.6.0"):
        raise RuntimeError("Use python-flint 0.9.0 with FLINT 3.6.0")
    pins = json.loads((HERE / "inputs.json").read_bytes())
    with ThreadPoolExecutor(max_workers=6) as pool:
        inputs = dict(pool.map(fetch, pins.items()))
    gauge_pins = json.loads((HERE / "gauge/gauge_825_finer.json").read_bytes())["pinned_sha256"]
    prime_pins = json.loads((HERE / "vacuum/prime-selection-heldout.json").read_bytes())["source_digests"]
    with TemporaryDirectory() as scratch:
        temp = Path(scratch)
        for folder in ("gauge", "chirality", "flavor", "vacuum"):
            (temp / folder).mkdir()
            for path in (HERE / folder).iterdir():
                if path.suffix in (".py", ".json"):
                    (temp / folder / path.name).write_bytes(path.read_bytes())

        source = temp / "source"
        source.mkdir()
        for name, data in inputs.items():
            (source / name).write_bytes(data)
        for folder, names in (
            ("gauge", gauge_pins),
            ("vacuum", (Path(value["path"]).name for value in prime_pins.values())),
        ):
            pinned = temp / folder / "pinned"
            pinned.mkdir()
            for name in names:
                (pinned / name).write_bytes(inputs[name])
        (temp / "flavor" / "old-zero-certificate.json").write_bytes(inputs[OLD_ZERO])

        part = temp / "flavor" / "part-0825.json"
        tasks = [
            ("source", f"{RESOLVER}.json", f"{RESOLVER}.py", "--inputs", source, "--part-825", part),
            ("source", f"{MARGINS}.json", f"{MARGINS}.py"),
            ("gauge", "ordinate.json", "verify_ordinate.py", part),
            ("gauge", "gauge_825.json", "gauge_825.py"),
            ("gauge", "gauge_825_finer.json", "gauge_825.py", "1/512"),
            ("chirality", "phase-certificate.json", "replay_chiral_holdout.py", source / CENSUS),
            ("flavor", "observables.json", "check.py"),
            ("vacuum", "prime-selection-heldout.json", "prime-selection-heldout.py"),
            ("vacuum", "ch39-reflected-radius-heldout.json", "ch39-reflected-radius-heldout.py"),
        ]

        def verify(task):
            folder, expected, *command = task
            target = temp / folder
            compare(target, (target / expected).read_bytes(), *command)
            return expected

        with ThreadPoolExecutor(max_workers=4) as pool:
            checks = list(pool.map(verify, tasks))
        print(json.dumps({"sha256_verified_pins": len(pins), "byte_identical": checks}, indent=2))


if __name__ == "__main__":
    main()
