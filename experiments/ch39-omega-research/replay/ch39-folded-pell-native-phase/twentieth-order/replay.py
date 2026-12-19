"""Replay the degree-20 Pell evidence from the extracted certificate."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
C20 = "42991309999525928349/144115188075855872"
NATIVE_PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
STREAMS = ("stdout", "stderr", "exit")
# Keep the original path spelling in generated receipts and read the extracted bytes.
LAUNCHER = """
from importlib.machinery import PathFinder, SourceFileLoader
from importlib.util import spec_from_file_location
import os
from pathlib import Path
import runpy
import sys

history, archive, logical, snapshot = map(Path, sys.argv[1:])
allowed = [archive.parent, *(Path(path) for path in sys.path if path and
                             path in os.environ.get("PYTHONPATH", "").split(os.pathsep))]
read_bytes = Path.read_bytes
original_open, original_stat, original_resolve = Path.open, Path.stat, Path.resolve

def historical(path):
    path = Path(os.path.abspath(path))
    return path.is_relative_to(history) and not any(path.is_relative_to(root) for root in allowed)

def relocated(path):
    normalized = Path(os.path.abspath(path))
    return archive / normalized.relative_to(history) if historical(normalized) else path

def archived_open(path, *args, **kwargs):
    return original_open(Path(relocated(path)), *args, **kwargs)

def archived_stat(path, *args, **kwargs):
    return original_stat(Path(relocated(path)), *args, **kwargs)

def archived_resolve(path, *args, **kwargs):
    return Path(os.path.abspath(path)) if historical(path) else original_resolve(path, *args, **kwargs)

Path.open, Path.stat, Path.resolve = archived_open, archived_stat, archived_resolve
original_run_path = runpy.run_path

def archived_run_path(path, *args, **kwargs):
    return original_run_path(str(relocated(path)), *args, **kwargs)

runpy.run_path = archived_run_path

class ArchivedSource(SourceFileLoader):
    def get_code(self, fullname):
        return self.source_to_code(read_bytes(Path(relocated(self.path))), self.path)

class ArchivedFinder(PathFinder):
    @classmethod
    def find_spec(cls, fullname, path=None, target=None):
        paths = [str(relocated(item)) if item else item for item in (sys.path if path is None else path)]
        spec = super().find_spec(fullname, paths, target)
        if spec and isinstance(spec.loader, SourceFileLoader) and Path(spec.origin).is_relative_to(archive):
            original = history / Path(spec.origin).relative_to(archive)
            locations = [str(original.parent)] if spec.submodule_search_locations is not None else None
            return spec_from_file_location(fullname, str(original),
                                           loader=ArchivedSource(fullname, str(original)),
                                           submodule_search_locations=locations)
        return spec

sys.meta_path[sys.meta_path.index(PathFinder)] = ArchivedFinder
sys.argv = [str(logical)]
sys.path.insert(0, str(logical.parent))

def reject_original_open(event, args):
    if event == 'open' and isinstance(args[0], (str, bytes)) and historical(os.fsdecode(args[0])):
        raise RuntimeError(f'Unexpected direct read of historical data: {args[0]}')

sys.addaudithook(reject_original_open)
exec(compile(read_bytes(snapshot), str(logical), 'exec'),
     {'__name__': '__main__', '__file__': str(logical)})
"""


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def pin(raw):
    return {"bytes": len(raw), "sha256": sha256(raw).hexdigest()}


def read_json(path):
    return json.loads(path.read_bytes())


def write_json(path, data):
    path.write_text(json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def capture(directory, argv, cwd, environment, inputs):
    directory.mkdir()
    write_json(directory / "invocation.json",
               {"argv": argv, "cwd": str(cwd), "environment": environment, "inputs": inputs,
                "python": sys.version})
    with (directory / "stdout").open("wb") as stdout, (directory / "stderr").open("wb") as stderr:
        status = subprocess.run(argv, cwd=cwd, env=environment, stdin=subprocess.DEVNULL,
                                stdout=stdout, stderr=stderr, check=False).returncode
    (directory / "exit").write_text(f"{status}\n", encoding="ascii")
    require(status == 0, f"Exit {status}. See {directory / 'stderr'}")


def verify_workers(root, index, history):
    for label, record in index["workers"].items():
        attempt = root / record["attempt"]
        status = read_json(attempt / "status.json")
        result = read_json(attempt / "result.json")
        require(set(result) == {"conclusion", "log_ref"} and isinstance(result["conclusion"], dict)
                and bool(result["log_ref"]) and isinstance(result["log_ref"], str), label)
        require(status["status"] == status["reason_code"] == "COMPLETE"
                and status["execution_failure"] is None and status["carrier_exit"] == 0
                and status["stage"] == record["stage"]
                and status["work_target"] == str(history / record["source"])
                and status["verdict"] == result["conclusion"]["verdict"] == record["verdict"], label)
        require((attempt / "carrier.exit").read_bytes() == b"0\n"
                and (attempt / "completion.sentinel").read_bytes() == b"complete\n", label)


def replay_case(label, case, archive, output, history, env):
    original = archive / case["receipt"]
    invocation = read_json(original / "invocation.json")
    logical = Path(invocation["argv"][-1])
    snapshot = original / case["snapshot"]
    script = pin(snapshot.read_bytes())
    require(script["sha256"] == invocation["script_sha256"], label)
    require((original / "exit").read_bytes() == f"{case['exit']}\n".encode()
            and bool((original / "stderr").read_bytes()) == bool(case["exit"]), label)
    if case["exit"]:
        return None
    require(pin((archive / logical.relative_to(history)).read_bytes()) == script, label)
    cwd = archive / Path(invocation["cwd"]).relative_to(history)
    argv = [sys.executable, *invocation["argv"][1:-1], "-c", LAUNCHER,
            str(history), str(archive), str(logical), str(snapshot)]
    receipt = output / "runs" / label
    capture(receipt, argv, cwd, env, {
        "snapshot": {"path": str(snapshot), **script},
        "historical_invocation": {"path": str(original / "invocation.json"),
                                  **pin((original / "invocation.json").read_bytes())},
        "manifest": {"path": str(HERE / "inputs.json"), **pin((HERE / "inputs.json").read_bytes())},
    })
    for stream in STREAMS:
        require((receipt / stream).read_bytes() == (original / stream).read_bytes(),
                f"{label} {stream} differs from {original / stream}")
    return read_json(receipt / "stdout")


def verify_mathematics(runs, predecessor):
    lower = runs["r609-lower-independent"]
    proposed = runs["r608-lower-final"]
    phase = runs["r609-phase-exact"]
    physical = runs["r608-physical-exact"]
    require(proposed == runs["r608-lower-verified"] and phase == runs["r609-phase-repeat"], "Repeated runs")
    require(lower["coefficient_C20_lower"] == proposed["minimum_C20_lower"] == C20, "Degree-20 coefficient")
    upper = phase["upper"]
    polynomial = lower["P20_lower_low_to_high"]
    require(polynomial == proposed["P19_low_to_high"] + [C20]
            == predecessor["P19_low_to_high"] + [C20] == upper["P19_low_to_high"] + [C20], "Degree-19 prefix")
    require(lower["Y10_low_to_high"] == proposed["Y10_low_to_high"]
            == predecessor["Y10_low_to_high"] == upper["Y10_low_to_high"], "Degree-19 target")
    groups = lower["degree20_groups"]
    require(groups == proposed["degree20_groups"] == upper["degree20_groups"]
            and groups[0]["coefficient"] == C20
            and groups[1]["gap_from_minimum"] == proposed["degree20_gap"] == str(Fraction(3, 2**40)),
            "Degree-20 ranks")
    require(lower["pure19_jets_at_Y10_through_degree21"] == proposed["pure19_jets_at_Y10_through_degree21"]
            and lower["predecessor_increments_at_degree20"] == upper["additions"]
            == physical["mixing"]["pure_predecessor_degree20_addition"], "Nineteen-row reference")
    require(phase["model_pin"] == physical["native_pin"] == predecessor["native_pin"] == NATIVE_PIN
            and phase["paths"] == physical["composite_paths"] == 2688, "Native model and paths")
    for order in (18, 19):
        key = f"native_attachment{order}"
        witnesses = phase["attachments"][key]
        require(len(witnesses) == 12 and witnesses.keys() == physical[key].keys(), key)
        for suffix, witness in witnesses.items():
            original = physical[key][suffix]
            require(all(witness[field] == original[field] for field in
                        ("addresses", "rows", "centers", "sides", "entering_lag"))
                    and witness["parity"] == original["length_parity"]
                    and witness["composites"] == original["composite_paths"], suffix)
    require(set(phase["attachments"]["native_attachment19"]) == set(upper["additions"])
            and len(groups[0]["endings"]) == 4, "Attachment coverage")
    require(phase["algebra"]["moments"] == physical["arithmetic"]["signed_moments_0_to_5"]
            == [0, 0, 0, 0, 0, 122880] and phase["algebra"]["pair_counts"] == [120, 120]
            and (upper["earlier_prefix_order"], upper["phase_excess_order"],
                 upper["witness_remainder_order"]) == (21, 22, 21), "Fifth difference and errors")
    return {
        "C20": C20, "P20_low_to_high": polynomial, "Y10_low_to_high": lower["Y10_low_to_high"],
        "degree20_gap": groups[1]["gap_from_minimum"], "minimizing_endings": groups[0]["endings"],
        "native_pin": NATIVE_PIN, "native_attachments": {18: 12, 19: 12}, "composite_paths": 2688,
        "approved_phase_miss": "O(eta^11)", "approved_word_length": "O(eta^-1)",
        "approved_loss_remainder": "O(eta^21)",
        "unresolved": ["degree-21 coefficient within this certificate", "fixed-retention global crossing",
                       "finite attainment", "exact fixed-retention switches",
                       "explicit validity window", "shortest passing lengths"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="fresh directory for extracted evidence and receipts")
    parser.add_argument("--dependency-dir", type=Path, help="directory with SymPy 1.14.0 and mpmath 1.3.0")
    parser.add_argument("--replay-predecessor", action="store_true", help="also rerun the verified order-19 packet")
    args = parser.parse_args()
    require(__debug__, "Run with assertions enabled")
    index = read_json(HERE / "inputs.json")
    family = HERE.parent
    prior = index["predecessor"]
    for name, expected in prior["members"].items():
        require(pin((family / name).read_bytes()) == expected, name)
    prior_index = read_json(family / "nineteenth-order/inputs.json")
    require(len(prior_index["members"]) == prior["inherited_original_members"]
            and all(index["members"].get(name) == expected
                    for name, expected in prior_index["members"].items()), "Inherited evidence")
    env = {"PATH": os.defpath, "LC_ALL": "C", "PYTHONHASHSEED": "0", "PYTHONNOUSERSITE": "1"}
    if args.dependency_dir:
        env["PYTHONPATH"] = str(args.dependency_dir.resolve())
    output = args.output.resolve()
    output.mkdir(parents=True)
    archive = output / "originals"
    originals = HERE / "originals.zip"
    require(pin(originals.read_bytes()) == index["originals_archive"], "Original evidence archive")
    helpers = run_path(str(family / "twelfth-order/replay.py"))
    helpers["unpack_archive"](archive, index, originals)
    history = Path(index["historical_evidence_root"])
    verify_workers(archive, index, history)
    helpers["compare_model"](family / "phase-envelope/model.json", archive / prior_index["native"])
    (output / "runs").mkdir()
    capture(output / "versions", [sys.executable, "-B", "-c",
            "import platform, sympy, mpmath; print(platform.python_version(), sympy.__version__, mpmath.__version__); "
            "assert (platform.python_version(), sympy.__version__, mpmath.__version__) == ('3.11.2','1.14.0','1.3.0')"],
            HERE, env, {})
    predecessor_receipt = archive / prior["replay_receipt"]
    def replay_predecessor():
        predecessor_script = family / "nineteenth-order/replay.py"
        predecessor_output = output / "predecessor"
        argv = [sys.executable, "-B", str(predecessor_script), str(predecessor_output)]
        if args.dependency_dir:
            argv.extend(["--dependency-dir", str(args.dependency_dir.resolve())])
        receipt = output / "predecessor-receipt"
        capture(receipt, argv, family, env, prior["members"])
        for stream in STREAMS:
            require((receipt / stream).read_bytes() == (predecessor_receipt / stream).read_bytes(),
                    f"Order-19 {stream} differs")
        require((predecessor_output / "summary.json").read_bytes() == (archive / prior["receipt"]).read_bytes(),
                "Order-19 summary differs")
    with ThreadPoolExecutor(max_workers=5) as pool:
        predecessor_job = pool.submit(replay_predecessor) if args.replay_predecessor else None
        jobs = {label: pool.submit(replay_case, label, case, archive, output, history, env)
                for label, case in index["cases"].items()}
        runs = {label: job.result() for label, job in jobs.items()}
        if predecessor_job:
            predecessor_job.result()
    summary = verify_mathematics(runs, read_json(archive / prior["receipt"]))
    summary.update({
        "predecessor": prior, "predecessor_replayed": args.replay_predecessor,
        "original_members": len(index["members"]), "worker_records": index["workers"],
        "byte_identical_receipts": sorted(label for label, result in runs.items() if result is not None),
        "preserved_failures": {label: case["receipt"] for label, case in index["cases"].items() if case["exit"]},
    })
    write_json(output / "summary.json", summary)
    sys.stdout.buffer.write((output / "summary.json").read_bytes())


if __name__ == "__main__":
    main()
