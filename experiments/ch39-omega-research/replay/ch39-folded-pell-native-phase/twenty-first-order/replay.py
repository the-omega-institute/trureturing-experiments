"""Replay the degree-21 Pell evidence against the pinned R612 certificate."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
FAMILY = HERE.parent
C20_PIN = "99377cfdde8a9e3efe955d313fdd067feeb3a15730358b4e6093a97faa4a2a23"
C21 = "616176452095844629867/1152921504606846976"
GAP = "3/4398046511104"
SHIFT = "1287229717/268435456"
STREAMS = ("stdout", "stderr", "exit")

# The historical checkers embed source paths in their receipts. Present their
# original path labels while serving reads exclusively from the extracted bytes.
LAUNCHER = """
from hashlib import sha1
from importlib.machinery import SourceFileLoader
import json
import os
from pathlib import Path
import runpy
import shutil
import subprocess
import sys

spec = json.loads(Path(sys.argv[1]).read_bytes())
history, archive, output, source, cwd = map(Path, (spec['history'], spec['archive'],
    spec['output'], spec['source'], spec['cwd']))
physical = (output, *map(Path, spec['allow']))
mode = spec['mode']
path_open, path_stat, path_cwd, path_mkdir = Path.open, Path.stat, Path.cwd, Path.mkdir
raw_copy, raw_run = shutil.copyfile, runpy.run_path

def historical(path):
    return path.is_absolute() and path.is_relative_to(history) and not any(
        path.is_relative_to(root) for root in physical)

def relocated(path):
    path = Path(path)
    if mode == 'preserve' and path.is_relative_to(cwd / 'originals'):
        return output / path.relative_to(cwd)
    if historical(path):
        return archive / path.relative_to(history)
    return path

def archived_open(path, *args, **kwargs):
    return path_open(relocated(path), *args, **kwargs)

def archived_stat(path, *args, **kwargs):
    return path_stat(relocated(path), *args, **kwargs)

def archived_run(path, *args, **kwargs):
    return raw_run(str(relocated(path)), *args, **kwargs)

class ArchivedSource(SourceFileLoader):
    def get_code(self, fullname):
        return self.source_to_code(Path(self.path).read_bytes(), self.path)

original_loader = SourceFileLoader.get_code
def archived_code(loader, fullname):
    if historical(Path(loader.path)):
        return ArchivedSource(loader.name, loader.path).get_code(fullname)
    return original_loader(loader, fullname)

Path.open, Path.stat = archived_open, archived_stat
SourceFileLoader.get_code, runpy.run_path = archived_code, archived_run
if mode == 'preserve':
    Path.cwd = classmethod(lambda cls: cwd)
    Path.mkdir = lambda path, *a, **kw: path_mkdir(relocated(path), *a, **kw)
    shutil.copyfile = lambda src, dst, *a, **kw: raw_copy(relocated(src), relocated(dst), *a, **kw)

if mode == 'git':
    git_inputs = spec['git_inputs']
    def archived_git(argv, *, env):
        assert argv[:3] == ['git', '-C', spec['args'][0]], argv
        command = argv[3:]
        pin = spec['pin']
        if command == ['rev-parse', pin + '^{tree}']:
            raw = (archive / git_inputs['git:' + pin + '/commit']).read_bytes()
            assert sha1(b'commit ' + str(len(raw)).encode() + b'\\0' + raw).hexdigest() == pin
            tree, = [line.split()[1] for line in raw.splitlines() if line.startswith(b'tree ')]
            return tree + b'\\n'
        if command == ['cat-file', 'commit', pin]:
            return (archive / git_inputs['git:' + pin + '/commit']).read_bytes()
        assert command[:1] == ['show'] and len(command) == 2, argv
        return (archive / git_inputs['git:' + command[1]]).read_bytes()
    subprocess.check_output = archived_git

def reject_original_open(event, args):
    if event == 'open' and isinstance(args[0], (bytes, str)):
        path = Path(os.path.abspath(os.fsdecode(args[0])))
        if historical(path):
            raise RuntimeError(f'Unexpected direct read of historical data: {path}')
    if event == 'subprocess.Popen':
        raise RuntimeError('Historical checkers must use archived inputs')

sys.addaudithook(reject_original_open)
sys.argv = [str(source), *spec['args']]
source_bytes = source.read_bytes()
code = compile(source_bytes, str(source), 'exec')
if mode == 'preserve':
    import linecache
    import traceback as error_display
    source_lines = source_bytes.decode('utf-8').splitlines(keepends=True)
    linecache.cache[str(source)] = (len(source_bytes), None, source_lines, str(source))

    def show_preservation_error(kind, error, traceback):
        # Direct execution of the captured checker starts at its own source frame.
        if traceback is not None and traceback.tb_frame.f_code.co_filename == '<string>':
            traceback = traceback.tb_next
        error_display.print_exception(kind, error, traceback)

    sys.excepthook = show_preservation_error
exec(code, {'__name__': '__main__', '__file__': str(source)})
"""


def require(condition, message):
    if not condition:
        raise ValueError(message)


def pin(raw):
    return {"bytes": len(raw), "sha256": sha256(raw).hexdigest()}


def read_json(path):
    return json.loads(path.read_bytes())


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


def same_streams(fresh, historical):
    for name in STREAMS:
        require((fresh / name).read_bytes() == (historical / name).read_bytes(),
                f"{fresh.name} {name} differs from {historical / name}")


def capture(directory, argv, cwd, env, inputs, expected_exit=0):
    directory.mkdir()
    write_json(directory / "invocation.json", {
        "argv": argv, "cwd": str(cwd), "environment": env, "inputs": inputs, "stdin": "empty",
    })
    with (directory / "stdout").open("wb") as stdout, (directory / "stderr").open("wb") as stderr:
        status = subprocess.run(argv, cwd=cwd, env=env, stdin=subprocess.DEVNULL,
                                stdout=stdout, stderr=stderr, check=False).returncode
    (directory / "exit").write_text(f"{status}\n", encoding="ascii")
    require(status == expected_exit, f"Exit {status} in {directory.name}. See {directory / 'stderr'}")


def verify_captured_inputs(input_path, original, archive):
    fresh = read_json(input_path)
    expected = read_json(original / "input-index.json")
    require(fresh.keys() == expected.keys(), "Independent lower input names")
    for ref, item in fresh.items():
        archived = archive / Path(expected[ref]["snapshot"]).relative_to(
            Path("/tmp/ch39-8453-evidence")
        )
        require(Path(item["snapshot"]).read_bytes() == archived.read_bytes(), ref)
        require({k: v for k, v in item.items() if k != "snapshot"}
                == {k: v for k, v in expected[ref].items() if k != "snapshot"}, ref)


def replay_case(label, case, archive, output, history, env, lower_python, allow):
    original = archive / case["receipt"]
    invocation = read_json(original / "invocation.json")
    script = archive / case["script"]
    require(pin(script.read_bytes())["sha256"] == invocation["script_sha256"], label)
    require((original / "exit").read_bytes() == f"{case['exit']}\n".encode(), label)
    case_dir = output / "work" / label
    case_dir.mkdir()
    mode = case["mode"]
    logical_cwd = Path(invocation["cwd"])
    cwd = archive / logical_cwd.relative_to(history)
    interpreter = lower_python if mode == "git" else sys.executable
    args = invocation["argv"][3:]
    if mode == "git":
        args = [args[0], str(case_dir), args[2]]
    spec = {
        "mode": mode, "history": str(history), "archive": str(archive),
        "output": str(case_dir), "source": invocation["argv"][2], "cwd": str(logical_cwd),
        "args": args, "allow": allow, "git_inputs": case.get("inputs", {}),
        "pin": "33b070763fe518b562f133e8d4abe9b2ea54f734",
    }
    config = case_dir / "input.json"
    write_json(config, spec)
    argv = [interpreter, "-B", "-c", LAUNCHER, str(config)]
    receipt = output / "runs" / label
    capture(receipt, argv, cwd, env, {
        str(path): pin(path.read_bytes()) for path in (config, script, original / "invocation.json", HERE / "inputs.json")
    }, expected_exit=case["exit"])
    if mode == "git":
        verify_captured_inputs(case_dir / "input-index.json", original, archive)
        fresh, archived = (read_json(place / "stdout") for place in (receipt, original))
        if fresh["engine"]["python"] != archived["engine"]["python"]:
            archived["engine"]["python"] = fresh["engine"]["python"]
            require(fresh == archived, f"{label} JSON differs after Python version normalization")
            for name in ("stderr", "exit"):
                require((receipt / name).read_bytes() == (original / name).read_bytes(), label)
            return fresh, "python-version-normalized"
    same_streams(receipt, original)
    if label == "degree21-phase-review-preserved":
        require((case_dir / "originals/manifest.json").read_bytes()
                == (cwd / "originals/manifest.json").read_bytes(), "Repaired preservation manifest")
    if mode == "preserve":
        return None, "byte-identical"
    return read_json(receipt / "stdout"), "byte-identical"


def verify_mathematics(runs, prior):
    lower = runs["degree21-lower-exact"]
    first = runs["degree21-exact-review-first"]
    independent = runs["degree21-exact-review-exact"]
    upper = runs["degree21-physical-exact"]
    jets = runs["degree21-phase-review-jets-newton"]
    addresses = runs["degree21-phase-review-addresses"]
    polynomial = prior["P20_low_to_high"]
    require(polynomial == lower["P20_low_to_high"] == first["P20_low_to_high"]
            == independent["P20_low_to_high"] and len(polynomial) == 21, "C20 polynomial")
    require(prior["degree20_gap"] == lower["inherited_degree20_gap"]
            == independent["degree20_groups"][1]["gap_from_minimum"]
            and prior["minimizing_endings"] == lower["minimizing19"]
            == independent["degree20_groups"][0]["endings"], "C20 branch selection")
    require(prior["Y10_low_to_high"] == lower["Y10_low_to_high"] == first["Y10_low_to_high"]
            == independent["Y10_low_to_high"] == upper["Y10_low_to_high"] == jets["Y10_low_to_high"], "C20 phase")
    p21 = polynomial + [C21]
    require(p21 == lower["P21_lower_low_to_high"] == first["P21_lower_low_to_high"]
            == independent["P21_lower_low_to_high"] == upper["P21_low_to_high"] == jets["P21_low_to_high"], "C21")
    groups = lower["degree21_groups"]
    upper_groups = [
        {"coefficient": row["coefficient"], "endings": row["endings"], "gap_from_minimum": row["gap"]}
        for row in upper["degree21_groups"]
    ]
    jet_groups = [
        {"coefficient": row["coefficient"], "endings": row["endings"], "gap_from_minimum": row["gap"]}
        for row in jets["degree21_groups"]
    ]
    require(groups == first["degree21_groups"] == independent["degree21_groups"]
            == upper_groups == jet_groups and sum(len(g["endings"]) for g in groups) == 12
            and groups[0]["coefficient"] == C21 and len(groups[0]["endings"]) == 4
            and groups[1]["gap_from_minimum"] == GAP == lower["degree21_gap"], "C21 branch ranking")
    require(lower["critical_phase_Y11_coefficient"] == independent["critical_phase_Y11_coefficient"]
            == upper["phase_shift_Y11"] == jets["phase_shift"] == SHIFT, "C21 phase shift")
    lower_jets = lower["pure20_jets_at_Y10_through_degree22"]
    require(lower_jets == independent["pure20_jets_through_degree22"]
            and all(len(coefficients) == 23 for coefficients in lower_jets.values()),
            "Twenty-row lower jets through degree 22")
    shared_jets = {ending: coefficients[:22] for ending, coefficients in lower_jets.items()}
    require(shared_jets == upper["pure20_jets_at_Y10"] == jets["pure20_jets"],
            "Twenty-row equal-phase jets through degree 21")
    require(upper["native_pin"] == prior["native_pin"] == independent["model"]["commit"]
            and upper["composite_paths"] == addresses["composite_paths"] == prior["composite_paths"] == 2688,
            "Pinned native model")
    require(upper["attachments"] == addresses["attachments"]
            and set(addresses["attachments"]) == {ending for group in groups for ending in group["endings"]},
            "Twenty-row attachments")
    require(runs["degree21-phase-review-jets"] == jets
            and jets["phase_arithmetic"]["pair_sums"] == upper["fifth_pair_sums_count_i_j"]
            and jets["phase_arithmetic"]["stencil_moments"] == [0, 0, 0, 0, 0, 122880], "Phase-bank arithmetic")
    return {
        "C21": C21, "P21_low_to_high": p21, "Y10_low_to_high": prior["Y10_low_to_high"],
        "degree21_gap": GAP, "minimizing_endings": groups[0]["endings"], "critical_phase_Y11_coefficient": SHIFT,
        "native_pin": prior["native_pin"], "composite_paths": addresses["composite_paths"], "attachments": 12,
        "scope": "Both normalized losses over all finite words with shared row retention, as eta approaches zero from above.",
        "phase_miss": "O(eta^11)", "word_length": "O(eta^-1)", "loss_remainder": "O(eta^22)",
        "unresolved": ["fixed-retention global crossing", "finite attainment", "exact fixed-retention switches"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="fresh directory for replay receipts")
    parser.add_argument("--dependency-dir", type=Path, help="location of SymPy 1.14.0 and mpmath 1.3.0")
    parser.add_argument("--lower-python", type=Path, help="interpreter for R611 lower-review receipts (original 3.13.18)")
    parser.add_argument("--replay-predecessor", action="store_true", help="rerun both the R612 C20 packet and its C19 predecessor")
    args = parser.parse_args()
    require(__debug__, "Run with assertions enabled")
    index = read_json(HERE / "inputs.json")
    prior = index["predecessor"]
    require(prior["archive"]["sha256"] == C20_PIN, "R612 distribution identity")
    for name, expected in prior["members"].items():
        require(pin((FAMILY.parent / name).read_bytes()) == expected, name)
    predecessor_dir = FAMILY / "twentieth-order"
    inherited = read_json(predecessor_dir / "inputs.json")
    require(len(inherited["members"]) == prior["inherited_original_members"]
            and inherited["members"].keys().isdisjoint(index["members"]), "Original inventory")
    unpack = run_path(str(FAMILY / "twelfth-order/replay.py"))["unpack_archive"]
    verify_workers = run_path(str(predecessor_dir / "replay.py"))["verify_workers"]
    output = args.output.resolve()
    output.mkdir(parents=True)
    archive = output / "originals"
    for manifest, source in ((inherited, predecessor_dir), (index, HERE)):
        originals = source / "originals.zip"
        require(pin(originals.read_bytes()) == manifest["originals_archive"], str(originals))
        unpack(archive, manifest, originals)

    history = Path(index["historical_evidence_root"])
    verify_workers(archive, index, history)
    preserved = read_json(archive / index["phase_preservation_manifest"])["inventory"]
    for ref, item in preserved.items():
        source = archive / Path(ref).relative_to(history)
        copy = archive / index["phase_preservation_root"] / item["copy"]
        require(pin(source.read_bytes()) == pin(copy.read_bytes())
                == {k: item[k] for k in ("bytes", "sha256")}, ref)

    env = {"PATH": os.defpath, "LC_ALL": "C", "PYTHONHASHSEED": "0", "PYTHONNOUSERSITE": "1"}
    allow = [str(output), str(FAMILY)]
    if args.dependency_dir:
        env["PYTHONPATH"] = str(args.dependency_dir.resolve())
        allow.append(env["PYTHONPATH"])
    lower_python = str(args.lower_python.resolve()) if args.lower_python else sys.executable
    capture(output / "versions", [sys.executable, "-B", "-c",
            "import platform, sympy, mpmath; print(platform.python_version(), sympy.__version__, mpmath.__version__); "
            "assert (platform.python_version(), sympy.__version__, mpmath.__version__) == ('3.11.2','1.14.0','1.3.0')"],
            HERE, env, {})
    capture(output / "lower-versions", [lower_python, "-B", "-c",
            "import platform, sympy; print(platform.python_version(), sympy.__version__); "
            "assert sympy.__version__ == '1.14.0'"], HERE, env, {})
    for name in ("runs", "work"):
        (output / name).mkdir()
    old_receipt = archive / prior["replay_receipt"]
    original_summary = archive / prior["summary"]
    require((old_receipt / "stdout").read_bytes() == original_summary.read_bytes()
            and (old_receipt / "stderr").read_bytes() == b"" and (old_receipt / "exit").read_bytes() == b"0\n",
            "R612 original receipt")
    expected_sums = {name: item["sha256"] for name, item in prior["members"].items()}
    expected_sums[prior["archive"]["file"]] = C20_PIN
    source_sums = dict((name, digest) for digest, name in
                       (line.split(maxsplit=1) for line in (archive / prior["source_manifest"]).read_text().splitlines()))
    require(source_sums == expected_sums, "R612 SHA256SUMS")

    def replay_predecessor():
        prior_output = output / "predecessor"
        receipt = output / "predecessor-receipt"
        argv = [sys.executable, "-B", str(predecessor_dir / "replay.py"), str(prior_output), "--replay-predecessor"]
        if args.dependency_dir:
            argv.extend(["--dependency-dir", env["PYTHONPATH"]])
        capture(receipt, argv, FAMILY, env, prior["members"])
        same_streams(receipt, old_receipt)
        require((prior_output / "summary.json").read_bytes() == original_summary.read_bytes(), "Fresh C20 summary")

    with ThreadPoolExecutor(max_workers=6) as pool:
        predecessor_job = pool.submit(replay_predecessor) if args.replay_predecessor else None
        jobs = {label: pool.submit(replay_case, label, case, archive, output, history, env, lower_python, allow)
                for label, case in index["cases"].items()}
        results = {label: job.result() for label, job in jobs.items()}
        if predecessor_job:
            predecessor_job.result()
    summary = verify_mathematics({label: value for label, (value, _) in results.items()}, read_json(original_summary))
    summary.update({
        "predecessor": prior["archive"], "predecessor_replayed": args.replay_predecessor,
        "new_original_members": len(index["members"]), "inherited_original_members": len(inherited["members"]),
        "phase_preservation_files": len(preserved),
        "receipts": {label: {"comparison": comparison, "exit": index["cases"][label]["exit"]}
                     for label, (_, comparison) in results.items()},
    })
    write_json(output / "summary.json", summary)
    sys.stdout.buffer.write((output / "summary.json").read_bytes())


if __name__ == "__main__":
    main()
