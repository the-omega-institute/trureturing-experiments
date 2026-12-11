"""Run the released actual-xi numerical experiment in its pinned Python environment."""
import argparse
from contextlib import ExitStack
import datetime
import fcntl
import hashlib
import importlib.metadata
import importlib.util
import json
import os
from pathlib import Path
import platform
import shlex
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PINS = {"torch": "2.8.0", "numpy": "2.0.2", "python-flint": "0.8.0"}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def external_path(value):
    path = Path(value).expanduser().resolve()
    if any((parent / ".git").exists() for parent in (path, *path.parents)):
        raise ValueError("runtime files must be external to repository trees")
    return path


def binary(root, profile, name, library):
    cfg = root / "Meta" / profile
    if not (cfg / "mise.toml").is_file():
        raise ValueError("required component profile is missing: " + str(cfg.relative_to(root)))
    args = ["mise", "--quiet", "-C", str(cfg)]
    tool = "http:" + name
    subprocess.run(args + ["install", tool], stdout=sys.stderr, check=True)
    location = Path(subprocess.check_output(args + ["where", tool], text=True).strip())
    candidate = location / library
    if not candidate.is_file():
        raise ValueError("installed component is missing: " + library)
    return candidate


def load_module(library):
    spec = importlib.util.spec_from_file_location(library.name.split(".",1)[0], library)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run(args):
    if not 1 <= args.first <= args.last <= 1_400_000 or not 1 <= args.chunk <= 1_400_000:
        raise ValueError("range/chunk outside [1, 1400000]")
    if not 128 <= args.precision <= 2048 or not 18 <= args.digits <= 100:
        raise ValueError("unsupported precision/digits")
    if sys.version_info[:2] != (3, 12) or any(importlib.metadata.version(k) != v for k,v in PINS.items()):
        raise ValueError("use the pinned Make command")
    root = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip()).resolve()
    state = external_path(args.state_dir)
    shared = external_path(os.environ.get("GPU5040_SHARED_ROOT", str(Path(os.environ.get("XDG_STATE_HOME", str(Path.home()/".local/state")))/"gpu5040")))
    locks = [state/".state.lock", shared/"gpu-verifier.lock"]
    with ExitStack() as active:
        for lock in locks:
            lock.parent.mkdir(parents=True, exist_ok=True)
            stream = active.enter_context(lock.open("a+b"))
            try: fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError: raise ValueError("another worker or verifier holds lock: "+str(lock)) from None
        started = datetime.datetime.now(datetime.timezone.utc).isoformat()
        runtime = state/("run-"+started.replace(":","-")+f"-{os.getpid()}.json")
        files = {"experiment": HERE/"_trureturing_xi_experiment.abi3.so",
                 "arb": binary(root,"xi-arb","trureturing-xi-arb","_trureturing_xi_arb.abi3.so"),
                 "grid": binary(root,"xi-quantization-grid","trureturing-xi-quantization-grid","trureturing-xi-quantization-grid"),
                 "publication": binary(root,"xi-publication","trureturing-xi-publication","_trureturing_xi_publication.abi3.so")}
        if args.mode == "mps":
            files["mps"] = binary(root,"xi-mps","trureturing-xi-mps","_trureturing_xi_mps.abi3.so")
        packages = {name:load_module(path) for name,path in files.items() if name != "grid"}
        env = {"python":platform.python_version(),"python_executable":sys.executable,"platform":platform.platform(),"machine":platform.machine(),
               "dependencies":PINS,"source_manifest":{name:sha(path) for name,path in files.items()} | {"launch.py":sha(Path(__file__))},
               "source_head":subprocess.check_output(["git","-C",root,"rev-parse","HEAD"],text=True).strip()}
        if sys.platform == "darwin":
            env["hardware"]={k:subprocess.check_output(["sysctl","-n",k],text=True).strip() for k in ("hw.model","machdep.cpu.brand_string","hw.memsize","hw.logicalcpu")}
            displays=json.loads(subprocess.check_output(["system_profiler","SPDisplaysDataType","-json"]))
            env["graphics"]=[{k:r.get(k) for k in ("sppci_model","sppci_cores","spdisplays_mtlgpufamilysupport")} for r in displays["SPDisplaysDataType"]]
        report = json.loads((HERE/"report-schema.json").read_bytes())
        report.update(started_at_utc=started, command=shlex.join(sys.argv), settings=vars(args), environment=env,
                      runtime_record=str(runtime),lock_paths=list(map(str,locks)),
                      mps={"executed":False,"reason":"no MPS run (CPU-only mode)" if args.mode=="cpu" else "MPS not yet executed"})
        rc=packages["experiment"].execute(report,vars(args),packages["arb"],packages.get("mps"),packages["publication"],files["grid"],root,runtime,Path(args.report))
        keys=("status","runtime_record","mathematical_status","coverage","exact_counts","classification_sha256","error","runtime_record_error")
        print(json.dumps({k:report.get(k) for k in keys},sort_keys=True))
        return rc


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode",choices=("mps","cpu"),default="mps")
    for name,default in (("first",1),("last",1_399_999),("chunk",65536),("precision",256),("digits",40)):
        parser.add_argument("--"+name,type=int,default=default)
    parser.add_argument("--state-dir",default="/tmp/qgh-xi-quantization-state")
    parser.add_argument("--report",default="/tmp/qgh-xi-quantization-state/report.md")
    try: sys.exit(run(parser.parse_args()))
    except (ValueError,OSError,subprocess.CalledProcessError) as error:
        print("XI_QUANTIZATION_FAILED "+str(error),file=sys.stderr)
        sys.exit(1)
