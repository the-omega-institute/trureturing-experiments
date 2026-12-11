#!/usr/bin/env python3
"""Run the historical selftest and experiment with their original exit semantics."""
from hashlib import sha256
import importlib.util
import json
import os
from pathlib import Path
import platform
import subprocess
import sys

HERE = Path(__file__).resolve().parent
BUNDLE = HERE/"author.pyz"


def legacy():
    sys.path.insert(0, str(BUNDLE)+"/reference/tools/scripts/agent")
    import xi_quantization
    return xi_quantization


def native():
    path = HERE/"_trureturing_xi_experiment.abi3.so"
    spec = importlib.util.spec_from_file_location("_trureturing_xi_experiment", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def installed(root, tool, binary):
    cmd = ["mise", "--quiet", "-C", str(root/"Meta"/tool)]
    identifier = "http:trureturing-"+tool
    subprocess.run([*cmd, "install", identifier], stdout=sys.stderr, check=True)
    directory = subprocess.check_output([*cmd, "where", identifier], text=True).strip()
    return Path(directory)/binary


def main():
    if Path(sys.argv[0]).name == "trureturing-xi-selftest":
        if len(sys.argv) != 4 or any(not Path(p).is_file() for p in sys.argv[1:]):
            return 2
        return subprocess.run([sys.executable, "-IB", BUNDLE]).returncode
    q = legacy()
    root = Path(subprocess.check_output(["git","rev-parse","--show-toplevel"], text=True).strip()).resolve()
    q.__file__ = str(root/"tools/scripts/agent/xi_quantization.py")
    paths = {"historical": BUNDLE}
    def component(tool, name):
        path=installed(root,tool,name)
        key=name.split(".")[0]
        spec=importlib.util.spec_from_file_location(key,path)
        item=importlib.util.module_from_spec(spec);spec.loader.exec_module(item)
        paths[tool]=path
        return item
    q.generate_inputs=component("xi-arb","_trureturing_xi_arb.abi3.so").certify
    # The previous operator enumerated exact rows using the author's scalar functions.
    # The selected Arb, Metal and publication releases still serve their native calls.
    def mps(intervals):
        return component("xi-mps","_trureturing_xi_mps.abi3.so").MpsCandidates(intervals)
    q.MpsCandidates=mps
    writer=component("xi-publication","_trureturing_xi_publication.abi3.so")
    q.publish_report=lambda dest, report:writer.publish(report,root,dest)
    def environment():
        import importlib.metadata
        return {"python":platform.python_version(),"platform":platform.platform(),"machine":platform.machine(),
                "dependencies":{k:importlib.metadata.version(k) for k in ("torch","numpy","python-flint")},
                "source_head":subprocess.check_output(["git","-C",root,"rev-parse","HEAD"],text=True).strip(),
                "source_manifest":{k:sha256(v.read_bytes()).hexdigest() for k,v in paths.items()}}
    q.system_evidence=environment
    result=q.main()
    return native().exit_status(result == 0, False)


if __name__=="__main__":
    sys.exit(main())
