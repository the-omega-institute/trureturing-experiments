"""Read the historical roles with the current component protocols."""
from hashlib import sha256
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

dist=Path(sys.argv[1]).resolve()
paper=Path(sys.argv[2]).resolve()
record=json.loads(paper.read_text().split("```json\n")[1].split("\n```")[0])
def load(name):
    p=dist/("_trureturing_xi_"+name+".abi3.so")
    spec=importlib.util.spec_from_file_location(p.name.split(".")[0],p)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module
arb=load("arb");metal=load("mps");writer=load("publication");operator=load("experiment")
bounds,verification=arb.certify(256,40)
assert json.loads(json.dumps([bounds,verification]))==[record["rational_intervals_a_b_d"],record["input_certification"]]
grid=dist/"trureturing-xi-quantization-grid"
args=[grid,"--first","180","--last","220"]
rows=subprocess.check_output(args,input=json.dumps(bounds).encode())
result=json.loads(subprocess.check_output([*args,"--evidence"],input=json.dumps(dict(intervals=bounds,coarse=verification["coarse_intervals"])).encode()))
assert result["classification_sha256"]==sha256(rows).hexdigest()=="ce29782be8ca69645110b2ebbae49dc3b02983d935ed9c4ddf1cb86e79c8cb40"
assert result["controls"]["200"]["entrywise"]["determinant"]=="-1/40000"
candidate=metal.Comparison()
candidate.record(200,[200,199,-200],"indefinite","singular",([200,200,-200],1,1,0))
assert candidate.summary()["entrywise_class_mismatches"]==1 and candidate.summary()["sign_examples"][0]["m"]==200
with TemporaryDirectory() as working:
    tmp=Path(working);root=tmp/"math";root.mkdir();destination=tmp/"old.md";runtime=tmp/"run.json"
    writer.finish(record,runtime,root,destination)
    assert destination.read_bytes()==paper.read_bytes() and json.loads(runtime.read_bytes())["status"]=="complete"
    test=subprocess.run([dist/"trureturing-xi-selftest",grid,dist/"_trureturing_xi_mps.abi3.so",dist/"_trureturing_xi_publication.abi3.so"],capture_output=True)
    assert test.returncode==0 and b'Ran 11 tests' in test.stderr and b'OK' in test.stderr
    assert operator.exit_status(True,False)==0 and operator.exit_status(False,False)==operator.exit_status(True,True)==1
print("Historical roles reproduced the issued grid, Arb receipt, writer, comparison and eleven author tests",flush=True)
