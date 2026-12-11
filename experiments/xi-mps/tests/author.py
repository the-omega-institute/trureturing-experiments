"""Compare actual tensors on Apple MPS, or replay the author's comparison inputs on CPU workers."""
from hashlib import sha256
import importlib.util
import json
import os
from pathlib import Path
import sys

library, source, paper = (Path(p).resolve() for p in sys.argv[1:4])
mode=sys.argv[4]
s=importlib.util.spec_from_file_location("_trureturing_xi_mps",library)
candidate=importlib.util.module_from_spec(s);s.loader.exec_module(candidate)
sys.path.insert(0,str(source))
import xi_quantization as original
assert sha256(paper.read_bytes()).hexdigest()=="cf8220d31dd7f878e0381b50527198868669ad9e485bdead5618597662817806"
report=json.loads(paper.read_text().split("```json\n")[1].split("\n```")[0])
intervals=report["rational_intervals_a_b_d"]
names=original.CLASSES
def match_cases():
    for method,data in report["gpu_comparisons"].items():
        new=candidate.Comparison();old=original.comparison_summary()
        rows=data["examples"]+data["sign_examples"]+[data["last_example"]]
        for item in rows:
            bins=item["exact_bins"];input=(item["candidate_bins"],names.index(item["candidate_entrywise"]),names.index(item["candidate_schur"]),item["candidate_b_sign"])
            args=(item["m"],bins,item["exact_entrywise"],item["exact_schur"],input)
            new.record(*args);original.compare_candidate(old,*args)
        assert new.summary()==old
    for bad in ((0,[0,0,0],"pd","pd",([0,0,0],2,2,0)),(1,[0,0,0],"pd","pd",([0,0,0],3,2,0))):
        try:candidate.Comparison().record(*bad)
        except ValueError:pass
        else:raise AssertionError(bad)
match_cases()
if mode=="cpu":
    print("Published candidate examples and original confusion counters matched")
    sys.exit(0)

os.environ["PYTORCH_ENABLE_MPS_FALLBACK"]="0"
driver=candidate.MpsCandidates(intervals)
try:candidate.MpsCandidates(intervals)
except ValueError as e:assert str(e)=="Torch imported before fallback was disabled"
else:raise AssertionError("expected early Torch import to be refused")

checks={key:candidate.Comparison() for key in ("naive","centered")}
for first in range(1,1_400_000,65536):
    last=min(1_399_999,first+65535);results=driver.chunk(first,last)
    for offset,m in enumerate(range(first,last+1)):
        bins=[original.certified_bin(intervals[k],m) for k in original.COORDINATES]
        direct,schur=original.entrywise_class(m,*bins[:2]),original.schur_class(m,bins[0],bins[2])
        for name,rows in results.items():
            checks[name].record(m,bins,direct,schur,tuple(v[offset] for v in rows))
for name,check in checks.items():assert check.summary()==report["gpu_comparisons"][name],name
for m in (200,1_400_000):
    rows=driver.chunk(m,m)
    for name,(bins,direct,schur,sign) in rows.items():
        actual=dict(bins=bins[0],entrywise=names[direct[0]],schur=names[schur[0]],b_sign=sign[0])
        assert actual==report["controls"][str(m)]["mps"][name]
meta=driver.summary()
for key in report["mps"]:
    if not key.startswith("synchronized_seconds"):assert meta[key]==report["mps"][key],key
assert len(meta["synchronized_seconds_per_chunk"])==len(meta["executed_chunks"]) and all(t>=0 for t in meta["synchronized_seconds_per_chunk"])
assert sys.platform=="darwin" and meta["device"]=="mps:0" and meta["cpu_fallback"]=="0"
print(json.dumps(dict(rows=1_399_999,device=meta["device"],chunks=meta["executed_chunks"],groups={k:v.summary()["entrywise_class_mismatches"] for k,v in checks.items()},controls=2)))
