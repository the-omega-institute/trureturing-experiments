"""比较固定源值、首个高能校准窗中点及弱壳仿射式在已知可行编号上的能标。"""
from pathlib import Path
from runpy import run_path

from flint import arb

ROOT = Path(__file__).resolve().parent
POSITIVES = (2346180,2346208,2346210,2346228,2346252,2346254,2346266)


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def verify():
    lo,hi = load("weak-high-window")["coupling_interval"]()
    center = (lo+hi)/2
    original = load("three-share-common-coupling")["source_coupling"]()
    context = load("two-share-global-forward")["context"](POSITIVES,20)
    model = load("three-share-energy-interval")
    domain = load("three-share-global-energy")
    find = load("three-share-source-coupling-holdout")["roots_for_readout"]
    baseline,increments,loss = context[-3:]
    assert (baseline+sum(increments[i] for i in model["LINES"]))/20+loss<1
    low,high = arb(10)**13,arb(10)**17
    selected = [[],[]]
    for n in POSITIVES:
        point,mz = model["setup"](n,batch_context=context)
        for j,target in enumerate((center,original)):
            roots = find(point,mz,target,model["EXCLUDED"],domain["isolate"])
            print("编号、常量逆耦合、能标",n,target.str(11),[e.str(11) for s,e in roots],flush=True)
            if any(low<e<high for s,e in roots):
                selected[j].append(n)
    assert selected==[list(POSITIVES),[]]
    print("校准中点及原点常量的高能编号",selected,flush=True)


if __name__=="__main__":
    verify()
