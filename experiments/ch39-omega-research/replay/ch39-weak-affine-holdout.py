"""二十四枚留出重谱检验 33 维弱表示的源锚定仿射式及保序条件。"""
from pathlib import Path
from runpy import run_path

from flint import arb,ctx

ROOT = Path(__file__).resolve().parent
TARGETS = tuple(range(2346220,2346267,2))


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def verify():
    extra = load("shell-weak-extra-states")
    forward = load("weak-extra-forward")
    shell = load("shell-cycle-weak-transfer")
    graph = load("three-ray-chiral-boundary")
    source = load("three-share-common-coupling")["source_coupling"]()
    ctx.prec = 320
    identity,projector = shell["shell_projection"](graph)
    def reading(n):
        return forward["readings"](graph,n,shell,extra,identity,projector)[0]

    base = reading(shell["SOURCE"])
    ratios = {n:reading(n)/base for n in TARGETS}
    model = load("three-share-energy-interval")
    domain = load("three-share-global-energy")
    find = load("three-share-source-coupling-holdout")["roots_for_readout"]
    locate = load("three-share-forward-feasibility")["locate"]
    context = load("two-share-global-forward")["context"](TARGETS,20)
    baseline,increments,loss = context[-3:]
    assert (baseline+sum(increments[i] for i in model["LINES"]))/20+loss<1
    low,high = arb(10)**13,arb(10)**17
    available,selected,physical,obstructions = [],[],[],[]
    for n,ratio in ratios.items():
        assert not ratio.contains(1)
        mean = source*(1+ratio)/2
        point,mz = model["setup"](n,batch_context=context)
        roots = find(point,mz,mean,model["EXCLUDED"],domain["isolate"])
        if roots:
            physical.append(n)
        if any(low<e<high for s,e in roots):
            selected.append(n)
        witness,_ = locate(point,model["EXCLUDED"],low,high)
        if witness is not None:
            available.append(n)
            if ratio>1:
                def above_source(s,*,physical_only):
                    result = point(s,physical_only=physical_only)
                    if result is None or result is model["EXCLUDED"]:
                        return result
                    if result[0]<low or result[0]>high:
                        return model["EXCLUDED"]
                    c = point(s,common_readout=True)[1]
                    if c<source:
                        return model["EXCLUDED"]
                    return result if c>source else None
                match,_ = locate(above_source,model["EXCLUDED"],low,high)
                if match is None:
                    obstructions.append(n)
        print("编号、刚度比、冻结共同逆耦合、全域物理能标、高能可行性",
              n,ratio.str(11),mean.str(12),[e.str(10) for s,e in roots],witness is not None,flush=True)
    assert physical==selected==available==[2346228,2346252,2346254,2346266] and obstructions==[]
    print("二十四枚全部物理交点编号、高能命中、高能可行、保序反例",physical,selected,available,obstructions,flush=True)


if __name__=="__main__":
    verify()
