"""在五个留出高能编号上排除任意非负扇区权重的普通谱迹换算。"""
from pathlib import Path
from runpy import run_path

from flint import arb,ctx

ROOT = Path(__file__).resolve().parent
CUTS = {2346284:"36.9",2346306:"37.5",2346310:"37.5",2346312:"37.5",2346314:"37.5"}


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def verify():
    model = load("three-share-energy-interval")
    domain = load("three-share-global-energy")
    graph = load("three-ray-chiral-boundary")
    weights = load("shell-weak-extra-states")["weights"]
    source = load("three-share-common-coupling")["source_coupling"]()
    ctx.prec = 320
    def row(n):
        w = weights(graph,n)
        return [sum(x for (k,j),x in w.items() if k==s) for s in range(3)]
    base = row(2345698)
    context = load("two-share-global-forward")["context"](tuple(CUTS),20)
    baseline,increments,loss = context[-3:]
    assert (baseline+sum(increments[i] for i in model["LINES"]))/20+loss<1
    low,high = arb(10)**13,arb(10)**17
    for n,value in CUTS.items():
        cut = arb(value)
        ratios = [source*v/b for b,v in zip(base,row(n),strict=True)]
        floor = min(v.lower() for v in ratios)
        assert cut<floor
        point,_ = model["setup"](n,batch_context=context)
        def outside(s):
            result = point(s,physical_only=True,common_readout=True)
            if result is model["EXCLUDED"]:
                return True
            return result is not None and (result[0]<low or result[0]>high or result[1]<cut)
        boxes = domain["cover"](((arb(1)/20,arb(1000)/7),),outside)
        print("编号、所有高能解的共同逆耦合上界、非负谱迹的下界、盒数",
              n,cut.str(6),floor.str(12),boxes,flush=True)


if __name__=="__main__":
    verify()
