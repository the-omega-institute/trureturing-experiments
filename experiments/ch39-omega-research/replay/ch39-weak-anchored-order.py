"""检验固定源端且保持弱刚度次序的换算能否兼容三个高能交汇。"""
from pathlib import Path
from runpy import run_path

from flint import arb,ctx

ROOT = Path(__file__).resolve().parent
TARGETS = (2346180,2346208,2346210)


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def verify():
    forward = load("weak-extra-forward")
    extra = load("shell-weak-extra-states")
    shell = load("shell-cycle-weak-transfer")
    graph = load("three-ray-chiral-boundary")
    source = load("three-share-common-coupling")["source_coupling"]()
    ctx.prec = 320
    identity,projector = shell["shell_projection"](graph)
    def reads(n):
        return forward["readings"](graph,n,shell,extra,identity,projector)
    base = reads(shell["SOURCE"])
    curves = {n:reads(n) for n in TARGETS}
    model = load("three-share-energy-interval")
    domain = load("three-share-global-energy")
    find = load("three-share-source-coupling-holdout")["roots_for_readout"]
    context = load("two-share-global-forward")["context"](TARGETS,20)
    baseline,increments,loss = context[-3:]
    assert (baseline+sum(increments[i] for i in model["LINES"]))/20+loss<1
    low,high = arb(10)**13,arb(10)**17
    cutoff = arb("37.4")
    assert cutoff<source
    for n in TARGETS:
        point,mz = model["setup"](n,batch_context=context)
        def excluded(s):
            v = point(s,physical_only=True,common_readout=True)
            return v is model["EXCLUDED"] or (v is not None and (v[0]<low or v[0]>high or v[1]<cutoff))
        boxes = domain["cover"](((arb(1)/20,arb(1000)/7),),excluded)
        assert curves[n][0]<base[0]
        if n!=TARGETS[0]:
            assert all(a>b for a,b in zip(curves[n][1:],base[1:],strict=True))
        mean = source*(1+curves[n][0]/base[0])/2
        roots = find(point,mz,mean,model["EXCLUDED"],domain["isolate"])
        assert len(roots)==1 and low<roots[0][1]<high
        print("重谱、排除高能共同逆耦合≥37.4的盒数、等权源端换算、全域唯一交汇能标",
              n,boxes,mean.str(12),roots[0][1].str(10),flush=True)


if __name__=="__main__":
    verify()
