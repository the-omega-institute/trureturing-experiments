"""两个高能窗口排除第四种最小弱分配的每个保序换算。"""
from pathlib import Path
from runpy import run_path

from flint import arb,ctx

ROOT = Path(__file__).resolve().parent
TARGETS = (2346266,2346306)


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def verify():
    shell = load("shell-cycle-weak-transfer")
    extra = load("shell-weak-extra-states")
    forward = load("weak-extra-forward")
    graph = load("three-ray-chiral-boundary")
    source = load("three-share-common-coupling")["source_coupling"]()
    model = load("three-share-energy-interval")
    domain = load("three-share-global-energy")
    context = load("two-share-global-forward")["context"](TARGETS,20)
    baseline,increments,loss = context[-3:]
    assert (baseline+sum(increments[i] for i in model["LINES"]))/20+loss<1
    ctx.prec = 320
    identity,projector = shell["shell_projection"](graph)
    def reading(n):
        return forward["readings"](graph,n,shell,extra,identity,projector)[0]
    base = reading(shell["SOURCE"])
    low,high = arb(10)**13,arb(10)**17
    lower,upper = arb("36.50"),arb("35.95")
    x,y = [reading(n)/base for n in TARGETS]
    assert 0<x<y<1
    for n in TARGETS:
        point,_ = model["setup"](n,batch_context=context)
        def outside(s):
            result = point(s,physical_only=True,common_readout=True)
            if result is model["EXCLUDED"]:
                return True
            if result is None:
                return False
            e,c = result
            return e<low or e>high or (c>lower if n==TARGETS[0] else c<upper)
        boxes = domain["cover"](((arb(1)/20,arb(1000)/7),),outside)
        print("高能共同逆耦合方向界的覆盖盒数",n,boxes,flush=True)
    descent = (upper-lower)/(y-x)
    ascent = (source-upper)/(1-y)
    curvature = 2*(ascent-descent)/(1-x)
    print("两个源归一刚度比、下降与回升斜率及二阶导数界",
          *[v.str(12) for v in (x,y,descent,ascent,curvature)],flush=True)
    assert descent<-14 and ascent>173 and curvature>7800


if __name__=="__main__":
    verify()
