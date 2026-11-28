"""七个高能编号对源锚定严格递增的多项式换算留下的连续能标歧义。"""
from pathlib import Path
from runpy import run_path

from flint import arb,ctx

ROOT = Path(__file__).resolve().parent


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def verify():
    targets = load("weak-constant-controls")["POSITIVES"]
    lo,hi = load("weak-high-window")["coupling_interval"]()
    center = (lo+hi)/2
    source = load("three-share-common-coupling")["source_coupling"]()
    extra = load("shell-weak-extra-states")
    forward = load("weak-extra-forward")
    shell = load("shell-cycle-weak-transfer")
    graph = load("three-ray-chiral-boundary")
    ctx.prec = 320
    identity,projector = shell["shell_projection"](graph)
    def read(n):
        return forward["readings"](graph,n,shell,extra,identity,projector)[0]
    source_w = read(shell["SOURCE"])
    ratios = {n:read(n)/source_w for n in targets}
    model = load("three-share-energy-interval")
    domain = load("three-share-global-energy")
    find = load("three-share-source-coupling-holdout")["roots_for_readout"]
    context = load("two-share-global-forward")["context"](targets,20)
    baseline,increments,loss = context[-3:]
    assert (baseline+sum(increments[i] for i in model["LINES"]))/20+loss<1
    low,high = arb(10)**13,arb(10)**17
    assert 0<ratios[2346180]<1 and center+(source-center)*ratios[2346180]**22>hi
    for n,r in ratios.items():
        point,mz = model["setup"](n,batch_context=context)
        affine = source*(1+r)/2
        power = center+(source-center)*r**23
        roots = []
        for c in (affine,power):
            result = find(point,mz,c,model["EXCLUDED"],domain["isolate"])
            assert len(result)==1 and low<result[0][1]<high
            roots.append(result[0])
        (s1,e1),(s2,e2) = roots
        left,right = min(s1.lower(),s2.lower()),max(s1.upper(),s2.upper())
        def regular(s):
            values = point(s,derivatives=True)
            if values is None:
                return False
            _,shares,floor,_,dl = values
            dc = point(s,derivatives=True,common_readout=True)[3]
            return all(0<x<1 for x in shares) and floor>0 and dl<0 and dc>0
        boxes = domain["cover"](((left,right),),regular)
        if n==2346228:
            assert arb("7.04")<e1/e2<arb("7.05") and arb("2.65")**2<e1/e2
        print("编号、一次与二十三次能标、端点能标比、连续性证书盒数",
              n,e1.str(11),e2.str(11),(e1/e2).str(11),boxes,flush=True)


if __name__=="__main__":
    verify()
