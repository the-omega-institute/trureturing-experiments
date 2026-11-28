"""四种最小弱表示分配在接续十二枚重谱上的冻结迁移。"""
from pathlib import Path
from runpy import run_path

from flint import arb,ctx

ROOT = Path(__file__).resolve().parent
TARGETS = tuple(range(2346196,2346219,2))
# 每条修改记为 (扇区, 本扇区升序排名, 附加维数, 二倍附加曲率迹)。
RULES = ((2,((0,7,2,4),)), (2,((1,6,2,9),)),
         (3,((1,6,2,16),(1,5,1,0))), (3,((1,6,2,16),(2,5,1,0))))


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def readings(graph,number,shell,extra,identity,projector):
    w = extra["weights"](graph,number)
    _,half,integer = shell["read"](graph,identity,projector,number,1)
    a = sum(x for (k,j),x in w.items() if k==0)
    b = sum(w.values())-a
    curves = []
    for dim,changes in RULES:
        u = b*(arb(1)/2 if dim==2 else 2)
        d = a+dim*b
        assert (u/d).overlaps(half if dim==2 else integer)
        for k,j,added,twice_trace in changes:
            u += twice_trace*w[k,j]/2
            d += added*w[k,j]
        curves.append(u/d)
    return curves


def verify():
    extra = load("shell-weak-extra-states")
    shell = load("shell-cycle-weak-transfer")
    graph = load("three-ray-chiral-boundary")
    ref = load("three-share-common-coupling")["source_coupling"]()
    ctx.prec = 320
    identity,projector = shell["shell_projection"](graph)
    def read(n):
        return readings(graph,n,shell,extra,identity,projector)
    source = read(shell["SOURCE"])
    forecasts = {n:[ref*t/s for s,t in zip(source,read(n),strict=True)] for n in TARGETS}

    model = load("three-share-energy-interval")
    domain = load("three-share-global-energy")
    find = load("three-share-source-coupling-holdout")["roots_for_readout"]
    locate = load("three-share-forward-feasibility")["locate"]
    context = load("two-share-global-forward")["context"](TARGETS,20)
    baseline,increments,loss = context[-3:]
    assert (baseline+sum(increments[i] for i in model["LINES"]))/20+loss<1
    physical = [[] for rule in RULES]
    selected = [[] for rule in RULES]
    available = []
    low,high = arb(10)**13,arb(10)**17
    for n,refs in forecasts.items():
        point,mz = model["setup"](n,batch_context=context)
        for j,target in enumerate(refs):
            roots = find(point,mz,target,model["EXCLUDED"],domain["isolate"])
            if roots:
                physical[j].append(n)
            if any(low<e<high for s,e in roots):
                selected[j].append(n)
            print(n,j+1,target.str(10),[e.str(10) for s,e in roots],flush=True)
        witness,_ = locate(point,model["EXCLUDED"],low,high)
        if witness is not None:
            available.append(n)
    assert physical==[[],*[ [2346196,2346208,2346210] for _ in range(3) ]]
    assert selected==[[],[],[],[]] and available==[2346208,2346210]
    print("四方案全物理解编号、高能命中、全标尺高能可能编号",physical,selected,available,flush=True)


if __name__=="__main__":
    verify()
