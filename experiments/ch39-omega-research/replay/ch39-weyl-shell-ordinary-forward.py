"""全外尔最小轨道模型的两个普通迹在二十四枚新重谱上的迁移。"""
from pathlib import Path
from runpy import run_path

from flint import arb,ctx

ROOT = Path(__file__).resolve().parent
TARGETS = tuple(range(2346268,2346315,2))


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def readings(graph,weights,n):
    w = weights(graph,n)
    a,b,c = [sum(x for (s,j),x in w.items() if s==k) for k in range(3)]
    return 6*a+(3*b+c)/2,6*a+(b+3*c)/2


def classify(forecasts,model,domain):
    find = load("three-share-source-coupling-holdout")["roots_for_readout"]
    locate = load("three-share-forward-feasibility")["locate"]
    context = load("two-share-global-forward")["context"](tuple(forecasts),20)
    baseline,increments,loss = context[-3:]
    assert (baseline+sum(increments[i] for i in model["LINES"]))/20+loss<1
    first = next(iter(forecasts.values()))
    physical = [[] for _ in first]
    selected = [[] for _ in first]
    available = []
    low,high = arb(10)**13,arb(10)**17
    for n,refs in forecasts.items():
        point,mz = model["setup"](n,batch_context=context)
        for j,ref in enumerate(refs):
            roots = find(point,mz,ref,model["EXCLUDED"],domain["isolate"])
            if roots:
                physical[j].append(n)
            if any(low<e<high for s,e in roots):
                selected[j].append(n)
            print(n,j+1,ref.str(10),[e.str(10) for s,e in roots],flush=True)
        witness,_ = locate(point,model["EXCLUDED"],low,high)
        if witness is not None:
            available.append(n)
    return physical,selected,available


def verify():
    model = load("three-share-energy-interval")
    domain = load("three-share-global-energy")
    source = load("three-share-common-coupling")["source_coupling"]()
    cmin,cmax = load("weak-high-window")["coupling_interval"]()
    center = (cmin+cmax)/2
    graph = load("three-ray-chiral-boundary")
    weights = load("shell-weak-extra-states")["weights"]
    ctx.prec = 320
    base = readings(graph,weights,2345698)
    forecasts = {}
    for n in TARGETS:
        u,v = readings(graph,weights,n)
        forecasts[n] = (source*u/base[0],source*v/base[1],source,center)
    physical,selected,available = classify(forecasts,model,domain)
    controls = [2346310,2346312,2346314]
    assert physical==[[2346312],[2346312],controls,controls]
    assert selected==[[],[],[],controls] and available==[2346284,2346306,*controls]
    print("两种外尔分配与两个常量的全物理解、高能命中、全部高能可行",physical,selected,available,flush=True)


if __name__=="__main__":
    verify()
