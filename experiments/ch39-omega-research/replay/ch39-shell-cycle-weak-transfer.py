"""原壳坐标三循环的最小弱自旋扩张，用实际折叠磁谱读取刚度并前向迁移。"""
from pathlib import Path
from runpy import run_path

from flint import acb,acb_mat,arb,ctx

ROOT = Path(__file__).resolve().parent
SOURCE = 2345698
TARGETS = tuple(range(2346172,2346195,2))


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def shell_projection(graph):
    geo = graph["geo"]
    sites = geo["sites"]
    permutation = [sites.index((y,z,x)) for x,y,z in sites]
    assert all(permutation[permutation[permutation[i]]]==i for i in range(19))
    assert sum(i==j for i,j in enumerate(permutation))==1
    assert permutation[graph["soft"]["pole"]]==graph["soft"]["pole"]
    tuned = set(graph["soft"]["star"]["orbit"])
    assert {permutation[i] for i in tuned}==tuned
    distances = {(i,j):d for i,j,d,_ in geo["edges"]}
    for (i,j),d in distances.items():
        a,b = permutation[i],permutation[j]
        assert distances[min(a,b),max(a,b)]==d
        if d in (724,804):
            assert a<b
    identity = acb_mat([[int(i==j) for j in range(19)] for i in range(19)])
    cycle = acb_mat([[int(i==permutation[j]) for j in range(19)] for i in range(19)])
    return identity,(identity+cycle+cycle*cycle)/3


def read(graph,identity,fixed,number,charge):
    h = acb.zeta_zero(number).imag
    matrix = graph["laplacian"](charge,h)
    eig = matrix.eig(multiple=True)
    assert len(eig)==19 and all(v.imag.contains(0) for v in eig)
    levels = sorted([v.real for v in eig],key=lambda x:float(x.mid()))
    gap = min((b-a).lower() for a,b in zip(levels,levels[1:]))
    assert gap>0
    delta = arb(23)/25*arb(2)**-20/(h**2+graph["soft"]["point"]["study"]["offset"])
    folded = matrix*(matrix-(15-delta/3)*identity)
    weight = folded*folded

    def trace(m):
        t = sum(m[i,i] for i in range(19))
        assert t.imag.contains(0)
        return t.real

    a = trace(fixed*weight)
    b = trace(weight)-a
    assert a>0 and b>0
    return gap,b/(2*(a+2*b)),2*b/(a+3*b)


def verify():
    graph = load("three-ray-chiral-boundary")
    ctx.prec = 320
    identity,fixed = shell_projection(graph)
    for n in (SOURCE,2345712,2346136,2346144):
        gaps = [read(graph,identity,fixed,n,q)[0] for q in (1,2,3,4,6)]
        assert min(gaps)>arb(".00020")
    _,base_half,base_integer = read(graph,identity,fixed,SOURCE,1)
    ref = load("three-share-common-coupling")["source_coupling"]()
    forecasts = {}
    for n in TARGETS:
        gap,half,integer = read(graph,identity,fixed,n,1)
        forecasts[n] = ref*half/base_half,ref*integer/base_integer
        print("目标、谱隙下界、两种刚度及源标定的共同逆耦合",n,
              *[a.str(10) for a in (gap,half,integer,*forecasts[n])],flush=True)

    model = load("three-share-energy-interval")
    domain = load("three-share-global-energy")
    find = load("three-share-source-coupling-holdout")["roots_for_readout"]
    locate = load("three-share-forward-feasibility")["locate"]
    context = load("two-share-global-forward")["context"](TARGETS,20)
    *_,baseline,increments,loss = context
    assert (baseline+sum(increments[i] for i in model["LINES"]))/20+loss<1
    low,high = arb(10)**13,arb(10)**17
    physical = [[],[]]
    selected = [[],[]]
    available = []
    for number,references in forecasts.items():
        point,mz = model["setup"](number,batch_context=context)
        for i,reference in enumerate(references):
            roots = find(point,mz,reference,model["EXCLUDED"],domain["isolate"])
            if roots:
                physical[i].append(number)
            if any(low<energy<high for s,energy in roots):
                selected[i].append(number)
            print("目标、允许半整数或仅整数、全物理能标",number,i,[e.str(10) for s,e in roots],flush=True)
        witness,_ = locate(point,model["EXCLUDED"],low,high)
        if witness is not None:
            available.append(number)
    assert physical==[[2346180,2346194],[2346180,2346194]]
    assert selected==[[],[]] and available==[2346180]
    print("两种读数物理正例、高能命中及全部高能可行编号",physical,selected,available,flush=True)


if __name__=="__main__":
    verify()
