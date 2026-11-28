"""按循环扇区及其能级次序固定表示，认证首次进入高能窗所需的最少额外态。"""
from fractions import Fraction
from functools import cache
from pathlib import Path
from runpy import run_path

from flint import acb,acb_mat,arb,ctx

ROOT = Path(__file__).resolve().parent


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def sector_matrices(graph,number):
    sites = graph["geo"]["sites"]
    rotation = [sites.index((y,z,x)) for x,y,z in sites]
    cycles = []
    for i,j in enumerate(rotation):
        k = rotation[j]
        if i==min(i,j,k):
            cycles.append([i] if i==j else [i,j,k])
    h = acb.zeta_zero(number).imag
    matrix = graph["laplacian"](1,h)
    omega = acb(-arb(1)/2,arb(3).sqrt()/2)
    out = {}
    for sector in range(3):
        orbits = [c for c in cycles if sector==0 or len(c)==3]
        block = acb_mat([[sum(matrix[row[0],j]*omega**((-sector*k)%3) for k,j in enumerate(col))
                          for col in orbits] for row in orbits])
        out[sector] = block
    return h,out


def sector_spectrum(graph,number):
    h,blocks = sector_matrices(graph,number)
    out = {}
    for sector,block in blocks.items():
        eig = block.eig(multiple=True)
        assert all(e.imag.contains(0) for e in eig)
        levels = sorted((e.real for e in eig),key=lambda x:float(x.mid()))
        assert all(a<b for a,b in zip(levels,levels[1:]))
        for rank,e in enumerate(levels,1):
            out[sector,rank] = e
    assert len(out)==19
    return h,out


def weights(graph,number):
    h,levels = sector_spectrum(graph,number)
    center = 15-arb(23)/75*arb(2)**-20/(h*h+graph["soft"]["point"]["study"]["offset"])
    return {key:(e*(e-center))**2 for key,e in levels.items()}


@cache
def possible_traces(total,integer_only,sector):
    # d 维不可约块的磁量数是 -(d-1)/2,...,(d-1)/2。
    # 三阶元素的特征标由二倍磁量数模 3 给出。
    traces = set()
    def partitions(rest,start,visible,trace):
        if rest==0:
            if visible:
                traces.add(trace)
            return
        for d in range(start,rest+1):
            if integer_only and d%2==0:
                continue
            supports = any(m%3==sector for m in range(1-d,d,2))
            partitions(rest-d,d,visible or supports,trace+Fraction(d*(d*d-1),12))
    partitions(total,1,False,Fraction())
    return sorted(traces)


def changes(labels,options,budget,start=0):
    if budget==0:
        yield ()
        return
    for i in range(start,len(labels)):
        label = labels[i]
        for cost in range(1,budget+1):
            for gain in options[label,cost]:
                for rest in changes(labels,options,budget-cost,i+1):
                    yield ((label,cost,gain),*rest)


def verify():
    window = load("weak-high-window")
    lower,upper = window["coupling_interval"]()
    source = load("three-share-common-coupling")["source_coupling"]()
    shell = load("shell-cycle-weak-transfer")
    graph = load("three-ray-chiral-boundary")
    ctx.prec = 320
    identity,projector = shell["shell_projection"](graph)
    nums = (shell["SOURCE"],window["TARGET"])
    pair = [weights(graph,n) for n in nums]
    old = [shell["read"](graph,identity,projector,n,1)[1:] for n in nums]
    for variant,(dim,trace) in enumerate(((2,arb(1)/2),(3,arb(2)))):
        def moments(w):
            a = sum(x for (sector,rank),x in w.items() if sector==0)
            b = sum(w.values())-a
            return trace*b,a+dim*b
        sums = [moments(w) for w in pair]
        for (u,d),ref in zip(sums,old,strict=True):
            assert (u/d).overlaps(ref[variant])
        base = source*(sums[1][0]/sums[1][1])/(sums[0][0]/sums[0][1])
        assert base>upper
        labels = list(pair[0])
        options = {}
        max_cost = 3 if dim==3 else 2
        report = []
        for label in labels:
            sector = label[0]
            size = dim if sector else 1
            for cost in range(1,max_cost+1):
                traces = possible_traces(size+cost,dim==3,sector)
                options[label,cost] = [arb(str(t))-(trace if sector else 0) for t in traces]
        for budget in range(1,max_cost+1):
            hits = []
            count = 0
            for edit in changes(labels,options,budget):
                values = []
                for weights_at_n,(u,d) in zip(pair,sums,strict=True):
                    curvature = sum(gain*weights_at_n[label] for label,cost,gain in edit)
                    extra = sum(cost*weights_at_n[label] for label,cost,gain in edit)
                    values.append((u+curvature)/(d+extra))
                predicted = source*values[1]/values[0]
                count += 1
                if lower<predicted<upper:
                    hits.append((edit,predicted))
                else:
                    assert predicted<lower or predicted>upper
            print("最小非平凡块维数、附加维数、按各线维数与曲率区分的分配数、命中数、首三个命中",
                  dim,budget,count,len(hits),
                  [(edit,c.str(12)) for edit,c in hits[:3]],flush=True)
            report.append((count,len(hits)))
            if hits:
                triples = [[(label,cost,2*gain) for label,cost,gain in edit] for edit,_ in hits]
                expected = ([ [((0,7),2,4)], [((1,6),2,9)] ] if dim==2 else
                            [ [((1,5),1,0),((1,6),2,16)], [((1,6),2,16),((2,5),1,0)] ])
                assert triples==expected
                break
        assert report==([(31,0),(522,2)] if dim==2 else [(19,0),(209,0),(1703,2)])
        assert old[0][variant]<old[1][variant] and upper<source


if __name__=="__main__":
    verify()
