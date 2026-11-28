"""让每个高度各自重标质量，检验源与目的三臂 Gram 矩阵的广义本征值。"""
from collections import Counter
from itertools import combinations
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

arms = run_path(str(Path(__file__).with_name("ch39-three-arm-quark-coherence.py")))
geo = arms["geo"]
SOURCE = 2346312
WINDOWS = (
    ((".00000601",".00306",".8573"),(".00000629",".00316",".8659")),
    ((".0000133",".000265",".01392"),(".0000137",".000271",".01410")),
)


def clocks_at(n):
    return geo["phases"](acb.zeta_zero(n).imag)


def minor(matrix):
    return matrix[0,0].real*matrix[2,2].real-abs(matrix[0,2])**2


def unicyclic_terms():
    # 删去两条试探臂后，从十边中再删一边，生成全部九阶关联子式。
    edges = [edge for edge,_ in arms["EDGES"] if edge not in ((1,6),(4,6))]
    counts = Counter()
    for subset in combinations(edges,9):
        adjacency = {i:set() for i in range(9)}
        for i,j in subset:
            adjacency[i].add(j)
            adjacency[j].add(i)
        if any(not neighbours for neighbours in adjacency.values()):
            counts["zero"]+=1
            continue
        while (leaf := next((i for i,nbr in adjacency.items() if len(nbr)==1), None)) is not None:
            end = adjacency.pop(leaf).pop()
            adjacency[end].remove(leaf)
        first = min(adjacency)
        cycle = [first,min(adjacency[first])]
        while cycle[-1]!=first:
            nxt, = adjacency[cycle[-1]]-{cycle[-2]}
            cycle.append(nxt)
        assert len(cycle)==len(adjacency)+1
        a,b,w = arms["core"]["shell"]["walk_product"](cycle)
        sign = -1 if b<0 else 1
        assert w[724]==-w[804]
        counts[a,abs(b),abs(w[724]) if not b else sign*w[724]]+=1
    assert counts=={"zero":2,(1,0,2):4,(3952,765,-1):2,(3952,765,1):2}


def formulas(x,sine_squared):
    cosines = [v/arb(259).sqrt() for v in (arb(16),-arb(13)/2,-arb(19)/2)]
    denominator = 512*prod(1-v*x for v in cosines)
    real = 3952/arb(3952**2+3*765**2).sqrt()
    return 4*sine_squared/denominator, (8*(1-real*x)+16*sine_squared)/denominator


def verify():
    ctx.prec=256
    unicyclic_terms()
    home=arms["gram"](clocks_at(SOURCE))
    inv=arms["cholesky"](home).inv()
    floors=[]
    for lows,highs in WINDOWS:
        lo,hi=list(map(arb,lows)),list(map(arb,highs))
        floors.append(lo[0]/hi[-1]*(prod(lo)/prod(hi)).root(3))
    for n in (10993,11462,2346340):
        clocks=clocks_at(n)
        g=arms["gram"](clocks)
        relative=clocks[724]*clocks[804].conjugate()
        det,m = formulas(relative.real,relative.imag**2)
        assert det.overlaps(g.det().real) and m.overlaps(minor(g))
        h = inv*g*arms["adjoint"](inv)
        vals = sorted([v.real for v in h.eig()],key=lambda z:float(z.mid()))
        assert 0<vals[0]<vals[1]<vals[2]
        smallest = vals[0]/(g.det().real/home.det().real).root(3)
        print("实际编号、相对最小归一伸缩、两质量窗所需倍率",
              n,smallest.str(13),[(f/smallest).str(11) for f in floors])
        if n==10993:
            assert smallest<arb("6.51755e-7") and all(f>10*smallest for f in floors)
        if n==11462:
            assert floors[1]>7*smallest
    # 各自的正、负盲线角半宽。Ritz 二阶子式下界给统一的最小伸缩上界。
    for floor,widths in zip(floors,(("0.000020","0.000125"),("0.00082","0.0050"))):
        for sign,width in zip((1,-1),map(arb,widths)):
            x=sign*width.cos().union(arb(1))
            sq=arb(0).union(width.sin()**2)
            d,m=formulas(x,sq)
            upper=(d.upper()/home.det().real).root(3)**2*minor(home)/m
            assert m>0 and upper<floor
        density=sum(map(arb,widths))/arb.pi()
        print("质量窗归一最小伸缩下限、被排除相位所占比例下界",floor.str(12),density.str(12))


if __name__=="__main__":
    verify()
