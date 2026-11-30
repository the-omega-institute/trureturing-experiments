"""所有偶荷弧作用相同的四种双钟提升的高能判定与最短闭路读数。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

decade = run_path(str(Path(__file__).with_name("ch39-charged-unification-decade.py")))
charged, branches = decade["charged"], decade["branches"]
q = charged["q"]


def triangle(edges, phases, vertices):
    product = acb(1)
    for i,j in zip(vertices, vertices[1:]+vertices[:1]):
        d, u = edges[min(i,j), max(i,j)]
        v = u*phases.get(d,1)
        product *= v if i < j else v.conjugate()
    return product.real


def verify():
    model, _, _ = decade["equal"]["shell"]()
    edges = {(i,j):(d,u) for i,j,d,u in model["edges"]}
    actual = model["phases"](acb.zeta_zero(36).imag)
    ref = charged["spectra"](model,35)
    centers = {(1,1):("-.4309725","28.6365238"), (-1,-1):("-.439560216","28.73007313")}
    scales = {}
    for s in (1,-1):
        for t in (1,-1):
            phases = {724:s*actual[724],804:t*actual[804]}
            target = charged["phase_spectra"](model, phases)
            tables = [r+12*v for r,v in zip(ref,target)]
            center = centers.get((s,t))
            known = branches["root_box"](tables,*center,117) if center else None
            _, contained = decade["classify"](tables,known)
            assert bool(contained) == (s*t == 1)
            first = triangle(edges,phases,(0,2,7))
            second = triangle(edges,phases,(0,6,7))
            assert s*t*first > q(".9994") and s*second > q(".9993")
            if known:
                w,ell = known
                scales[s,t] = 1000*ell.exp()
                assert q("-.45") < w < q("-.40") and q("1e15") < scales[s,t] < q("1e16")
            print(s,t,"三角读数",first.str(9),second.str(9),"高能根数",int(bool(known)),flush=True)
    gap = scales[-1,-1]-scales[1,1]
    assert q("2.67e14") < gap < q("2.70e14")
    print("两正例的能标差 GeV", gap.str(8))


if __name__ == "__main__":
    verify()
