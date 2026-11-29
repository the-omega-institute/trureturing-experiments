"""原十九站正路径混合重建十二条原钟边所需的最少步数。"""
from pathlib import Path
from runpy import run_path

from flint import acb,arb,ctx

directory = Path(__file__).parent


def extrema(values,maximum):
    select = max if maximum else min
    lo = select(x.lower() for x in values)
    hi = select(x.upper() for x in values)
    return lo.union(hi)


def path_arcs(geo,voronoi):
    native = {(i,j):(d,z) for i,j,d,z in geo["edges"]}
    graph = [[] for _ in geo["sites"]]
    for i,j,_ in voronoi["conductances"](17,geo["sites"]):
        phase = native[i,j][1].arg()
        graph[i].append((j,phase))
        graph[j].append((i,-phase))
    ranges = {0:(arb(0),arb(0))}
    result = {}
    for length in range(1,31):
        # Carrying a state retains all paths of smaller length.
        states = {i:([l],[u]) for i,(l,u) in ranges.items()}
        for i,(l,u) in ranges.items():
            for j,phase in graph[i]:
                lower,upper = states.setdefault(j,([],[]))
                lower.append(l+phase)
                upper.append(u+phase)
        ranges = {i:(extrema(l,False),extrema(u,True)) for i,(l,u) in states.items()}
        if length>=3:
            a,b = [(l-native[0,j][1].arg(),u-native[0,j][1].arg())
                   for j in (7,8) for l,u in (ranges[j],)]
            assert a[1]-a[0]<arb.pi() and b[1]-b[0]<arb.pi()
            result[length] = b[0]-a[1],b[1]-a[0]
    return result


def intervals(arc):
    pi = arb.pi()
    center,width = (arc[0]+arc[1])/2,(arc[1]-arc[0])/2
    assert 0<3*center<pi and 0<width<pi
    out = []
    for k in range(4):
        dist = 3*center if k%2==0 else pi-3*center
        lo = max(arb(0),pi-width) if k>0 else arb(0)
        hi = min(pi,width) if k<3 else pi
        edge = (3*width-dist-k*pi)/(3-2*k)
        if k<2:
            hi = min(hi,edge)
        else:
            lo = max(lo,edge)
        if lo<hi:
            out.append((lo,hi,k))
        else:
            assert lo>hi
    return out


def verify():
    ctx.prec = 256
    chiral = run_path(str(directory/"ch39-three-ray-chiral-boundary.py"))
    voronoi = run_path(str(directory/"ch39-voronoi-shell-threshold.py"))
    geo = chiral["geo"]
    arcs = path_arcs(geo,voronoi)
    # Three explicit overlapping intervals cover all D in [0,pi].
    cover = {k:(lo,hi) for lo,hi,k in intervals(arcs[30])}
    assert cover[0][0]==0 and cover[3][1].overlaps(arb.pi())
    assert cover[0][1]>arb("2.04260")>cover[2][0]
    assert cover[2][1]>arb("2.12731")>cover[3][0]
    failed = {k:(lo,hi) for lo,hi,k in intervals(arcs[29])}
    assert set(failed)=={0,2,3}
    assert max(failed[k][1] for k in (0,2))<arb("2.03953")
    assert failed[3][0]>arb("2.07028")

    cases = {1:14,19:30,35:4,11430:24,11431:25,11432:26,964890:22,27804036:19}
    for n,expected in cases.items():
        z = geo["phases"](acb.zeta_zero(n).imag)
        D = abs((z[724]/z[804]).arg())
        assert all(D<lo or D>hi for lo,hi,_ in intervals(arcs[expected-1]))
        assert any(lo<D<hi for lo,hi,_ in intervals(arcs[expected]))
        print("零点、两钟相位差绝对值、重建十二边所需最少步数",n,D.str(13),expected)
    print("所有两钟输入的最少共同预算",30)


if __name__=="__main__":
    verify()
