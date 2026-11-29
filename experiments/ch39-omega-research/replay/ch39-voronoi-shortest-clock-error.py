"""三步平行输运重建十二条长钟边时，任意端点换相后的锐角误差。"""
from pathlib import Path
from runpy import run_path

from flint import acb,arb,ctx

directory = Path(__file__).parent


def minimax(delta,low,high):
    """闭式覆盖三个内站的圆周差分约束。"""
    pi = arb.pi()
    d = abs(delta)
    center,width = (low+high)/2,(high-low)/2
    assert 0<3*center<pi/2
    candidates = []
    for k in range(4):
        dist = 3*center if k%2==0 else pi-3*center
        slopes = [(dist+(3-k)*d+k*(pi-d))/3]
        if k<3:
            slopes.append(d)
        if k>0:
            slopes.append(pi-d)
        candidates.append(max(arb(0),max(slopes)-width)/2)
    result = min(candidates)
    assert 2*result+width<pi
    return result


def verify():
    ctx.prec = 256
    chiral = run_path(str(directory/"ch39-three-ray-chiral-boundary.py"))
    voronoi = run_path(str(directory/"ch39-voronoi-shell-threshold.py"))
    geo = chiral["geo"]
    sites = geo["sites"]
    native = {(i,j):(d,z) for i,j,d,z in geo["edges"]}
    graph = [{} for _ in sites]
    for i,j,_ in voronoi["conductances"](17,sites):
        _,z = native[i,j]
        graph[i][j] = z
        graph[j][i] = z.conjugate()

    by_outer = [{} for _ in range(6)]
    for (i,j),(d,z) in native.items():
        if d in (724,804):
            turns = [(p*q*graph[l][j]/z).arg()
                     for k,p in graph[i].items() for l,q in graph[k].items() if j in graph[l]]
            assert len(turns)==(2 if d==724 else 1)
            by_outer[i][d] = j,turns
    cycle = {(6,7),(7,8),(8,6)}
    endpoints = []
    for row in by_outer:
        i,two = row[724]
        j,one = row[804]
        sign = 1 if (i,j) in cycle else -1
        lower,upper = sorted(sign*(one[0]-x) for x in two)
        assert arb(".0632297")<lower<arb(".0632300")
        assert arb(".1078331")<upper<arb(".1078334")
        endpoints.append((lower,upper))
    # Equality of the copies follows from coordinate permutations: even
    # permutations preserve the Berry determinant and odd ones negate it.
    a,b = endpoints[0]
    assert all(a.overlaps(x) and b.overlaps(y) for x,y in endpoints)
    assert minimax(arb(0),a,b).overlaps(a/2)
    print("自由两钟的最小最坏角误差", (a/2).str(14))
    targets = ((1,".42510"),(11430,".80807"),(11431,".83221"),(11432,".84898"),
               (964890,".76858"),(27804036,".66385"))
    for n,floor in targets:
        phases = geo["phases"](acb.zeta_zero(n).imag)
        error = minimax((phases[724]/phases[804]).arg(),a,b)
        assert arb(floor)<error<arb(floor)+arb(".000011")
        print("实际零点编号与允许各站换相后的最小最坏弧度",n,error.str(14))


if __name__=="__main__":
    verify()
