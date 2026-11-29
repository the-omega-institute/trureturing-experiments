"""十九站上坐标置换等变的实路径配重及其两钟最坏角误差。"""
from pathlib import Path
from runpy import run_path

from flint import acb,arb,ctx,fmpq

directory = Path(__file__).parent


def fixed_error(d,r):
    """给定相位差绝对值与三角形闭环残角，允许全部端点换相。"""
    pi = arb.pi()
    choices = []
    for k in range(4):
        residue = r if k%2==0 else pi-r
        bound = (residue+(3-k)*d+k*(pi-d))/3
        if k<3:
            bound = max(bound,d)
        if k>0:
            bound = max(bound,pi-d)
        choices.append(bound/2)
    return min(choices)


def verify():
    ctx.prec = 256
    chiral = run_path(str(directory/"ch39-three-ray-chiral-boundary.py"))
    voronoi = run_path(str(directory/"ch39-voronoi-shell-threshold.py"))
    walking = run_path(str(directory/"ch39-voronoi-clock-path-length.py"))
    geo = chiral["geo"]
    arcs = walking["path_arcs"](geo,voronoi)
    pi = arb.pi()
    assert arcs[4][0]<0<arcs[4][1]
    assert -pi/3<arcs[14][0]<arcs[14][1]<pi/3<arcs[15][1]
    assert -pi/9<arcs[5][0]<arcs[5][1]<pi/9<arcs[6][1]
    # A coordinate reflection carries the first half of the square to the second.
    sites = geo["sites"]
    reflect = lambda i:sites.index((sites[i][1],sites[i][0],sites[i][2]))
    assert [reflect(i) for i in (0,7,2,8)]==[2,8,0,7]
    edges = {(i,j):d for i,j,d,_ in geo["edges"]}
    assert [edges[tuple(sorted(e))] for e in ((0,7),(7,2),(2,8),(8,0))]==[724,804,724,804]
    # Coverage of [0,pi] by k=0,2,3 at the fixed-law optimum, in units of pi.
    delta,r = fmpq(11,18),fmpq(1,3)
    assert delta-r/3==fmpq(1,2)
    assert 2+r-3*delta==fmpq(1,2) and 1-delta<fmpq(1,2)
    assert 1+(1-r)/3-delta==delta
    print("可依输入选等变规则的统一最险角、单一固定规则最险角（度）",45,55)

    for n in (1,19,35,11430,11431,11432,964890,27804036):
        phases = geo["phases"](acb.zeta_zero(n).imag)
        d = abs((phases[724]/phases[804]).arg())
        sharp = min(d,pi-d)/2
        r = arb(0) if d<pi/2 else pi
        assert fixed_error(d,r).overlaps(sharp) and sharp>arb(".0271")
        if n==11431:
            assert arb(".72742915")<sharp<arb(".72742917")
        print("实际零点、可依输入选等变规则的锐界、固定最坏最优规则的误差",n,
              sharp.str(13),fixed_error(d,pi/3).str(13))


if __name__=="__main__":
    verify()
