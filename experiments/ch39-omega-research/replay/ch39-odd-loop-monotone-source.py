"""单个实 Wilson 读数的单调源强修正，在十一个实际交点上的最短闭路。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb

here = Path(__file__).parent
lift = run_path(str(here/"ch39-even-charge-lifts.py"))
returns = run_path(str(here/"ch39-negative-clock-return-sources.py"))
heights = (1342,36,1138,1649,2183,236,4725,3539,5457,6447,7975)


def verify():
    model = lift["decade"]["equal"]["shell"]()[0]
    edges = {(i,j):(d,u) for i,j,d,u in model["edges"]}
    phases = [model["phases"](acb.zeta_zero(h).imag) for h in heights]
    # 三个区间在负号近返回证书中由完整两圈谱与固定九次制备验证。
    ratios = [arb(1)]*8+[arb(returns["expected_ratios"][h][1],arb(".000001"))**2 for h in heights[8:]]
    lower,upper = arb(".005704"),arb(".005710")
    count = 0
    for cycle in combinations(range(19),3):
        if any(pair not in edges for pair in combinations(cycle,2)):
            continue
        count += 1
        winding = {724:0,804:0}
        for i,j in zip(cycle,cycle[1:]+cycle[:1]):
            d,_ = edges[min(i,j),max(i,j)]
            if d in winding:
                winding[d] += 1 if i<j else -1
        constant = all(k==0 for k in winding.values())
        vals = [lift["triangle"](edges,ph,cycle) for ph in phases]
        for sign in (1,-1):
            assert any((constant or sign*vals[i] < sign*vals[j]) and
                       (ratios[j]-ratios[i]) > lower*(ratios[i]+ratios[j])
                       for i in range(11) for j in range(11)), (cycle,sign)
    assert count == 529

    vals = [lift["triangle"](edges,p,(0,8,9)) for p in phases]
    # 单调读数的容许区间有序相交；前八处固定为倍率一。
    lower_values = [arb(1)]*8+[(1-upper)/r for r in ratios[8:]]
    upper_values = [arb(1)]*8+[(1+upper)/r for r in ratios[8:]]
    assert all(vals[i] > vals[j] or lower_values[i] <= upper_values[j]
               for i in range(11) for j in range(11))

    vals = [lift["triangle"](edges,p,(0,7,3,8)) for p in phases]
    assert max(v.upper() for v in vals[:8]) < vals[9] < vals[10] < vals[8]
    assert 1 < 1/ratios[9] < 1/ratios[10] < 1/ratios[8]
    print("全部529个三角的最优单调修正误差在0.5704%与0.5710%之间；四步回路经单调插值精确容纳十一处。")


if __name__ == "__main__":
    verify()
