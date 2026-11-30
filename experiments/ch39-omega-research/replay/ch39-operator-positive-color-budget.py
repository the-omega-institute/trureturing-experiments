"""逐模保持矩阵正性的共同色权，对任意逆质量依赖的酉识别取最优。"""
from collections import defaultdict
from pathlib import Path
from runpy import run_path

from flint import arb

geometry = run_path(str(Path(__file__).with_name("ch39-rh-color-upper-density.py")))
source = geometry["study"]["source"]
ticks = source["ticks"]


def budget(reference, target):
    rows = (reference,target)
    active = [[0]*len(row) for row in rows]
    events = defaultdict(list)
    loss = 0
    for side,row in enumerate(rows):
        for j,z in enumerate(row):
            rate, end = source["downward"](z),source["downward"](1/z)
            loss += ticks**2-rate*end
            events[end].append((side,j,rate))
    area, scalar, last = 0, 0, max(events)
    for end in sorted({0,*events},reverse=True):
        a,b = sorted(active[0]),sorted(active[1])
        area += (last-end)*sum(max(0,y-x) for x,y in zip(a,b))
        scalar += (last-end)*max(0,sum(b)-sum(a))
        for s,j,rate in events.get(end,()):
            active[s][j] = rate
        last = end
    return tuple(arb(v)/ticks**2 + arb(0,arb(loss)/ticks**2) for v in (scalar,area))


def verify():
    source["native"]["refresh_geometry"]()
    grid = (37257,())
    six = geometry["six"]
    ref = six["spectrum"](grid[0],35,grid[1])
    unit = (sum(v.log() for v in ref[:9])/9).exp()
    normalized = [v/unit for v in ref]
    for h in (36,37,38,39):
        target = six["spectrum"](grid[0],h,grid[1])
        scalar, matrix = budget(normalized,[v/unit for v in target])
        assert scalar < 1
        print("零点、只要求迹为正的最少色权、矩阵正性的最少色权",
              h,scalar.str(12),matrix.str(12))
        if h<39:
            assert matrix < 1
    assert arb("1.37195") < matrix < arb("1.37197")
    H = geometry["normalized"](grid[0],39,grid[1])/unit
    G = H.inv()
    sensitivity = sum(2*abs(H[i,j])*(G[i,i].real*G[j,j].real).sqrt()
                      for i,j in geometry["clock_links"](grid))
    # 只有目标密度移动；将有序本征值重排不会增加逐点 l1 差。
    radius = arb(1)/16000
    lower = matrix-2*len(ref)*sensitivity*radius
    assert lower > arb("1.09504")
    assert (radius/arb.pi())**2 > arb("3.9578e-10")
    print("第39枚双钟窗内的矩阵色权下界与条件零点密度",
          lower.str(12),((radius/arb.pi())**2).str(12))


if __name__=="__main__":
    verify()
