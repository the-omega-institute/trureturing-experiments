"""十二张网格的实际物质断点需要多少个可移动的共同伸缩倍率。"""
from bisect import bisect_right
from pathlib import Path
from runpy import run_path

from flint import arb

source = run_path(str(Path(__file__).with_name("ch39-common-color-background.py")))
six = source["six"]


def verify():
    source["native"]["refresh_geometry"]()
    grids = six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804))
    endpoints = {}
    for g,(scale,far) in enumerate(grids):
        reference = six["spectrum"](scale,35,far)
        unit = (sum(x.log() for x in reference[:9])/9).exp()
        for h in (35,36,37):
            row = reference if h==35 else six["spectrum"](scale,h,far)
            endpoints[g,h] = [unit/v for v in row]
    keys = [(g,j) for g in range(len(grids)) for j in range(len(endpoints[g,36]))]
    # 每个目标跳点在至少一项可读网格差中出现；亦排除本征根在邻域内恒定。
    for g,i in keys:
        center = endpoints[g,36][i]
        assert all(not center.overlaps(endpoints[k,35][j]) for k,j in keys)
        assert all(not center.overlaps(endpoints[k,36][j]) for k,j in keys if (g,i)!=(k,j))
        assert all(not center.overlaps(x) for x in endpoints[g,37])
    tested = 0
    gap = arb(1)
    for g in range(len(grids)):
        for k in range(g,len(grids)):
            possible = sorted((x/y for x in endpoints[g,37] for y in endpoints[k,37]),
                              key=lambda v:v.lower())
            left = [v.lower() for v in possible]
            prefix = []
            top = arb(0)
            for v in possible:
                top = max(top,v.upper())
                prefix.append(top)
            for i,x in enumerate(endpoints[g,36]):
                for j,y in enumerate(endpoints[k,36]):
                    if g==k and j<=i:
                        continue
                    ratio = x/y
                    idx = bisect_right(left,ratio.upper())
                    if idx:
                        gap = min(gap,ratio.lower()-prefix[idx-1])
                    if idx<len(left):
                        gap = min(gap,left[idx]-ratio.upper())
                    tested += 1
    assert len(keys)==468 and tested==468*467//2 and gap>arb("1.82e-28")
    print("活动断点、排除固定比的对数、区间比间隔下界",len(keys),tested,gap.str(12))


if __name__=="__main__":
    verify()
