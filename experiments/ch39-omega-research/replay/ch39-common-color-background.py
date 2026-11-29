"""完整平滑响应所需的共同色谱数。谱断点区间化后用整数面积给出包络界。"""
from collections import defaultdict
from pathlib import Path
from runpy import run_path

from flint import arb

native = run_path(str(Path(__file__).with_name("ch39-native-color-masses.py")))
six = native["six"]
ticks = 2**80
all_heights = tuple(range(36,52))
positive_groups = ((39,40), (38,41,44,45,46,47), (36,37,42,43,48,49,50,51))
signed_groups = ((36,37,42,43,44,47,48,49,50,51), (38,39,40,41,45,46))
conflicts = ((36,39), (39,46), (39,51), (36,46,51))


def downward(x):
    return int((x*ticks).lower().floor().unique_fmpz())


def collect_events(grids):
    events = defaultdict(list)
    # 每个矩形从下方逼近，丢失的面积可由真实的单位面积精确给出。
    loss = [0]*17
    for i, g in enumerate(grids):
        source = six["spectrum"](g[0],35,g[1])
        unit = (sum(v.log() for v in source[:9])/9).exp()
        for h in range(35,52):
            row = source if h == 35 else six["spectrum"](g[0],h,g[1])
            for v in row:
                rate = downward(v/unit)
                end = downward(unit/v)
                assert rate > 0 and end > 0 and rate*end <= ticks**2
                events[end].append((i,h-35,rate))
                loss[h-35] += ticks**2 - rate*end
    # 同一个参考谱的点态误差只取一次最大值。
    return events, sum(loss) + loss[0]


def integrate(events, groups, grid_count):
    areas = {g:0 for g in groups}
    active = [[0]*17 for _ in range(grid_count)]
    prev = max(events)
    for end in sorted(events, reverse=True):
        width = prev - end
        if width:
            maximum = [max(row[h]-row[0] for row in active) for h in range(17)]
            for subset, positive in areas:
                top = max(maximum[h-35] for h in subset)
                areas[subset,positive] += width*(max(0,top) if positive else top)
        for i,h,rate in events[end]:
            active[i][h] += rate
        prev = end
    # 最小断点以下的近似谱迹可有舍入差。
    for subset, positive in areas:
        top = max(max(row[h-35]-row[0] for row in active) for h in subset)
        areas[subset,positive] += prev*(max(0,top) if positive else top)
    return areas


def verify():
    native["refresh_geometry"]()
    grids = six["grids"](37257,(632,804)) + six["grids"](78597,(632,724,804))
    events, loss = collect_events(grids)
    groups = {(subset, True) for subset in (all_heights, *positive_groups, *conflicts)}
    groups.update(((all_heights,False), (signed_groups[0],True), (signed_groups[1],False)))
    groups.update(((h,),False) for h in all_heights)
    areas = integrate(events, groups, len(grids))
    radius = arb(loss)/ticks**2
    assert radius < arb("1e-13")
    def bound(subset, positive=True):
        return arb(areas[subset,positive])/ticks**2 + arb(0,radius.upper())
    assert arb("1.59156634") < bound(all_heights) < arb("1.59156636")
    assert arb("1.55585300") < bound(all_heights,False) < arb("1.55585302")
    assert all(bound(s) > arb("1.00409") for s in conflicts)
    assert all(bound(s) < arb(".99") for s in positive_groups)
    assert bound(signed_groups[0]) < arb(".953") and bound(signed_groups[1],False) < arb(".946")
    assert all(arb(".0002286") < bound((h,),False) < arb(".000286") for h in all_heights)
    assert sorted(h for s in positive_groups for h in s)==list(all_heights)
    assert sorted(h for s in signed_groups for h in s)==list(all_heights)
    print("一份固定正背景的最小总色权",bound(all_heights).str(13))
    print("一份带号共同项的最小总量",bound(all_heights,False).str(13))
    print("正背景排除两份的四个下界", [bound(s).str(10) for s in conflicts])
    print("三个正背景的所需质量", [bound(s).str(10) for s in positive_groups])
    print("带号共同项两组的所需质量", bound(signed_groups[0]).str(10),bound(signed_groups[1],False).str(10))


if __name__ == "__main__":
    verify()
