"""单位正背景按实际零点顺序改变时，完整平滑色响应所需的最小总变差。"""
from collections import defaultdict
from pathlib import Path
from runpy import run_path

from flint import arb

source = run_path(str(Path(__file__).with_name("ch39-common-color-background.py")))
unit = source["ticks"]**2
count = 16


def gap_weights(events):
    active = [[0]*(count+1) for _ in range(12)]
    required = [0]*count
    gaps = defaultdict(int)
    prev = max(events)
    for end in sorted([0, *events], reverse=True):
        width = prev-end
        if width:
            demand = [max(0, max(row[h]-row[0] for row in active)) for h in range(1,count+1)]
            for h, weight in enumerate(demand):
                required[h] += width*weight
            floor = 0
            for level in sorted(set(demand)-{0}):
                amount = width*(level-floor)
                last = -1
                for h, weight in enumerate(demand):
                    if weight >= level:
                        if h > last+1:
                            gaps[last+1, h-1] += amount
                        last = h
                floor = level
        for grid,h,rate in events.get(end,[]):
            active[grid][h] += rate
        prev = end
    return required, gaps


def turnover(required, gaps):
    available = [unit-r for r in required]
    assert min(available) > 0
    capacities = available.copy()
    saved = 0
    for (start,end), weight in sorted(gaps.items(),key=lambda item:(item[0][1],-item[0][0])):
        keep = min(weight,min(available[start:end+1]))
        saved += keep
        for h in range(start,end+1):
            available[h] -= keep
    assert min(available) >= 0
    # 36、39 两时点给出同值的对偶上界，无需再搜索。
    cut = (0,3)
    upper = sum(capacities[h] for h in cut)
    upper += sum(weight for (start,end),weight in gaps.items()
                 if all(h < start or h > end for h in cut))
    assert upper == saved
    return sum(gaps.values())-saved


def verify():
    source["native"]["refresh_geometry"]()
    six = source["six"]
    grids = six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804))
    events,loss = source["collect_events"](grids)
    required, gaps = gap_weights(events)
    cost = turnover(required,gaps)
    # 各高度可把近似单位背景移到真实可行集，单次移量不超过该高度的包络误差。
    err = arb(2*count*loss)/unit
    certified = arb(cost)/unit + arb(0,err.upper())
    assert arb("0.750227518801") < certified < arb("0.750227518804")
    periods = ((36,38), (39,40), (41,47), (48,51))
    groups = {(tuple(range(left,right+1)),True) for left,right in periods}
    groups.update((tuple(range(left,right+2)),True) for left,right in periods[:-1])
    totals = source["integrate"](events,groups,len(grids))
    for left,right in periods:
        def needed(end):
            return arb(totals[tuple(range(left,end+1)),True])/unit
        assert needed(right) + arb(loss)/unit < 1
        if right < 51:
            assert needed(right+1) - arb(loss)/unit > 1
    print("十六个零点之间最少的累计总变差",certified.str(14))
    print("单位正背景依次维持不变的最少连续段与达到式",periods)


if __name__ == "__main__":
    verify()
