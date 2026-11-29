"""以固定的 804 钟相位门槛选正背景，在十六枚新零点上检验。"""
from collections import defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb

source = run_path(str(Path(__file__).with_name("ch39-common-color-background.py")))
six = source["six"]
ticks = source["ticks"]
phase = six["spectrum"].__globals__["finite"]["pencil"].__globals__["model"]["phases"]


def label(h):
    clock = phase(acb.zeta_zero(h).imag)[804]
    score = clock.real + clock.imag
    thresholds = [arb(-19)/20, arb(119)/100]
    assert all(not (score-q).contains(0) for q in thresholds)
    return sum(score > q for q in thresholds)


def read_events(grids):
    events = defaultdict(list)
    loss = 0
    for i,g in enumerate(grids):
        source_row = six["spectrum"](g[0],35,g[1])
        unit = (sum(v.log() for v in source_row[:9])/9).exp()
        for h in range(35,68):
            row = source_row if h==35 else six["spectrum"](g[0],h,g[1])
            for v in row:
                rate = source["downward"](v/unit)
                end = source["downward"](unit/v)
                events[end].append((i,h-35,rate))
                loss += ticks**2 - rate*end
    return events, arb(2*loss)/ticks**2


def evaluate():
    source["native"]["refresh_geometry"]()
    small = six["grids"](37257,(632,804))
    large = six["grids"](78597,(632,724,804))
    labels = {h:label(h) for h in range(36,68)}
    train = [[h for h in range(36,52) if labels[h]==j] for j in range(3)]
    test = [[h for h in range(52,68) if labels[h]==j] for j in range(3)]
    events, radius = read_events(small+large)
    active = [[0]*33 for _ in range(12)]
    assert radius < arb("1e-12")
    # 单独添加每枚新高度的最小包络质量，不预设训练剩余质量如何分配。
    groups = [tuple(g) for g in train]
    groups += [tuple(a+b) for a,b in zip(train,test)]
    groups += [tuple(train[labels[h]]+[h]) for h in range(52,68)]
    groups += [tuple(g+[h]) for h in range(52,68) for g in train]
    four_groups = [(36,37,42,43,45,48,49,50), (38,41,44,46,51),
                   (47,*range(52,68)), (39,40)]
    conflicts = [(38,53),(38,60),(39,46),(39,50),(39,53),(39,60),
                 (40,46),(40,50),(40,53),(40,60),(46,53),(46,60),
                 (38,39,40),(38,46,50),(50,53,60)]
    groups += four_groups + conflicts
    areas = [0]*len(groups)
    last = max(events)
    for end in sorted([0,*events],reverse=True):
        width = last-end
        if width:
            need = [max(0,max(a[j]-a[0] for a in active)) for j in range(33)]
            for i,group in enumerate(groups):
                areas[i] += width*max(need[h-35] for h in group)
        for i,j,v in events.get(end,[]):
            active[i][j] += v
        last = end
    bounds = [arb(v)/ticks**2 + arb(0,radius.upper()) for v in areas]
    print("训练分组",train,"留出分组",test)
    print("训练与并入全部留出后的三组包络总权",[v.str(12) for v in bounds[:6]])
    singles = bounds[6:22]
    assert all(v < 1 for v in bounds[:3]) and all(v > 1 for v in bounds[3:6])
    assert [h for h,v in zip(range(52,68),singles) if v < 1] == [56,57]
    assert all(v > bounds[labels[h]] + arb(".20") if h in (56,57)
               else v > arb("1.06") for h,v in zip(range(52,68),singles))
    assert arb("1.53333") < singles[60-52] < arb("1.53334")
    best = [min(bounds[k:k+3]) for k in range(22,70,3)]
    assert [h for h,v in zip(range(52,68),best) if v < 1] == [56,57,58]
    assert all(v > arb("1.0276") for h,v in zip(range(52,68),best) if h not in (56,57,58))
    print("逐一并入，允许重新选择组", [v.str(9) for v in best])
    assert sorted(h for group in four_groups for h in group) == list(range(36,68))
    assert all(weight < 1 for weight in bounds[70:74])
    assert all(weight > arb("1.00454") for weight in bounds[74:])
    nodes = sorted(set().union(*conflicts))
    assert len(nodes) == 7
    for colors in product(range(3),repeat=len(nodes)-1):
        coloring = dict(zip(nodes,(0,*colors)))
        assert any(len({coloring[h] for h in edge}) == 1 for edge in conflicts)
    print("全 32 枚四组达到式的色权", [v.str(12) for v in bounds[70:74]])
    return bounds


if __name__ == "__main__":
    evaluate()
