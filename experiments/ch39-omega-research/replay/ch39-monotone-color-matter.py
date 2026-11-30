"""实际端谱取非增密度时的锐色权、单调参考谱的代价及单位权误差。"""
from collections import defaultdict
from pathlib import Path
from runpy import run_path

from flint import arb

source = run_path(str(Path(__file__).with_name("ch39-common-color-background.py")))


def endpoints():
    source["native"]["refresh_geometry"]()
    six = source["six"]
    grids = six["grids"](37257, (632, 804)) + six["grids"](78597, (632, 724, 804))
    data = []
    for scale, far in grids:
        ref = six["spectrum"](scale, 35, far)
        unit = (sum(v.log() for v in ref[:9])/9).exp()
        target = six["spectrum"](scale, 36, far)
        data.append(([unit/v for v in ref], [unit/v for v in target]))
    return data


def monotone_reference(data, upper):
    ticks = 2**144
    def quantize(x, up):
        value = (x*ticks).upper().ceil() if up else (x*ticks).lower().floor()
        return int(value.unique_fmpz())

    events = defaultdict(list)
    for grid, (reference, target) in enumerate(data):
        for sign, row in ((-1, reference), (1, target)):
            up = upper == (sign == 1)
            for width in row:
                events[quantize(width, up)].append((grid, sign*quantize(1/width, up)))
    levels = [0]*len(data)
    area = peak = 0
    previous = max(events)
    for end in sorted({0, *events}, reverse=True):
        area += peak*(previous-end)
        for index, rate in events.get(end, ()):
            levels[index] += rate
        peak = max(peak, *levels)
        previous = end
    return arb(area)/ticks**2


def verify():
    data = endpoints()
    references = sorted([v for ref, _ in data for v in ref], key=lambda x: x.mid())
    targets = sorted([v for _, row in data for v in row], key=lambda x: x.mid())
    assert len(targets) == 468 and all(a < b for a, b in zip(targets, targets[1:]))
    assert all(not a.overlaps(b) for a in targets for b in references)
    assert all(a < b for a, b in zip(references, references[1:]))
    assert [len(row) for _, row in data] == [43]*4+[37]*8
    lower, upper = (monotone_reference(data, flag) for flag in (False, True))
    # 一对实际网格的有界检验函数在所有负原子处为零。
    positive = [v.log() for v in data[3][0]+data[4][1]]
    negative = [v.log() for v in data[3][1]+data[4][0]]
    slope = 32768
    test = sum(min(arb(1), slope*min(abs(x-y) for y in negative)) for x in positive)
    gap = (test-1)/(1+slope)
    assert gap > arb(".00027169") and upper-lower < arb("1e-18")
    assert arb("6.57739678957210") < lower and upper < arb("6.57739678957212")
    print("只约束参考背景非增时的锐质量区间", lower.str(15), upper.str(15))
    print("十二个实际端谱均非增的单位矩形数、单位权一对密度的 L1 误差下界",
          len(targets), gap.str(14))


if __name__ == "__main__":
    verify()
