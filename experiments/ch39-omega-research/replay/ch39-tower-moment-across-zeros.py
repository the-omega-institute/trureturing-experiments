"""整塔第一质量矩在八个目标零点上的区间检验。"""
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import arb

tower = run_path(str(Path(__file__).with_name("ch39-whole-tower-trace.py")))
six = tower["six"]


def verify():
    tower["native"]["refresh_geometry"]()
    small = six["grids"](37257, (632, 804))
    large = six["grids"](78597, (632, 724, 804))
    heights = range(36, 44)
    means, moments = {}, {}
    for g in small + large:
        source = six["spectrum"](g[0], 35, g[1])
        means[g] = (sum(v.log() for v in source[:9])/9).exp()
        baseline = sum(v*v.log() for v in source)
        for h in heights:
            target = six["spectrum"](g[0], h, g[1])
            assert (sum(target) - sum(source)).contains(0)
            moments[g, h] = (sum(v*v.log() for v in target) - baseline)/means[g]

    separations, spans, positive, negative = [], [], [], []
    for a, b in product(small, large):
        targets = {h: means[b]*(moments[a, h] - moments[b, h]) for h in heights}
        for h, j in combinations(heights, 2):
            difference = abs(targets[h] - targets[j])
            assert difference > arb("1.38417e-9")
            separations.append(difference)
        positive.append(max(value.lower() for value in targets.values()))
        negative.append(min(value.upper() for value in targets.values()))
        spans.append(max(value.lower() for value in targets.values()) -
                     min(value.upper() for value in targets.values()))
    assert min(spans) > arb("1.34823e-6")
    assert min(positive) > arb("7.02852e-7") and max(negative) < -arb("6.45380e-7")
    print("网格与目标高度的两两比较数", len(separations))
    print("最小跨高度间距与最小八点极差", min(separations).str(14), min(spans).str(14))
    print("各对网格的最大值取最小、最小值取最大", min(positive).str(14), max(negative).str(14))


if __name__ == "__main__":
    verify()
