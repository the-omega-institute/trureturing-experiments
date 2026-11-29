"""固定高斯输入的三个解耦质量，跨零点保留矩并检验下一项闭路读数。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb

source = run_path(str(Path(__file__).with_name("ch39-rational-resolvent-moment.py")))
six = source["six"]
scale = 10**6


def bare_fourth(total, squares, cubes):
    # Newton 恒等式。隔离有理区间同时证实三根为正、简单且有序。
    pair = (total**2 - squares)/2
    triple = (cubes - total*squares + pair*total)/3
    def cubic(x):
        return ((x-total)*x+pair)*x-triple
    for left, right, sign in ((3, 10, 1), (12, 16, -1), (17, 22, 1)):
        assert sign*cubic(left) < 0 < sign*cubic(right)
    return total*cubes - pair*squares + triple*total


def verify():
    source["tower"]["native"]["refresh_geometry"]()
    small = six["grids"](37257, (632, 804))
    large = six["grids"](78597, (632, 724, 804))
    units, first, fourth, target = {}, {}, {}, {}
    for g in small + large:
        old = six["spectrum"](g[0], 35, g[1])
        units[g] = (sum(v.log() for v in old[:9])/9).exp()
        z0 = [v/units[g] for v in old]
        ref = source["readouts"](z0)
        d = len(z0) + 3
        native = [sum(v**j for v in z0) for j in range(1, 5)]
        total = d-native[0]/scale
        squares = 14*d - native[1]/scale**2
        cubes = 232*d - native[2]/scale**3
        ref_fourth = bare_fourth(total, squares, cubes)
        for h in range(36, 52):
            z = [v/units[g] for v in six["spectrum"](g[0], h, g[1])]
            vals = source["readouts"](z)
            shift = vals[1] - ref[1]
            first[g,h] = shift - (vals[0] - ref[0])
            for j in range(1, 4):
                assert (sum(v**j for v in z)-native[j-1]).contains(0)
            current = bare_fourth(total + d*shift/scale, squares, cubes)
            change = sum(v**4 for v in z) - native[3]
            target[g,h] = change/3
            fourth[g,h] = (change + scale**4*(current-ref_fourth))/d - change/3

    for heights in (range(36, 44), range(44, 52)):
        errors, spans, targets = [], [], []
        for a, b in product(small, large):
            for h in heights:
                errors.append(abs(units[b]*(first[a,h] - first[b,h])).upper())
                targets.append(abs(units[b]**4*(target[a,h]-target[b,h])))
            diffs = [units[b]**4*(fourth[a,h]-fourth[b,h]) for h in heights]
            spans.append(max(t.lower() for t in diffs) - min(t.upper() for t in diffs))
        assert max(errors) < (arb("1.257e-12") if heights.start == 36 else arb("1.171e-12"))
        assert min(targets) > (3098000 if heights.start == 36 else 1049000)
        assert max(targets) < (28032000 if heights.start == 36 else 22096000)
        assert min(spans) > (arb("2.3098e23") if heights.start == 36 else arb("1.8062e23"))
        print("原壳四阶目标绝对值范围",min(targets).str(12), max(targets).str(12))
        print(heights, "三裸模首矩最大误差与四阶残差最小极差", max(errors).str(12),
              min(spans).str(12), flush=True)


if __name__ == "__main__":
    verify()
