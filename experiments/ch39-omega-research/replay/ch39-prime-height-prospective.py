"""按预登记的两种高度估计各选五枚，用真实高度认证入选编号的全部高能根。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

height = run_path(str(Path(__file__).with_name("ch39-first-prime-height-correction.py")))
charged, decade = height["charged"], height["decade"]


def shortlist(model):
    anchor = acb.zeta_zero(36).imag
    methods = (height["control"]["smooth"], lambda h: height["corrected"](h, height["leading"]))
    lists = []
    for estimate in methods:
        scores = {}
        for h in range(10001, 11001):
            u, v = model["phases"](estimate(h) - anchor).values()
            scores[h] = abs(u + 1).max(abs(v + 1))
        order = sorted(scores, key=lambda h: float(scores[h].mid()))
        fifth = max(scores[h].upper() for h in order[:5])
        next_best = min(scores[h].lower() for h in order[5:])
        assert fifth < next_best
        print("五个入选编号", order[:5], "第五、第六名弦距", fifth.str(9), next_best.str(9), flush=True)
        lists.append(order[:5])
    return lists


def verify():
    ctx.prec = 384
    model = charged["equal"]["shell"]()[0]
    smooth, corrected = shortlist(model)
    assert smooth == [10594, 10199, 10864, 10325, 10737]
    assert corrected == [10594, 10864, 10593, 10199, 10468]
    reference = charged["spectra"](model, 35, radius_text="1e-12")
    hits = set()
    for h in sorted(set(smooth) | set(corrected)):
        target = charged["spectra"](model, h, radius_text="1e-12")
        tables = [a + 12*b for a, b in zip(reference, target)]
        box = None
        if h == 10594:
            seed = ("-.4434405338", "28.772807513")
            box = decade["branches"]["root_box"](tables, *seed, 117)
            w, ell = decade["branches"]["root_box"](tables, *seed, 117, refine=True)
            scale = 1000*ell.exp()
            assert arb("-.45") < box[0] < arb("-.40")
            assert arb("1e15") < 1000*box[1].exp() < arb("1e16")
            print(h, "参数", w.str(12), "匹配能标（GeV）", scale.str(12), flush=True)
        _, covered = decade["classify"](tables, box)
        assert bool(covered) == (box is not None)
        if covered:
            hits.add(h)
        print(h, "全窗根数", int(bool(covered)), flush=True)
    assert hits == {10594} and len(set(smooth) & set(corrected)) == 3


def height_errors():
    ctx.prec = 192
    baseline, corrected = [], []
    model = charged["equal"]["shell"]()[0]
    anchor = acb.zeta_zero(36).imag
    distances = {}
    for h, zero in enumerate(acb.zeta_zeros(10001, 1000), 10001):
        u, v = model["phases"](zero.imag - anchor).values()
        distances[h] = abs(u + 1).max(abs(v + 1))
        baseline.append(abs(zero.imag - height["control"]["smooth"](h)))
        corrected.append(abs(zero.imag - height["corrected"](h, height["leading"])))
    order = sorted(distances, key=lambda h: float(distances[h].mid()))
    assert all(distances[a] < distances[b] for a, b in zip(order, order[1:]))
    assert order[:5] == [10594, 10199, 10864, 10468, 10593]
    assert sum(a > b for a, b in zip(baseline, corrected)) == 930
    assert sum(a < b for a, b in zip(baseline, corrected)) == 70
    for errors in (baseline, corrected):
        ordered = sorted(errors, key=lambda x: float(x.mid()))
        assert all(a < b for a, b in zip(ordered, ordered[1:]))
        median = (ordered[499] + ordered[500]) / 2
        rms = (sum(x*x for x in errors) / len(errors)).sqrt()
        print("高度绝对误差中位数、均方根、最大值", median.str(10), rms.str(10),
              ordered[-1].str(10), flush=True)


if __name__ == "__main__":
    verify()
    height_errors()
