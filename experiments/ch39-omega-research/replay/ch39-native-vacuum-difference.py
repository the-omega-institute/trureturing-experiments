"""同一有限固有时带的真空三阶差分，以及整段质量位移上的曲率证书。"""
from functools import reduce
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

sharp = run_path(str(Path(__file__).with_name("ch39-weyl-sharp-physical-ranges.py")))
source = sharp["adjacent"]["source"]
einstein = source["model"]["curvature"]["einstein_kernel"]


def extrema(values, vertices):
    minima, maxima = [], []
    for v in vertices:
        minima.append(sum(arb(p)*values[i].min(values[i+8]) for i, p in enumerate(v)))
        maxima.append(sum(arb(p)*values[i].max(values[i+8]) for i, p in enumerate(v)))
    return reduce(arb.min, minima), reduce(arb.max, maxima)


def kernels(m):
    assert m > 0
    # 同一个曲率核也给出真空核的分部积分表达式。
    whole = [einstein(m+j) for j in range(4)]
    half = [einstein(m+j+arb(1)/2) for j in range(3)]
    v = [(10000*(-(m+j)/100).exp()-400*(-(m+j)/20).exp()-(m+j)*e)/2
         for j, e in enumerate(whole)]
    left = whole[0]-2*whole[1]+whole[2]
    middle = half[0]-2*half[1]+half[2]
    right = whole[1]-2*whole[2]+whole[3]
    return v[3]-3*v[2]+3*v[1]-v[0], left, 2*middle-(left+right)/2, right


def verify():
    ctx.prec = 320
    rows, vertices = sharp["admissible_vertices"]()
    oriented = rows+[tuple(-k for k in r) for r in rows]
    weights = [source["periods"]((r,)) for r in oriented]
    total_weight = max(sum(map(abs, w.values())) for w in weights)
    assert total_weight <= 30
    charges = sorted(set().union(*(w.keys() for w in weights)))
    three = source["three"]
    for shift in (-1, 0, 1):
        numbers = tuple(n+shift for n in three["NUMBERS"])
        hs, boundary, deficits, _, beta = three["three_height_weights"](source["graph"], numbers)
        readings = [[[arb(0) for _ in range(4)] for _ in weights] for _ in range(2)]
        for h, deficit, b in zip(hs, deficits, beta):
            for charge in charges:
                spectra = source["spectra_at"](charge, h, boundary, deficit)
                for spec, levels in enumerate(spectra):
                    assert len(levels) == (19, 16)[spec]
                    traces = [sum(col) for col in zip(*(kernels(1+x) for x in levels))]
                    for i, w in enumerate(weights):
                        scale = b*w.get(charge, 0)
                        for j, tr in enumerate(traces):
                            readings[spec][i][j] += scale*tr
        for spec, data in enumerate(readings):
            vacuum, *control = [extrema(col, vertices) for col in zip(*data)]
            # 三次导数界和三点二次插值余项，节点 0,1/2,1。
            variation = (19, 16)[spec]*total_weight*sum(abs(b) for b in beta)
            low, high = arb(1)/100, arb(1)/20
            error = variation*(high**4-low**4)/(4*72*arb(3).sqrt())
            lower = reduce(arb.min, (a for a, b in control))-error
            upper = reduce(arb.max, (b for a, b in control))+error
            assert sum(v.rad() for v in vacuum) < arb("1e-10")
            if shift < 0:
                assert vacuum[0] < 0 < vacuum[1]
            elif spec == 0:
                assert vacuum[1] < 0 and lower > arb(".0001")
            else:
                assert vacuum[0] > 0 and upper < arb("-.01")
            print("位移、谱、真空三差的最小与最大、曲率二差的全段包含",
                  shift, spec, *(v.str(11) for v in (*vacuum, lower, upper)))


if __name__ == "__main__":
    verify()
