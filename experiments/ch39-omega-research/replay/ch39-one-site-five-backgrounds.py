"""五个不相容相位窗上，以一个站的玻色数和五级线性密度耦合选择共同色谱。"""
from math import comb
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

readout = run_path(str(Path(__file__).with_name("ch39-free-shell-zero-labels.py")))
five = run_path(str(Path(__file__).with_name("ch39-five-color-background-windows.py")))
geometry = readout["geometry"]
labels = (53, 36, 104, 170, 96)
targets = (38, 212, 344, 648, 860)


def binomial(n, p):
    return [comb(n, k)*p**k*(1-p)**(n-k) for k in range(n+1)]


def verify():
    geometry["study"]["source"]["native"]["refresh_geometry"]()
    ctx.prec = 192
    grids = geometry["six"]["grids"]
    meshes = grids(37257, (632, 804)) + grids(78597, (632, 724, 804))
    radius = five["cover_radius"]
    centers = [arb(j)/1000 for j in targets]
    local_intervals = {h: [] for h in labels}
    calibration = {}
    for g in meshes:
        dilation = readout["probability_lipschitz"](g) * radius / 8
        for h in labels:
            levels, basis, defect, rate = readout["spectral_witness"](geometry["normalized"](g[0], h, g[1]))
            amplitude = sum(abs(basis[1, j])**2*(acb(0, -3*e)).exp() for j, e in enumerate(levels))
            err = defect + 3*rate
            probability = abs(amplitude)**2 + arb(0, (2+err)*err)
            local_intervals[h].append(probability + arb(0, dilation))
            if g == meshes[0]:
                calibration[h] = probability

    n = 512
    weights = []
    for k in range(n+1):
        counts = [(-4096*(s-arb(k)/n)**2).exp() for s in centers]
        weights.append([x/sum(counts) for x in counts])
    error = []
    for i, h in enumerate(labels):
        lower, upper = readout["bounds"](local_intervals[h])
        law_lo, law_hi = binomial(n, lower), binomial(n, upper)
        # Gibbs 分布随站上数有单调似然比，左、右误判尾分别取相应端点。
        error.append(sum(a*sum(row[:i])+b*sum(row[i+1:])
                         for a, b, row in zip(law_lo, law_hi, weights)))
    limit = max(error)
    assert limit < arb(".02") and arb(".979566") < 1-limit
    n_lower = 160
    left = binomial(n_lower, calibration[36])
    right = binomial(n_lower, calibration[104])
    bayes = sum(min(a.lower(), b.lower()) for a, b in zip(left, right))/2
    assert bayes > arb(".020434")
    print("五窗、十二网格上五级指针的错配上界", [x.str(9) for x in error])
    print("160 粒子、两个等先验中心的最小平均误判率下界", bayes.str(10))


if __name__ == "__main__":
    verify()
