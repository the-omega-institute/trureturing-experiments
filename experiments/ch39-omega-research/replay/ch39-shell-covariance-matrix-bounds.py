"""在整个非负耦合窗按矩阵序包围完整静态逆协方差。"""

from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb

prior = run_path(str(Path(__file__).with_name("ch39-shell-joint-holdouts.py")))
model = prior["model"]
coupling_max = arb(1)/100


def bounds(scale, zero, far):
    a, diagonal = model["density_kernel"](scale, zero, far)
    size = a.nrows()
    shifted, endpoint = acb_mat(a), acb_mat(a)
    for i in range(size):
        shifted[i, i] += 4
        endpoint[i, i] += coupling_max*diagonal[i]
    # 前面的实谱证书给 A>I，故 ||G||<1 且 ||C||<1/5。
    c, g, q = shifted.inv(), a.inv(), endpoint.inv()
    assert model["density_spectrum"](arb(0), scale, zero, far)[0] > 1
    lower, upper = [], []
    for i in range(size):
        h = [abs(c[i, j])**2 for j in range(size)]
        lower.append(sum(v*(q[j, j].real-2*coupling_max*g[j, j].real**2/5)
                         for j, v in enumerate(h)))
        upper.append(sum(v*g[j, j].real for j, v in enumerate(h))+2*diagonal[i]**2)
    return a, diagonal, lower, upper


def nine_log_sum(matrix):
    vals = sorted((v.real for v in matrix.eig(multiple=True)), key=lambda v:float(v.mid()))
    assert 1 < vals[0] <= vals[8] < 16 and vals[9] > 100000
    return sum(v.log() for v in vals[:9])/2


def verify():
    lows, highs = [], []
    sums = {1000: [], 100: []}
    for scale, grids in zip((37257, 78597), prior["options"]):
        for grid, zero in product(grids, range(35, 44)):
            a, diagonal, lower, upper = bounds(scale, zero, grid)
            lows.extend(v.lower() for v in lower)
            highs.extend(v.upper() for v in upper)
            for denominator in sums:
                coupling = arb(1)/denominator
                base, light, heavy = acb_mat(a), acb_mat(a), acb_mat(a)
                for i, d in enumerate(diagonal):
                    base[i, i] += coupling*d
                    light[i, i] += coupling*d-coupling**2*upper[i]
                    heavy[i, i] += coupling*d-coupling**2*lower[i]
                reference = nine_log_sum(base)
                shift = (reference-nine_log_sum(heavy)).union(reference-nine_log_sum(light))
                sums[denominator].append(shift)
    assert min(lows) > arb("1.88e-14") and max(highs) < arb(".0417")
    print("逆协方差相对固定背景核之差除以耦合平方的全谱下界与上界", min(lows), max(highs))
    for denominator, values in sums.items():
        lower = min(v.lower() for v in values)
        upper = max(v.upper() for v in values)
        floor, ceiling = {1000: ("5.92e-9", "4.79e-8"), 100: ("5.92e-7", "4.79e-6")}[denominator]
        assert lower > arb(floor) and upper < arb(ceiling)
        print("耦合分母及108个模型九层对数质量和下降的范围", denominator, lower, upper)


if __name__ == "__main__":
    verify()
