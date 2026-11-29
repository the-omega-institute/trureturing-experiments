"""以两枚零点的完整标量谱重建平滑色响应，检验尖阈值和有限动量证书。"""
from itertools import product
from math import comb, factorial
from pathlib import Path
from runpy import run_path

from flint import arb

six = run_path(str(Path(__file__).with_name("ch39-six-moving-thresholds.py")))


def profile(rows):
    # 每个有符号的均匀分布在 t=1/v 终止。以确切的二进有理中点排序，
    # 将断点移动到中点所致的 L1 误差逐项加回，允许重根或区间交叠。
    endpoints = [(1/v, sign*v) for sign, levels in rows for v in levels]
    endpoints.sort(key=lambda pair: pair[0].mid())
    previous = arb(0)
    density = sum(height for _, height in endpoints)
    assert density.contains(0)  # 固定网格的归一化矩阵迹与高度无关。
    variation = arb(0)
    error = arb(0)
    for end, height in endpoints:
        cut = end.mid()
        variation += abs(density)*(cut-previous)
        error += abs(height)*abs(end-cut)
        density -= height
        previous = cut
    assert density.contains(0)
    endpoint, height = endpoints[-1]
    gap = endpoint - max(end.upper() for end, _ in endpoints[:-1])
    assert gap > arb("3.61e-8") and gap*abs(height) > arb("5.13e-8")
    half_variation = (variation + arb(0, error.upper()))/2
    return half_variation, endpoint


def sharp_error(rows):
    ell = arb(1)/1024
    for _, levels in rows:
        assert all(1/v > ell for v in levels[:9])
        assert all(1/v < ell for v in levels[9:])
    return ell*sum(sign*sum(levels[:9]) for sign, levels in rows)/2


def finite_witness(rows):
    # 除以候选质量窗上界的 n 次方后，全程使用正常尺度附近的 Arb 数。
    n = 4096
    limit = arb(695)/1000
    xmax = n*arb(2)**-59
    assert six["x"][0] < arb(2)**-59
    signed, error = arb(0), arb(0)
    for sign, levels in rows:
        for v in levels:
            s = 1/v
            leading = (s/limit)**n/(n+1)
            signed += sign*leading
            error += leading*n*s*xmax/4
    # 平滑匹配处两端色预算之和小于 1552。
    cap = 10*1552*(1+256*limit)/((1024-six["x"][0])*limit)
    return (abs(signed)-error)/cap


def threshold_approximation(delta, order):
    # 最右端只有负的一对 Q+L，其余端点均在尖阈值以下或恰在阈值上。
    weights = [-4*(-1)**(order-j)*comb(order, j) for j in range(order+1)]
    assert weights[-1] == -4 and sum(weights) == 0
    assert sum(w for w in weights if w > 0) == 4*2**(order-1)
    step = (delta/2).expm1()
    assert step > 0 and (2*step.log1p()-delta).contains(0)
    min_ratio = 1-(order-1)*step
    assert min_ratio > 0 and (1+step)/1024 < 1/six["x"][0]
    error = 2*factorial(order-1)*(step/min_ratio)**order
    exposure = 2**order*((1+step)/4).log1p()
    return error, exposure


def verify():
    small = six["grids"](37257, (632, 804))
    large = six["grids"](78597, (632, 724, 804))
    data = {(g, h): six["spectrum"](g[0], h, g[1]) for g, h in product(small+large, (35, 36))}
    means = {g: (sum(v.log() for v in data[g, 35][:9])/9).exp() for g in small+large}
    weights, ends, errors, ratios = [], [], [], []
    for a, b in product(small, large):
        c = means[b]/means[a]
        rows = ((1, [c*v for v in data[a, 35]]), (-1, [c*v for v in data[a, 36]]),
                (1, data[b, 36]), (-1, data[b, 35]))
        weight, endpoint = profile(rows)
        weights.append(weight)
        ends.append(endpoint)
        errors.append(sharp_error(rows))
        ratios.append(finite_witness(rows))
    assert len(weights) == 32
    for label, values, lo, hi in (
            ("每端最小色权", weights, "3.46035e-6", "1.57949e-4"),
            ("最后一个非零密度区间的右端", ends, ".70257605", ".70258452"),
            ("尖阈值归一化残差", errors, "5.87413e-14", "5.87845e-14")):
        assert all(arb(lo) < v < arb(hi) for v in values)
        print(label, min(v.lower() for v in values).str(12), max(v.upper() for v in values).str(12))
    assert min(ratios) > 1
    print("4096 个固定动量的目标/色预算上界，下界", min(r.lower() for r in ratios).str(12))
    for order, tolerance, budget in ((8, "5.62e-105", 58), (11, "1.03e-142", 457)):
        bounds = [threshold_approximation(d, order) for d in errors]
        error = max(e.upper() for e, _ in bounds)
        exposure = max(b.upper() for _, b in bounds)
        assert error < arb(tolerance) and exposure < budget
        print("二项差阶数、全动量误差上界、每端新增暴露上界",
              order, error.str(12), exposure.str(12))


if __name__ == "__main__":
    verify()
