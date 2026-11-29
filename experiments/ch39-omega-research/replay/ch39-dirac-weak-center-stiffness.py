"""反周期弱中心链路选取三个弱单态，对三线差作有限减法点检验。"""

from pathlib import Path
from runpy import run_path

from flint import arb, ctx

phases = run_path(str(Path(__file__).with_name("ch39-dirac-polarization-all-phases.py")))
dirac = phases["dirac"]
target = arb("3.6640303672", "1e-10")


def integrated_log(mass_squared, momentum_squared):
    # 积分 u(1-u) log(m²+s u(1-u))，省去在两处抵消的 log(m²)/6。
    b = momentum_squared / 4
    a = mass_squared + b
    a0 = (b/a).sqrt().atanh() / (a*b).sqrt()
    a2 = (a*a0-1)/b
    a4 = (a*a2-arb(1)/3)/b
    return b*(a2-a4/3)/2


def residual(spectra, stiffness):
    value = arb(0)
    for w, row in spectra:
        for free in row:
            mass = free + (4*stiffness if w > 0 else 0)
            value += w * (integrated_log(mass, arb(10000)) - integrated_log(mass, arb(".01")))
    return target + 2*value/(111*arb.pi())


def verify():
    ctx.prec = 256
    data = [(w, phases["spectral_bounds"](q))
            for q, w in zip(dirac["ledger"]["CHARGES"], dirac["weights"])]
    # 允许所有表示添加不同的半正定平方质量扰动，范数至多 4t。
    limit = arb("8.89")
    positive = [(w, (lo, [v+4*limit for v in hi])) for w, (lo, hi) in data if w > 0]
    negative = [(w, bounds) for w, bounds in data if w < 0]
    floor = target-phases["bound"](positive, negative)
    assert floor > 0
    low = [(w, hi if w > 0 else lo) for w, (lo, hi) in data]
    high = [(w, lo if w > 0 else hi) for w, (lo, hi) in data]
    assert residual(low, arb("9.18")) > 0 and residual(high, arb("13.50")) < 0
    print("全相位、任意减法窗，扰动范数至多4×8.89的残差下界", floor)
    intervals = []
    backgrounds = {}
    for z in range(2346268, 2346315, 2):
        data = list(zip(dirac["weights"], dirac["ledger"]["charged_spectra"](z)))
        backgrounds[z] = data
        left, right = arb(9), arb(14)
        assert residual(data, left) > 0 and residual(data, right) < 0
        for _ in range(24):
            middle = (left+right)/2
            value = residual(data, middle)
            assert not value.contains(0)
            if value > 0:
                left = middle
            else:
                right = middle
        intervals.append((left, right))
        if z in (2346268, 2346270):
            print(z, left.str(13), right.str(13))
    assert all(b < c or d < a for i, (a, b) in enumerate(intervals) for c, d in intervals[:i])
    left, right = arb(9), arb(14)
    for _ in range(22):
        middle = (left+right)/2
        values = [residual(data, middle) for data in backgrounds.values()]
        balance = min(values) + max(values)
        assert not balance.contains(0)
        if balance > 0:
            left = middle
        else:
            right = middle
    at_left = [residual(data, left) for data in backgrounds.values()]
    at_right = [residual(data, right) for data in backgrounds.values()]
    error_low = max(max(at_right), -min(at_left))
    error_high = max(max(at_left), -min(at_right))
    assert arb(".021255") < error_low and error_high < arb(".021257")
    assert arb("11.41949") < left and right < arb("11.41951")
    print("二十四背景共用刚度的最优值与最坏绝对残差",
          left.union(right).str(12), error_low.union(error_high).str(12))


if __name__ == "__main__":
    verify()
