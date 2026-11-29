"""固定阶跃模型上，沿一圈轨道积分纯规范两圈项的标定残差。"""

from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

root = Path(__file__).resolve().parent
# 沿用原规范系数和费米谱部分；后半段另加载历史标量质量，本文由完整有限谱给出。
source = root / "ch39-quaternion-gauge.py"
setup, marker, _ = source.read_text().partition("\nmodel['geometry']=geometry")
assert marker
original = {"__file__": str(source)}
exec(compile(setup, str(source), "exec"), original)
spectrum = run_path(str(root / "ch39-refined-nine-thresholds.py"))["spectrum"]
ctx.prec = 192
rg = original["model"]
tau, r = arb("26.87"), arb(32)
fermion = original["geometry"](r, iterations=128)
projection = [arb(i)/134 for i in (-115, 333, -218)]


def gauge_segments(log_masses, log_calibration):
    thresholds = [(tau-r.log()+v+log_calibration, 1, 0) for v in log_masses]
    thresholds.extend((tau-t, 0, 1) for t in fermion)
    thresholds.append((tau, 0, 0))
    thresholds.sort(key=lambda row: float(row[0].mid()))
    previous = arb(0)
    inverse = rg["G0"][:]
    scalars = families = 0
    for end, more_scalars, more_families in thresholds:
        length = end-previous
        assert length > 0
        slope = [2*(b+scalars*d+arb(8)*families/3)/rg["loop"]
                 for b, d in zip(rg["beta"], rg["d"])]
        following = [g-k*length for g, k in zip(inverse, slope)]
        assert all(value > 0 for value in following)
        yield length, inverse, slope, following, scalars, families
        inverse = following
        previous = end
        scalars += more_scalars
        families += more_families


def gauge_integral(log_masses, log_calibration):
    result = arb(0)
    for length, inverse, slope, following, scalars, families in gauge_segments(log_masses, log_calibration):
        for j, k in enumerate(slope):
            integral = length/inverse[j] if k.is_zero() else (inverse[j]/following[j]).log()/k
            projected_column = sum(projection[i]*(rg["B"][i][j]+scalars*rg["BD"][i][j]
                                   + families*rg["BF"][i][j]/3) for i in range(3))
            result -= projected_column*integral/(32*arb.pi()**3)
    return result


def verify():
    data = {}
    options = {}
    for scale, classes in ((37257, (632, 804)), (78597, (632, 724, 804))):
        options[scale] = [group for n in range(len(classes)+1) for group in combinations(classes, n)]
        for group in options[scale]:
            for zero in (35, 36, 37):
                values = spectrum(scale, zero, group)
                assert values[8] < r*r < values[9]
                data[scale, group, zero] = [x.log()/2 for x in values[:10]]

    corrections, ratios, holdouts, holdout_ratios = [], [], [], []
    for small, large in product(options[37257], options[78597]):
        gaps = {}
        for zero in (35, 36, 37):
            gaps[zero] = sum(data[78597, large, zero][:9]) - sum(data[37257, small, zero][:9])
        calibration = gaps[35]/9
        difference = {}
        for zero in (35, 36, 37):
            first, second = data[37257, small, zero], data[78597, large, zero]
            assert first[8]+calibration < r.log() < first[9]+calibration
            difference[zero] = gauge_integral(first[:9], calibration) - gauge_integral(second[:9], arb(0))
        correction = difference[36]-difference[35]
        one_loop = -(gaps[36]-gaps[35])/(2*arb.pi())
        holdout = difference[37]-difference[35]
        holdouts.append(holdout)
        holdout_one_loop = -(gaps[37]-gaps[35])/(2*arb.pi())
        holdout_ratios.append(abs(holdout/holdout_one_loop))
        corrections.append(correction)
        ratios.append(abs(correction/one_loop))
        if not small and not large:
            print("两壳均取近端：一圈残差、纯规范两圈线性响应", one_loop.str(16), correction.str(16))
    assert len(corrections) == 32 and sum(v < 0 for v in corrections) == 25
    assert all(arb("3.88e-13") < abs(v) < arb("2.825e-11") for v in corrections)
    assert all(4200 < v < 308000 for v in ratios)
    print("全部网格对上的绝对倍率", min(ratios).str(12), max(ratios).str(12))
    assert sum(v < 0 for v in holdouts) == 21
    assert all(arb("2.16e-13") < abs(v) < arb("7.32e-12") for v in holdouts)
    assert all(78900 < v < 2672000 for v in holdout_ratios)
    print("留出的纯规范两圈响应及倍率", min(abs(v) for v in holdouts).str(12),
          max(abs(v) for v in holdouts).str(12), min(holdout_ratios).str(12),
          max(holdout_ratios).str(12), sum(v < 0 for v in holdouts))


if __name__ == "__main__":
    verify()
