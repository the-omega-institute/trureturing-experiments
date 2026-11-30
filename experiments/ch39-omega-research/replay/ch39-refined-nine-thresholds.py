"""对十二种格点选择的完整有限算子包围共同的九层阈值窗口。"""

from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb

finite = run_path(str(Path(__file__).with_name("ch39-refined-first-mass.py")))


def normalized_stiffness(scale, zero, far, *, phases=None):
    stiffness, mass = finite["pencil"](scale, zero, far, phases=phases)
    roots = [m.sqrt() for m in mass]
    for i, a in enumerate(roots):
        for j, b in enumerate(roots):
            stiffness[i, j] /= a*b
    return stiffness


def spectrum(scale, zero, far, *, phases=None):
    values = normalized_stiffness(scale, zero, far, phases=phases).eig(multiple=True)
    assert all(z.imag.contains(0) and z.real > 0 for z in values)
    return [z.real for z in sorted(values, key=lambda z: float(z.real.mid()))]


def verify():
    ninth, tenth, all_gaps = [], [], []
    gaps_by_height = {}
    for zero in (35, 36, 37):
        sums = {}
        for scale, classes in ((37257, (632, 804)), (78597, (632, 724, 804))):
            sums[scale] = []
            for n in range(len(classes)+1):
                for far in combinations(classes, n):
                    values = spectrum(scale, zero, far)
                    low, high = values[:9], values[9:]
                    assert all(x < y for x in low for y in high)
                    assert all(x < low[-1] for x in low[:-1])
                    assert all(high[0] < y for y in high[1:])
                    ninth.append(low[-1].sqrt())
                    tenth.append(high[0].sqrt())
                    sums[scale].append(sum(x.log() for x in low)/2)
        gaps = [b-a for a in sums[37257] for b in sums[78597]]
        assert len(gaps) == 32
        print(f"第 {zero} 个零点，跨倍率阈值差的最小、最大值", min(gaps).str(14), max(gaps).str(14))
        if zero in (35, 36):
            all_gaps.extend(gaps)
        gaps_by_height[zero] = gaps
    # 相同的有序网格对必须同时用于两个零点。
    drift = [later-earlier for earlier, later in zip(gaps_by_height[35], gaps_by_height[36], strict=True)]
    assert all(arb("5.7759e-16") < delta < arb("5.7792e-16") for delta in drift)
    print("一次共同质量标定后的阈值残差界", min(drift).str(17), max(drift).str(17))
    holdout = [later-earlier for earlier, later in zip(gaps_by_height[35], gaps_by_height[37], strict=True)]
    assert all(arb("1.71839889e-17") < value < arb("1.72803309e-17") for value in holdout)
    ratios = [a/b for a, b in zip(holdout, drift, strict=True)]
    assert all(arb(".02975088") < ratio < arb(".02990137") for ratio in ratios)
    print("第三十七枚留出的阈值残差", min(holdout).str(17), max(holdout).str(17))
    projection = tuple(Fraction(n, 134) for n in (-115, 333, -218))
    slope = (Fraction(41, 10), Fraction(-19, 6), -7)
    scalar = (Fraction(2, 15), Fraction(2, 3), Fraction(1, 3))
    assert sum(projection) == sum(a*b for a, b in zip(projection, slope)) == 0
    assert sum(a*b for a, b in zip(projection, scalar)) == 1
    assert sum(abs(a) for a in projection) == Fraction(333, 67)
    projected = [value/(2*arb.pi()) for value in drift]
    assert all(arb("9.1926e-17") < value < arb("9.1980e-17") for value in projected)
    assert all(value*67/333 > arb("1.8495e-17") for value in projected)
    left, right = max(ninth), min(tenth)
    print("共同九层开启窗的端点", left.str(14), right.str(14))
    assert all(arb(".000022043") < x < arb(".000067758") for x in all_gaps)
    assert arb("3.28159425") < left < arb("3.28159426")
    assert arb("407.08995780") < right < arb("407.08995781")


if __name__ == "__main__":
    verify()
