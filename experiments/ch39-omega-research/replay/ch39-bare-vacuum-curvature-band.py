"""同一两型制备的热迹带符号，以及所有正质量下真空与曲率的锐比值。"""
from collections import Counter
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

bare = run_path(str(Path(__file__).with_name("ch39-bare-color-fermion.py")))
adjacent = bare["sharp"]["adjacent"]
source = adjacent["source"]
einstein = source["model"]["curvature"]["einstein_kernel"]


def heat_sign(terms, lo, hi, sign, depth=0):
    mid, radius = (lo + hi) / 2, (hi - lo) / 2
    coefficients = [arb(0) for _ in range(5)]
    remainder = arb(0)
    for mass, weight in terms:
        value = weight * (-mass * mid).exp()
        for j in range(5):
            coefficients[j] += value
            value *= -mass * radius / (j + 1)
        remainder += abs(weight) * (-mass * lo).exp() * (mass * radius)**5 / factorial(5)
    if sign * coefficients[0] > sum(abs(c) for c in coefficients[1:]) + remainder:
        return 1
    assert depth < 18, "区间内未能判定热迹符号"
    return (heat_sign(terms, lo, mid, sign, depth + 1)
            + heat_sign(terms, mid, hi, sign, depth + 1))


def mass_differences(terms, bare_square):
    curvature, vacuum = arb(0), arb(0)
    for mass, weight in terms:
        assert mass > 0
        squares = [bare_square + mass + j for j in range(4)]
        e = [einstein(x) for x in squares]
        v = [(10000 * (-x / 100).exp() - 400 * (-x / 20).exp() - x * c) / 2
             for x, c in zip(squares, e, strict=True)]
        curvature += weight * (e[0] - 2 * e[1] + e[2])
        vacuum += weight * (v[3] - 3 * v[2] + 3 * v[1] - v[0])
    return curvature, -vacuum


def zero_mass_ratio(terms):
    curvature, negative_vacuum = mass_differences(terms, 0)
    assert not curvature.contains(0)
    return negative_vacuum / curvature


def spectral_terms(shift):
    counts = Counter()
    for row, weight in zip(bare["profiles"], bare["weights"], strict=True):
        for charge, count in source["periods"]((row,)).items():
            counts[charge] += int(49 * weight) * count
    numbers = tuple(n + shift for n in adjacent["three"]["NUMBERS"])
    heights, boundary, deltas, _, beta = adjacent["three"]["three_height_weights"](
        source["graph"], numbers)
    terms = [[], []]
    for height, deficit, b in zip(heights, deltas, beta, strict=True):
        for charge, n in counts.items():
            if n:
                spectra = source["spectra_at"](charge, height, boundary, deficit)
                for table, levels in zip(terms, spectra, strict=True):
                    table.extend((m, b * n / 49) for m in levels)
    return terms


def verify():
    ctx.prec = 320
    lo, hi = arb(1) / 100, arb(1) / 20
    limit = -(-lo).expm1() / lo
    # 表中下确界取小数点后九位，逐项复核舍入值。
    rounded_lower = (("0.980609361", "0.986034422"),
                     ("0.980633775", "0.983989651"),
                     ("0.980636271", "0.983788081"))
    for shift in (-1, 0, 1):
        for spec, table in enumerate(spectral_terms(shift)):
            sign = (1 if shift >= 0 else -1) * (1 if spec == 0 else -1)
            intervals = heat_sign(table, lo, hi, sign)
            lower = zero_mass_ratio(table)
            assert -(-hi).expm1() / hi < lower < limit
            assert abs(lower - arb(rounded_lower[shift + 1][spec])) < arb("0.5e-9")
            print("组位移、谱、热迹符号、覆盖段数、比值下确界与上确界",
                  shift, spec, sign, intervals, lower.str(12), limit.str(12))


if __name__ == "__main__":
    verify()
