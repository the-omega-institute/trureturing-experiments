"""由十二张网格的参考和目标读数当场生成单位正带谱。"""
from collections import defaultdict
from fractions import Fraction
from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

quantiles = run_path(str(Path(__file__).with_name("ch39-single-particle-color-quantiles.py")))
source = run_path(str(Path(__file__).with_name("ch39-monotone-color-matter.py")))


def normalize_readings(reference, target, bits):
    """用最低九个原始读数的几何均值标定，在二进格上向上舍入。"""
    floor_energy, ceiling = Fraction(1, 16), Fraction(2**22)
    if len(reference) != len(target) or len(reference) < 9:
        raise ValueError("两份读数应为同一张至少九站的网格")
    def clip(row):
        return sorted(max(floor_energy, min(ceiling, x)) for x in row)
    reference, target = clip(reference), clip(target)
    scale = 2**bits
    power = prod(reference[:9]) * scale**9
    lo, hi = 0, scale*max(1, int(reference[8])+1)
    while hi-lo > 1:
        middle = (lo+hi)//2
        if middle**9 * power.denominator >= power.numerator:
            hi = middle
        else:
            lo = middle
    unit = Fraction(hi, scale)
    assert (unit-Fraction(1, scale))**9 < prod(reference[:9]) <= unit**9
    return [x/unit for x in reference], [x/unit for x in target]


def assemble(spectra):
    # 输入每张网格的两份正归一化能量。每次实验中的参考标定共用于两份。
    events = defaultdict(list)
    for g, (reference, target) in enumerate(spectra):
        assert len(reference) == len(target)
        for sign, row in ((1, reference), (-1, target)):
            for z in row:
                assert z > 0
                events[1/z].append((g, sign*z))
    cuts = sorted({Fraction(0), Fraction(1), *events}, reverse=True)
    difference = [Fraction(0)]*len(spectra)
    intervals = []
    common_mass = Fraction(0)
    for right, left in zip(cuts, cuts[1:]):
        for g, jump in events.get(right, ()):
            difference[g] += jump
        height = max(0, -min(difference))
        common_mass += (right-left)*height
        intervals.append((left, right, height, tuple(difference)))
    if common_mass > 1:
        return common_mass, [(Fraction(0), Fraction(1), (Fraction(1),)*len(spectra))]
    output = []
    for left, right, height, diff in intervals:
        filler = 1-common_mass if right <= 1 else 0
        row = tuple(height+d+filler for d in diff)
        assert min(row) >= 0
        output.append((left, right, row))
    return common_mass, output


def verify():
    six = source["source"]["six"]
    source["source"]["native"]["refresh_geometry"]()
    grids = six["grids"](37257, (632, 804)) + six["grids"](78597, (632, 724, 804))
    # 先取得原始壳读数，再单独标定每张网格。归一化及面积计算全用有理数。
    denominator = 2**42
    rows = []
    for scale, far in grids:
        read = [[Fraction(int((z*denominator).mid().floor().unique_fmpz()), denominator)
                 for z in six["spectrum"](scale, h, far)] for h in (35, 36)]
        rows.append(normalize_readings(*read, bits=62))
    area, output = assemble(rows)
    assert area < 1 and len(output) <= 937
    for g, (a, b) in enumerate(rows):
        assert sum((r-l)*z[g] for l, r, z in output) == 1
    for left, right, result in output:
        t = (left+right)/2
        values = [sum(z for z in a if t*z < 1)-sum(z for z in b if t*z < 1) for a, b in rows]
        assert all(result[g]-result[0] == values[g]-values[0] for g in range(len(rows)))
    failed, fallback = assemble([([Fraction(1)]*4, [Fraction(10)]*4)])
    assert failed > 1 and fallback == [(0, 1, (1,))]
    print("第36枚有理读数的公共上包面积、带数", float(area), len(output))

    ctx.prec = 224
    for s, level, limit in ((38, 51, "6.26e-10"), (78, 83, "5.70e-22")):
        count = 2*43**2*level
        eta = (1+arb(2)**-s).log()
        log_error = 2*eta + arb(2)**(-s-16)
        assert 1872*log_error < arb(".015")
        register = s+33
        rounding = 5*2*arb.pi()*2**23/2**register + arb(2)**(23-s-34)
        assert rounding < arb(2)**(-4-s)
        def error(r):
            failure = 24*(86*arb(-level).exp()+count*quantiles["median_tail"](r))
            return 80*log_error + 80*52*arb(2).log()*failure
        rounds = next(r for r in range(1, 251, 2) if error(r) < arb(limit))
        print("二十四个输入合计独立制备数、相位位数、轮数、跨壳误差上界",
              24*count, register, rounds, error(rounds).str(12))


if __name__ == "__main__":
    verify()
