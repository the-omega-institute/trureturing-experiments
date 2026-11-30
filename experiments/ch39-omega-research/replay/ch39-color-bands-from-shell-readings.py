"""由十二张网格的参考和目标读数当场生成单位正带谱。"""
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

quantiles = run_path(str(Path(__file__).with_name("ch39-single-particle-color-quantiles.py")))
source = run_path(str(Path(__file__).with_name("ch39-monotone-color-matter.py")))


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
    spectra = source["endpoints"]()
    # 第 36 枚真实输入作 42 位有理近似，用有理面积重建全部端点并核对成对差。
    denominator = 2**42
    def energy(width):
        return Fraction(int((denominator/width).mid().floor().unique_fmpz()), denominator)
    rows = [([energy(x) for x in a], [energy(x) for x in b]) for a, b in spectra]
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
        assert 3744*eta < arb(".015")
        register = s+33
        rounding = 5*2*arb.pi()*2**23/2**register + arb(2)**(23-s-34)
        assert rounding < arb(2)**(-4-s)
        def error(r):
            failure = 24*(86*arb(-level).exp()+count*quantiles["median_tail"](r))
            return 160*eta + 80*52*arb(2).log()*failure
        rounds = next(r for r in range(1, 251, 2) if error(r) < arb(limit))
        print("二十四个输入合计独立制备数、相位位数、轮数、跨壳误差上界",
              24*count, register, rounds, error(rounds).str(12))


if __name__ == "__main__":
    verify()
