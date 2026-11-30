"""用原弧边模的一阶角斜率校正素数二探针，比较同一矩阵族的两个欧氏能量。"""
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
source = run_path(str(ROOT / "ch39-arc-relative-determinant.py"))
windows = run_path(str(ROOT / "ch39-finite-zero-two-loop-roots.py"))
strip = run_path(str(ROOT / "ch39-prime-two-finite-critical-strip.py"))
B = arb(1)/32


def read_native_scale(first, fourth, later, energy, height_gap, pole, clock, reference):
    i, j = clock
    old = first[pole, i]*first[i, j]*first[j, pole]
    new = later[pole, i]*later[i, j]*later[j, pole]
    phase_change = abs((new/old).arg())
    assert phase_change < arb("1.2") and height_gap*arb.pi()/2 < 2*arb.pi()-arb("1.2")
    frequency = phase_change/height_gap
    assert abs(8*frequency-arb(27).log()) < B
    lengths = [(abs(first[e])/abs(fourth[e])).acosh()**2 for e in (clock, reference)]
    return (lengths[0]-lengths[1])/(energy*frequency), frequency


def prime_average(width, angle_counts):
    total = arb(0)
    for angle, count in angle_counts:
        if width < angle:
            continue
        assert angle < width
        total += count*windows["density"](B*angle/width, 12)
    return arb(2).log()/arb(2).sqrt()*total/sum(n for _, n in angle_counts)


def verify():
    ctx.prec = 192
    first_height, later_height = [acb.zeta_zero(n).imag for n in (35, 36)]
    energy = arb(10000)
    measured = [source["matrix"](u, source["phases"](h))
                for u, h in ((energy, first_height), (4*energy, first_height), (energy, later_height))]
    clock, reference = [next((i, j) for i, j, d, _ in source["edges"] if d == tag)
                        for tag in (724, 244)]
    pole = source["sites"].index((17, 17, 17))
    rho, frequency = read_native_scale(*measured, energy, later_height-first_height,
                                       pole, clock, reference)
    assert arb(".00004828100225020") < rho < arb(".00004828100225021")
    broad, narrow = [6*B/(u*rho) for u in (energy, 4*energy)]
    minimum = B*arb.pi()/(2*(arb(2).log()-B))
    assert minimum < narrow < broad and arb(2).log()+B < arb(3).log()

    # 至此已定下两个探针，随后才打开真实弦长表计算它们的几何响应。
    counts = Counter(sum((x-y)**2 for x, y in zip(i, j))
                     for i, j in combinations(source["sites"], 2))
    angle_counts = [(source["theta"](d), n) for d, n in counts.items()]
    assert sum(counts.values()) == comb(19, 2)
    large, small = [prime_average(s, angle_counts) for s in (broad, narrow)]
    tail = sum(strip["strip_tail"]())
    assert tail < arb("4.8140e-23")
    assert large-tail > arb(".13696506836") and large+tail < arb(".13696506838")
    assert small.is_zero() and small+tail < arb("1e-22")

    book_width = arb(19)/160
    chosen_energy = 6*B/(rho*book_width)
    mixed_clock_reading = B*frequency/book_width
    assert 32703 < chosen_energy < 32704
    assert arb(".10844947170") < mixed_clock_reading < arb(".10844947171")
    print("原矩阵确定的传播常数与第一时钟", rho.str(14), frequency.str(14))
    print("全八分球正载频的严格尺度下端", minimum.str(15))
    for u, width, value in ((energy, broad, large), (4*energy, narrow, small)):
        print("欧氏能量、探针尺度、素数侧均值", u, width.str(15), value.str(15))
    print("19/160 对应欧氏能量与 724—244 边的载频差", chosen_energy.str(15),
          mixed_clock_reading.str(15))


if __name__ == "__main__":
    verify()
