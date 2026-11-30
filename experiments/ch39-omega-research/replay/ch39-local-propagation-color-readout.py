"""有限时原壳传播的标量端谱读数：排序包围、相位估计及全动量误差。"""
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


def response_bound(bits, repeats):
    # 至少半数单轮读数偏离五格；每轮该事件的概率至多八分之一。
    tail = Fraction(sum(comb(repeats, k) * 7 ** (repeats - k)
                        for k in range(repeats // 2 + 1, repeats + 1)), 8 ** repeats)
    probability = arb(tail.numerator) / tail.denominator
    return 40 * ((1 + arb(2) ** -bits).log() + 25 * arb(2).log() * probability)


def verify_rank_clamp():
    true = (Fraction(3, 2), Fraction(3, 2), Fraction(9, 4))
    ends = (Fraction(1), Fraction(3, 4), Fraction(1, 2))
    heights = (Fraction(5, 3), Fraction(2), Fraction(5, 2))
    samples = tuple(map(Fraction, ("1/2", "1", "3/2", "2", "3")))
    for raw in product(samples, repeat=3):
        clamped = [max(1/e, min(x, h)) for x, e, h in zip(sorted(raw), ends, heights)]
        # 指数化的对数 L1 距离。排序配对及包围裁剪均不增大它。
        before = after = Fraction(1)
        for z, x, y in zip(true, raw, clamped):
            before *= max(x/z, z/x)
            after *= max(y/z, z/y)
        assert after <= before
        breakpoints = {Fraction(0), *ends, *(1/x for x in clamped)}
        for t in breakpoints:
            assert sum(x for x in clamped if t*x < 1) <= sum(
                h for e, h in zip(ends, heights) if t < e)


def verify_shell_boxes():
    cover = run_path(str(Path(__file__).with_name("ch39-full-phase-color-cover.py")))
    geometry = cover["geometry"]
    geometry["study"]["source"]["native"]["refresh_geometry"]()
    six = cover["six"]
    meshes = six["grids"](37257, (632, 804)) + six["grids"](78597, (632, 724, 804))
    phase = cover["model"]["phases"](acb.zeta_zero(36).imag)
    n = 512
    base, first, second = cover["centers"](n)
    cells = [int((phase[d].arg() * n / (2 * arb.pi())).floor().unique_fmpz()) % n
             for d in (724, 804)]
    center = (base + first[cells[0]] + second[cells[1]])[None, ...]
    lo, hi = cover["local_ranges"](cover["center_values"](center), n)
    heights, ends = cover["rectangles"](lo, hi, (0, 0))
    count = 0
    for scale, far in meshes:
        ref = six["spectrum"](scale, 35, far)
        unit = (sum(z.log() for z in ref[:9]) / 9).exp()
        target = six["spectrum"](scale, 36, far)
        for i, value in enumerate(target[:9]):
            z = value / unit
            assert z * int(ends[0, i]) > cover["P"] and z * cover["P"] < int(heights[0, i])
        matrix = geometry["normalized"](scale, 35, far)
        rest = range(9, len(ref))
        coupling = cover["absolute"](cover["block"](matrix, range(9), rest))
        green = cover["absolute"](cover["block"](matrix, rest, rest).inv())
        span = cover["row_bound"](coupling * green * coupling.transpose()) + arb(".1")
        down = geometry["study"]["source"]["downward"]
        ticks = geometry["study"]["ticks"]
        for r, value in zip(ref[9:], target[9:]):
            upper = -down(-(r + span) / unit)
            end = -down(-unit / (r - span))
            z = value / unit
            assert z * end > ticks and z * ticks < upper
        count += len(ref)
    assert count == 468
    print("第36枚零点，十二网格验证排序包围的层数", count)


def verify():
    verify_shell_boxes()
    ctx.prec = 256
    verify_rank_clamp()
    for bits, limit in ((36, "6.26e-10"), (76, "5.70e-22")):
        register_bits = bits + 32
        n = 2 ** register_bits
        c = int((2 * arb.pi() * 2 ** (bits + 31)).floor().unique_fmpz())
        calibration = arb(c) / 2 ** (bits + 31)
        assert 0 < 2 * arb.pi() - calibration < arb(2) ** -(bits + 31)
        absolute_error = 5 * calibration * 2 ** 20 / n + arb(2) ** (20 - bits - 31)
        assert absolute_error < arb(2) ** (-bits - 6)
        repeats = next(r for r in range(1, 251, 2) if response_bound(bits, r) < arb(limit))
        error = response_bound(bits, repeats)
        assert repeats > 1 and response_bound(bits, repeats - 2) > arb(limit)
        time = Fraction(repeats * (n - 1), 2 ** 20)
        print("相位位数、重复数、每粒子记忆位、传播总时长、跨壳误差上界",
              register_bits, repeats, register_bits * repeats,
              (arb(time.numerator)/time.denominator).str(9), error.str(12))


if __name__ == "__main__":
    verify()
