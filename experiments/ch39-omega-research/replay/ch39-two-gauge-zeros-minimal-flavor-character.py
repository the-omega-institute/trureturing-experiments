"""穷尽两枚固定规范零点的共同整数味角色，并核对六面读数。"""
from fractions import Fraction
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
SCALE = 10**21
RADIUS = 121567
ANGLE_BOUNDS = (".02380213024", ".02383476954")
FIRST_ERROR = "1e-17"
DIFFERENCE_ERROR = "1.1e-19"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def ticks(value):
    scaled = Fraction(value) * SCALE
    require(scaled.denominator == 1, "坐标需要更细的整数刻度")
    return scaled.numerator


def coordinate_boxes():
    source = run_path(str(HERE / "ch39-two-fixed-mass-actual-zeros.py"))
    clocks = []
    for ordinal, _, _, first_bounds, diff_bounds, _ in source["ZEROS"]:
        # 首钟用公开下端作中心，差钟用公开盒的精确中点。
        first = ticks(first_bounds[0])
        low, high = map(ticks, diff_bounds)
        diff = (low + high) // 2
        require(first <= ticks(first_bounds[1]) <= first + ticks(FIRST_ERROR), "首钟盒")
        require(diff-ticks(DIFFERENCE_ERROR) <= low <= high <= diff+ticks(DIFFERENCE_ERROR), "差钟盒")
        clocks.append((ordinal, first, diff))
    require([c[0] for c in clocks] == [1665780304, 2852211511], "编号")
    return clocks


def flavor_model():
    model = run_path(str(HERE / "ch39-cp-ensemble-test.py"))
    flavor = model["flavor"]
    data = model["two"]["spectral_data"]()
    polys = model["cp_data"](data, flavor["reference_matrix"]())
    probability = lambda c: model["two"]["probabilities"](c, data)[0]
    cp = lambda c: model["cp_value"](c, polys)
    ref = flavor["singlet"](11661)[1]
    a, b = [flavor["singlet_at"]({724: phase, 804: acb(1)})[1]
            for phase in (acb(1), acb(0, 1))]
    return probability, cp, ref, a, b


def verify_angular_window(probability, ref, a, b):
    # 全域单调性给出 U 的逆 Lipschitz 界，再精确反解两支余弦。
    for j in range(512):
        cell = (arb(j)/256-1).union(arb(j+1)/256-1)
        require(probability(cell)[1] < -arb(".000912273"), "概率全圆导数")
    deviation = probability(ref)[0]/(1000*arb(".000912273"))
    amp = (a*a+b*b).sqrt()
    require(a > 0 and amp < 1, "物理坐标域")
    offset = abs((b/a).atan()/(2*arb.pi()))
    phase = ((ref+arb(0, deviation.upper()))/amp).acos()/(2*arb.pi())
    left, right = map(arb, ANGLE_BOUNDS)
    require(left < phase-offset and phase+offset < right, "最近整周的共同外包")


def integer_ranges(m, first, diff, uncertainty, angle_bounds):
    # m*u 的整数部分吸收到绕圈数；未取模的剩余偏移绝对值小于一周。
    rem = m*first % SCALE
    a, b = angle_bounds
    require(RADIUS*abs(diff)+uncertainty+b < SCALE, "整周平移范围")
    for lift in (-SCALE, 0, SCALE):
        for low, high in ((a, b), (-b, -a)):
            low += lift-rem-uncertainty
            high += lift-rem+uncertainty
            divisor = diff
            if divisor < 0:
                low, high, divisor = -high, -low, -divisor
            require(divisor > 0, "差钟非零")
            lower = max(-RADIUS, -(-low//divisor))
            upper = min(RADIUS, high//divisor)
            if lower <= upper:
                yield lower, upper


def candidates(clocks):
    first_error, diff_error = map(ticks, (FIRST_ERROR, DIFFERENCE_ERROR))
    angles = tuple(map(ticks, ANGLE_BOUNDS))
    survivors = []
    for m in range(RADIUS+1):
        error = m*first_error + RADIUS*diff_error
        ranges = list(integer_ranges(m, *clocks[0][1:], error, angles))
        if ranges:
            for lo, hi in integer_ranges(m, *clocks[1][1:], error, angles):
                for left, right in ranges:
                    survivors.extend((m, n) for n in range(max(lo, left), min(hi, right)+1))
    return sorted(survivors)


def main():
    ctx.prec, ctx.cap = 256, 3
    probability, cp, ref, a, b = flavor_model()
    verify_angular_window(probability, ref, a, b)
    clocks = coordinate_boxes()
    survivors = candidates(clocks)
    require(survivors == [(23330, n) for n in (-121567, -121566, -121565)], "候选穷举")
    u0, j0 = probability(ref)[0], cp(ref)
    for m, n in survivors:
        errors = []
        for _, first, diff in clocks:
            x = arb(first)/SCALE + arb(0, arb(FIRST_ERROR))
            y = arb(diff)/SCALE + arb(0, arb(DIFFERENCE_ERROR))
            t = (m*x+n*y)*2*arb.pi()
            c = a*t.cos()+b*t.sin()
            errors.extend((abs(probability(c)[0]/u0-1).upper(), abs(cp(c)/j0-1).upper()))
        require(max(errors) < arb(".001"), "两编号、两读数")
        print(m, n, gcd(m, n), " ".join(e.str(12) for e in errors))
    print("minimum sup norm", min(max(abs(m), abs(n)) for m, n in survivors))
    print("minimum primitive sup norm", min(max(abs(m), abs(n)) for m, n in survivors if gcd(m, n)==1))


if __name__ == "__main__":
    main()
