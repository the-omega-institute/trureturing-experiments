"""固定色平方迹后最小化四阶迹，并用两个共轭方向检验九个零点。"""
from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

adjacent = run_path(str(Path(__file__).with_name("ch39-native-currents-adjacent.py")))
source = adjacent["source"]
group = source["model"]["group"]


def quartic_minimum():
    allowed = set()
    for x, y in product(range(-5, 6), repeat=2):
        row = (x, y, -x-y)
        norm = group["norm"](row)
        assert 2*sum(k**4 for k in row) == norm**2
        if norm <= 32:
            allowed.add(norm)
    assert {n for n in allowed if 26 <= n <= 32} == {26, 32}
    select, other = group["COLOR4"], group["COLOR5"]
    for profiles, value in ((select, 454), (other, 522)):
        assert sum(group["norm"](p) for p in profiles) == 30*len(profiles)
        assert sum(k**4 for p in profiles for k in p) == len(profiles)*value
    # 任一分量超出此枚举区间时，平方迹本身已超过 32。
    for n, orbit in ((26, (-4, 1, 3)), (32, (-4, 0, 4))):
        actual = {min(tuple(sorted(r)), tuple(sorted(-a for a in r)))
                  for x, y in product(range(-5, 6), repeat=2)
                  for r in [(x, y, -x-y)] if group["norm"](r) == n}
        assert actual == {orbit}


def bounded_action():
    # D=30 可用零背景与 (N,0,-N) 的有理混合保持。
    # 原相位的 2 cos(theta) 是非整数有理数，故该相位不是单位根。
    cosine = Fraction(299, 301)
    assert (2*cosine).denominator != 1
    for n in (4, 10, 100, 1000):
        prob = Fraction(15, n*n)
        assert 0 < prob < 1 and 2*n*n*prob == 30
        assert 32*prob == Fraction(480, n*n)
    # 严格最小差距：偏离两条最优范数的整谱需至少付出八个四阶迹单位。
    assert all((d-26)*(d-32)//2 >= 8 for d in (0, 2, 6, 8, 14, 18, 24, 38))


def finite_angle_threshold():
    real, imag = group["shell"]["path_phase"]((14, 0, 7, 5, 14))
    norm = isqrt(real*real+3*imag*imag)
    assert norm*norm == real*real+3*imag*imag
    c = Fraction(real, norm)
    cosine = [Fraction(1), c]
    for _ in range(2, 58):
        cosine.append(2*c*cosine[-1]-cosine[-2])
    penalties = [(2-2*t)**2 for t in cosine]
    def cost(row):
        return sum(penalties[abs(k)] for k in row)

    low, high, _ = group["COLOR4"]
    slope = (cost(high)-cost(low))/6
    intercept = cost(low)-26*slope
    equality = set()
    # 任意无迹三元组经置换及整体取负可唯一写成 (b,-j,j-b)，0<=j<=b/2。
    for b in range(38):
        for j in range(b//2+1):
            row = (b, -j, j-b)
            gap = cost(row)-slope*group["norm"](row)-intercept
            assert gap >= 0
            if gap == 0:
                equality.add(row)
    assert equality == {(4, -1, -3), (4, 0, -4)}
    competitor = (38, 0, -38)
    probability = Fraction(4, group["norm"](competitor)-26)
    assert probability == Fraction(2, 1431)
    best = intercept+30*slope
    alternative = (1-probability)*cost(low)+probability*cost(competitor)
    assert alternative < best
    # 在线性支撑加上四阶迹的支撑直线 (58d-832)/2 后求精确最小系数。
    critical_row = (46, 0, -46)
    d = group["norm"](critical_row)
    critical = (slope*d+intercept-cost(critical_row))/Fraction((d-26)*(d-32), 2)
    assert Fraction(217165394, 10**14) < critical < Fraction(217165396, 10**14)
    ties = set()
    for b in range(58):
        for j in range(b//2+1):
            row = (b, -j, j-b)
            d = group["norm"](row)
            gap = cost(row)-slope*d-intercept+critical*Fraction((d-26)*(d-32), 2)
            assert gap >= 0
            if gap == 0:
                ties.add(row)
    assert ties == {(4, -1, -3), (4, 0, -4), (46, 0, -46)}
    # b>=58 时 d>=3b²/2；W>=0 和截距为负给出严格解析尾界。
    assert slope > 0 > intercept
    assert 2*slope < critical*(3*58**2//2-58)
    unit_cost = penalties[1]
    assert critical < unit_cost
    print("无频率上限的精确临界四阶系数，及它与单位频率面项之比",
          float(critical), float(critical/unit_cost))
    print("频率上限37时的最优面项，放开到38时反例减少的量",
          float(best), float(best-alternative))


def verify():
    ctx.prec = 320
    quartic_minimum()
    bounded_action()
    finite_angle_threshold()
    positive = group["COLOR4"]
    conjugate = tuple(tuple(-k for k in row) for row in positive)
    for shift in (-1, 0, 1):
        numbers = tuple(n+shift for n in adjacent["three"]["NUMBERS"])
        result = adjacent["forward"](numbers, (positive, conjugate))
        for idx, (gravity, hyper, weak) in enumerate(result):
            electric = [a+b for a, b in zip(hyper, weak)]
            assert gravity[0] < arb("-.000326") and gravity[1] > arb(".2097")
            assert electric[0] > arb(".000722") and electric[1] < arb("-.0003345")
            print("编号位移、共轭选择、十九站与十六重曲率及电磁响应", shift, idx,
                  *(x.str(12) for x in (*gravity, hyper[0]+weak[0], hyper[1]+weak[1])))


if __name__ == "__main__":
    verify()
