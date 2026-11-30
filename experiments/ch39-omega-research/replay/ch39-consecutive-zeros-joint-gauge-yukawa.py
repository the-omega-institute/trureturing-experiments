"""复算相位方盒的连续编号密度常数、整数步长障碍及两次有限访问。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


def circle_distance(angle):
    return abs(acb(0, angle).exp().arg())


def verify():
    ctx.prec = 256
    joint = run_path(str(Path(__file__).with_name("ch39-joint-gauge-yukawa-rh-density.py")))
    prime = joint["gauge"]["prime"]
    radius = arb(joint["RADIUS"])
    pi = arb.pi()
    shell = joint["matter"]["fiber"]["shell"]
    code = joint["gauge"]["encode"](shell, prime["bracket"](12207))
    assert code == (16491493, 154265)
    center = [(2 * j + 1) * pi / 2**24 for j in code]
    rates = [shell["a"], shell["b"]]
    assert 0 < rates[0] < rates[1]

    def density(c):
        widths = [(2 * radius - 2 * pi * c * rate).nonnegative_part() for rate in rates]
        return 2 * widths[0] * widths[1] / (2 * pi)**2

    threshold = radius / (pi * rates[1])
    assert arb(".00068046251803") < threshold < arb(".00068046251804")
    assert density(0) > arb("2.0264e-7")
    assert arb("1.89527e-8") < density(arb(1)/2000) < arb("1.89528e-8")
    assert density(arb(1)/1000).is_zero()
    offsets = [circle_distance(rates[0] + s * center[0] - t * center[0])
               for s in (-1, 1) for t in (-1, 1)]
    assert all(z > arb(".19809") > 2 * radius for z in offsets)

    def component(height):
        for sign in (-1, 1):
            distances = [circle_distance(rate * height - sign * coord)
                         for rate, coord in zip(rates, center)]
            if all(x < radius for x in distances):
                return sign
            assert any(x > radius for x in distances)
        return 0

    for base, height in ((12207, prime["bracket"]), (409428, arb)):
        labels = [component(height(i)) for i in range(base - 1, base + 2)]
        assert labels == [0, 1, 0]
        print("中心及两个相邻编号的分量", base, labels)
    print("临界窗长系数", threshold.str(16))
    print("零窗长和 1/2000 对数窗长的起点密度", density(0).str(16), density(arb(1)/2000).str(16))
    print("整数步长与两个盒中心差之间的最小第一角距离", min(offsets).str(16))


if __name__ == "__main__":
    verify()
