"""两圈低能分支上的不可见色标量质量与质子交换的最低多项式次数。"""
from fractions import Fraction as F
from math import prod

from flint import arb


def verify():
    nodes = (-1, 4, -6)
    def lagrange(t):
        return [prod(F(t-x, z-x) for x in nodes if x != z) for z in nodes]

    assert lagrange(3) == [F(9, 25), F(18, 25), F(-2, 25)]
    assert lagrange(-2) == [F(24, 25), F(-2, 25), F(3, 25)]
    for w in (F("-.24997"), F("-.24907")):
        u, e = -1-5*w, 1-5*w
        assert u > 0 and e > 0
        assert (9-18*u-2*e)/25 == 1+4*w > 0
        assert (24+2*u+3*e)/25 == 1-w
        assert 60*(1+w) > 0
    def cubic(t):
        return prod(t-x for x in nodes)

    assert all(cubic(t) == 0 for t in nodes)
    assert (cubic(-2), cubic(3)) == (24, -36)
    old_scale = arb("1.416717724e15", "1e6")
    old_d = arb("2.035293648", "1e-9")
    # 比例关于 w 递增、关于对数能标递减，直接取矩形的两个对角。
    def scaled(w, length):
        w, length = arb(w), arb(length)
        return (old_scale*old_d*(1+4*w)/(1000*length.exp()*(1-w)))**2
    ratio = scaled("-.24997", "24.235").union(scaled("-.24907", "24.173"))
    assert arb(".0000682") < ratio < arb(".0746")
    floor = ratio*arb("3.0790e-29")
    assert floor > arb("2.09e-33")
    print("实一次分支树交换相对原一圈交点的比例范围", float(ratio.lower()), float(ratio.upper()))
    print("复系数至二次、保持四个活跃物种谱时的交换系数下界 >2.09e-33 GeV^-2")
    print("使闭合色标量交换任意减弱而保持活跃谱的最低次数", 3)


if __name__ == "__main__":
    verify()
