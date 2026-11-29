"""由三射线公共耦合证书推算整座塔的最高次质量迹。"""
from fractions import Fraction as F

import sympy as sp


def verify():
    v = sp.symbols("v", real=True)
    bare = sp.Matrix([[0, 1+sp.I], [2, 1]])
    vertex = sp.diag(1+sp.I, 3)
    squared = (bare+v*vertex).H*(bare+v*vertex)
    assert sp.Poly(sp.trace(squared), v).nth(2) == 11
    assert sp.Poly(sp.trace(squared**2), v).nth(4) == 85
    top, bottom = F(".8659"), F(".01410")
    for coupling, lower in ((F("15.5594"),18503), (F("60.4017"),4203300)):
        fourth = 6*coupling**4/19 - 9*(top**4+bottom**4)
        assert fourth > lower
        assert coupling**2-3*top**2 > F("239.84")
        assert coupling**2-3*bottom**2 > F("242.09")
        print("公共耦合下端", float(coupling), "整塔与三轻代四次迹差超过", lower)


if __name__ == "__main__":
    verify()
