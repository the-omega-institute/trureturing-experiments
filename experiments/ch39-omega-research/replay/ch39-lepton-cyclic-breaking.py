"""由 NuFIT 6.0 两个大气样本的三区间投影复算共同三循环破缺下界。"""
from fractions import Fraction as F


def verify():
    # 每行给出 sin²θ23 两端、sin²θ13 上端及大气平方质量跨度下端（10^-3 eV²）。
    panels = ((".430",".596",".02376","2.463"), (".437",".597",".02397","2.438"),
              (".435",".585",".02388","2.451"), (".440",".584",".02409","2.421"))
    solar_upper = F(".0805")
    charged_floor = 1-F(".060")**2
    # 严格有理检验：先把太阳项移至另一边，再平方。
    for lo, hi, s13, atm in panels:
        a, b, reactor, atmospheric = map(F, (lo,hi,s13,atm))
        product = min(a*(1-a), b*(1-b))
        need = F(".46039")/charged_floor + solar_upper/(2*atmospheric)
        assert (1-reactor)**2*product > need**2
    assert F(".46039")/2 > F(".23019")
    assert F(3,4)*F(".46039") > F(".34529")
    print("两质量序和两种大气数据选择的联合破缺和 > 0.46039，至少一项 > 0.23019。")


if __name__ == "__main__":
    verify()
