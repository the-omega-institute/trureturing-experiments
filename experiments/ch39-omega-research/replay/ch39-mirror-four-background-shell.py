"""任意伴侣镜像顶角的有限背景三次差，复算六次矩和解析余项。"""
import sympy as sp
from flint import arb, ctx


def verify():
    y = sp.symbols("y")
    generating = sp.diff(y**2/(1-y), y, 2) - 2
    assert sp.simplify(generating - 2*((1-y)**-3 - 1)) == 0
    ctx.prec = 160
    p0 = arb("5e16")
    ratio = arb("8.19e15")/p0
    leading = (1-15*ratio**2-15*ratio**4-ratio**6)/(1+ratio**2)**6
    retained = leading + 1 - (1-arb(1)/32)**-3
    original = 24*retained*arb("33.0441")**6/19**2
    light = 36*(arb(".8659")**6 + arb(".01410")**6)
    w = arb(".63811")**2/2
    z = w + 3*arb(".467453")**2/10
    boson = 72 + 6*w**3 + 3*z**3
    bound = (original - light - boson)*3/(64*arb.pi()**2*p0**2)
    assert retained > arb(".400615") and bound > arb("6.587e-29")
    print("高能子窗上有限密度势的三阶导数小于 −6.587×10⁻²⁹ GeV⁻²。")


if __name__ == "__main__":
    verify()
