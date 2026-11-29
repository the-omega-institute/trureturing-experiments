"""检验四背景差、谱参数的单调性以及三射线模型的六次希格斯系数。"""
from flint import arb
import sympy as sp


def verify():
    t, x, a, b, c, s = sp.symbols("t x a b c s", positive=True)
    def difference(f):
        return sp.expand(f.subs(x,x+3*t) - 3*f.subs(x,x+2*t) + 3*f.subs(x,x+t) - f)
    assert difference(a+b*x+c*x**2) == 0 and difference(x**3) == 6*t**3
    assert sp.simplify(sp.diff(sp.log(1+s*x),x,3)-2*(s/(1+s*x))**3) == 0
    assert sp.factor(sp.diff((s/(1+s*x))**3,s)) == 3*s**2/(1+s*x)**4
    p0, mass, y = arb("2.5e16"), arb("8.19e15"), arb("33.0441")
    f = 6*y**6/(19**2*(1+(mass/p0)**2)**6) - 9*(arb(".8659")**6+arb(".01410")**6)
    w = arb(".63811")**2/2
    z = w+3*arb(".467453")**2/10
    bosons = 72+6*w**3+3*z**3
    magnitude = (2*f/3-bosons/6)*3/(64*arb.pi()**2)
    assert magnitude > 37163 and magnitude/p0**2 > arb("5.9460e-29")
    print("四背景差消去二次以下的 x 势；指定高能壳的六次系数低于 −5.9460×10⁻²⁹ GeV⁻²。")


if __name__ == "__main__":
    verify()
