"""重放手征伴侣块的全正动量行列式和夸克四次响应的有符号余量。"""
from flint import arb
import sympy as sp


def verify():
    # 两个站点、各一个伴侣。换成三个以上零模仅改变矩阵尺寸。
    left = sp.Matrix([[1, sp.I]])
    right = sp.Matrix([[1, 2]])
    vertex = sp.diag(2+sp.I, 1)
    v = sp.symbols("v", real=True)
    p = sp.symbols("p", positive=True)
    zero = sp.zeros(1)
    mass = (v*vertex).row_join(left.H).col_join(right.row_join(zero))
    full = (p**2*sp.eye(3)+mass.H*mass).det()
    norm_l = (sp.eye(2)+left.H*left/p**2).inv()
    norm_r = (sp.eye(2)+right.H*right/p**2).inv()
    gram = norm_r*vertex.H*norm_l*vertex
    reduced = (sp.eye(2)+v**2*gram/p**2).det()
    assert sp.cancel(full/full.subs(v,0)-reduced) == 0
    l = sp.Matrix([[-sp.I], [1]])/sp.sqrt(2)
    r = sp.Matrix([[-2], [1]])/sp.sqrt(5)
    assert left*l == right*r == sp.zeros(1)
    light = (l.H*vertex*r)[0]
    diff = sp.factor(sp.trace(gram**2) - (light*sp.conjugate(light))**2)
    num, den = sp.fraction(diff)
    assert all(c >= 0 for c in sp.Poly(num,p).all_coeffs())
    assert all(c >= 0 for c in sp.Poly(den,p).all_coeffs())

    # 在实证的物理窗上，用窗下端作保守下界。
    p0, mmax, coupling = arb("2.5e16"), arb("8.19e15"), arb("33.0441")
    t, b = arb(".8659"), arb(".01410")
    w = arb(".63811")**2/2
    z = w+3*arb(".467453")**2/10
    portal = 72+6*w**2+3*z**2
    def shell(start):
        c = 1/(1+(mmax/start)**2)**4
        return (6*c*coupling**4/19 -9*(t**4+b**4)-portal/4)*arb(2).log()/(8*arb.pi()**2)
    low, high = shell(p0), shell(2*p0)
    assert low > arb("2198.2") and low+high > arb("5171.1")
    def primitive(momentum):
        t = momentum**2/(momentum**2+mmax**2)
        return (-(1-t).log()-t-t**2/2-t**3/3)/2
    infrared, ultraviolet = arb("1e13"), arb("1e17")
    integral = primitive(ultraviolet)-primitive(infrared)
    remainder = (6*coupling**4/19*integral
                 - (9*(t**4+b**4)+portal/4)*(ultraviolet/infrared).log())/(8*arb.pi()**2)
    assert integral > arb("1.59889") and remainder > arb("7621.65")
    print("手征块行列式精确重放通过；整个大统一能窗的模型内四次响应余量超过 7621.65。")


if __name__ == "__main__":
    verify()
