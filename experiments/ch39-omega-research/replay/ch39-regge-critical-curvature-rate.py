"""临界尺度的指数率、体积系数的规范化与凸差商。"""
import sympy as sp


def verify():
    k, v, e, x = sp.symbols("k v epsilon x", positive=True)
    phi = k*x-v*x**2
    peak = k/(2*v)
    assert sp.simplify(phi.subs(x,peak)-k**2/(4*v)) == 0
    assert sp.simplify(phi - phi.subs(x,peak) + (k-2*v*x)**2/(4*v)) == 0
    # a~epsilon^-1，四体积为 a²V。在任意固定形状上积分有相同指数率。
    a = sp.symbols("a", positive=True)
    assert sp.simplify(e*(k*a-e*v*a**2).subs(a,x/e)-phi) == 0
    h = sp.symbols("h", positive=True)
    upper = sp.factor((1/(1-h)-1)/h)
    lower = sp.factor((1-1/(1+h))/h)
    assert sp.simplify(upper-1/(1-h)) == 0
    assert lower == 1/(1+h)
    print("临界尺度平方配方与平均体积两侧差商成立。")


if __name__ == "__main__":
    verify()
