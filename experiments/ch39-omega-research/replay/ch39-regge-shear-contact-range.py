"""守恒剪切源区分平直 Regge 传播和有限程反射偶标量接触项。"""
from pathlib import Path
from runpy import run_path

import sympy as sp


def static_hessian(c):
    coeff = run_path(str(Path(__file__).with_name("ch39-regge-fierz-pauli.py")))["coefficients"]()
    h = sp.zeros(15)
    for (i, j, shift), weight in coeff.items():
        h[i, j] += sp.Rational(weight, 240)*sp.chebyshevt(abs(shift[0]-shift[1]), c)
    return h


def shear_response():
    c = sp.symbols("c", real=True)
    x = 1-c*c
    h = static_hessian(c)
    eye = sp.eye(15)
    u, v = eye[:, 3]-eye[:, 7], eye[:, 6]-eye[:, 10]
    q = v-3*u
    assert (5*h*(u-v)-x*q).applyfunc(sp.expand) == sp.zeros(15, 1)
    keep = [mask-1 for mask in range(1, 16) if mask not in (1, 2, 5, 9)]
    det = h.extract(keep, keep).det(method="domain-ge")
    assert sp.cancel(det-sp.Rational(81, 31250000)*x**6*(25+x)) == 0
    assert q.dot(q) == 20 and -5*q.dot(u-v) == 40


def interpolation():
    x = sp.symbols("x")
    for radius in range(10):
        n = radius+2
        y = 1-2*x
        residual = (sp.chebyshevu(n-1, y)+sp.chebyshevu(n-2, y))/(2*n-1)
        contact = sp.cancel(40*(1-residual)/x)
        assert sp.degree(contact, x) == radius and residual.subs(x, 0) == 1
        # 节点为 P=(x-1)U_(n-1)(1-2x) 的根。逐节点误差交替等幅。
        nodes = (x-1)*sp.chebyshevu(n-1, y)
        assert sp.rem(sp.expand((2*n-1)*residual+sp.chebyshevt(n, y)), nodes, x) == 0
        if radius == 1:
            assert contact == 160-128*x
        print("投影接触范围、最小格边、最少动量数、最小最大相对误差",
              radius, 2*n, n, sp.Rational(1, 2*n-1))


if __name__ == "__main__":
    shear_response()
    interpolation()
