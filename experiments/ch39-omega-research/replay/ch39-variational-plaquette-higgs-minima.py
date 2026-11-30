"""在 12207 的两个连续相位盒上复算方环惩罚的经典极小态与谱隙界。"""
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

import sympy as sp
from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
ZERO = (0, 0, 0, 0)


def check_actions():
    y, m, z, eta, t = sp.symbols("y m z eta t", real=True)
    kinetic_min = 2 * (1 - m)
    assert sp.expand(kinetic_min*y + (y-1)**2 - (1-m**2) - (y-m)**2) == 0

    a, b = sp.symbols("a b", nonnegative=True)  # 两个色分量的模方
    color = sp.diag(z, -z)
    assert z*sp.eye(2) - color == sp.diag(0, 2*z)  # 两盒均有 z>0
    gram = (a+b)*z**2*(a+b) - (z*(a-b))**2
    assert sp.expand(gram - 4*z**2*a*b) == 0
    excess = (y-m)**2 + eta*gram.subs({a: y*t, b: y*(1-t)})
    coefficient = 4*eta*z**2*t*(1-t)
    optimal_y = m/(1+coefficient)
    assert sp.cancel(excess - (1+coefficient)*(y-optimal_y)**2
                     - m**2*coefficient/(1+coefficient)) == 0

    # 在正色线的真空处沿任意复扰动展开，取实参数 r 的二次系数。
    r, h, u, v, w, q = sp.symbols("r h u v w q", real=True)
    a = (h+r*u)**2 + (r*v)**2
    b = r**2*(w**2+q**2)
    base = (a+b-h**2)**2
    for term, transverse in [(2*eta*z*b, 2*eta*z),
                             (4*eta*z**2*a*b, 4*eta*z**2*h**2)]:
        assert sp.expand(base+term).coeff(r, 2) == 4*h**2*u**2 + transverse*w**2 + transverse*q**2


def check_mixtures():
    x, y, u, v, t = sp.symbols("x y u v t", real=True)
    first = sp.Matrix([[x, u+sp.I*v], [u-sp.I*v, y]])
    j = sp.Matrix([[0, 1], [-1, 0]])
    second = j*first.conjugate()*j.H
    half_trace = sp.trace(first)/2
    assert second == 2*half_trace*sp.eye(2)-first
    mixed = t*first + (1-t)*second
    centered = mixed-half_trace*sp.eye(2)
    assert (centered-(2*t-1)*(first-half_trace*sp.eye(2))).applyfunc(sp.expand) == sp.zeros(2)


def verify():
    loops = run_path(str(ROOT / "ch39-covariant-plaquette-higgs-color.py"))
    loops["check_identity"]()
    loops["check_zero_momentum_spin_trace"]()
    check_actions()
    check_mixtures()
    ctx.prec = 224
    joint = run_path(str(ROOT / "ch39-joint-gauge-yukawa-rh-density.py"))
    grid = joint["matter"]["fiber"]["grid"]
    center = [(2*c+1)*arb.pi()/2**24 for c in (16491493, 154265)]
    radius = arb(joint["RADIUS"])
    assert radius.overlaps(arb(1)/1000)
    kappa = (arb(8741547)/12563572).sqrt()
    sine_axis = (1-kappa**2).sqrt()
    modes = [(k, (*k, -sum(k)%13)) for k in product(range(13), repeat=4)
             if k <= tuple(-i%13 for i in k)]
    assert len(modes) == (13**4+1)//2
    trig = [(2*arb.pi()*i/13).sin_cos() for i in range(13)]
    for sign in (1, -1):
        alpha, beta = [sign*x+arb(0, radius.upper()) for x in center]
        label, winner, score_gap, margin, kinetic_gap = grid["certify"](
            Fraction(1), Fraction(1), alpha, beta, trig, modes)
        assert label != "zero" and winner == ZERO
        assert score_gap > arb(".12508") and kinetic_gap > arb(".25017")
        assert margin > arb(".98392")
        m = sum(w[0] for w in grid["words"](arb(1), alpha, beta)) - 4
        sa, ca = alpha.sin_cos()
        sb, cb = beta.sin_cos()
        z = -2*(ca*cb-kappa*sa*sb)*sa*sb*sine_axis
        assert arb(".98393") < m < arb(".98647")
        assert arb(".0066037") < z < arb(".0069713")
        assert 2*z < kinetic_gap
        transverse_hessian = 8*z**2*m
        assert arb(".00034268") < transverse_hessian < arb(".00038353")
        print(f"相位盒 {sign:+}，反号动量代表 {len(modes)}，唯一最低动量 {winner}")
        print("每站凝聚模方端点", m.lower().str(13), m.upper().str(13))
        print("动量动能隙下界", kinetic_gap.str(13), "有向色隙/η 端点",
              (2*z).lower().str(13), (2*z).upper().str(13))
        print("四次作用横向实 Hessian 本征值/η 端点",
              transverse_hessian.lower().str(13), transverse_hessian.upper().str(13))
    print("两种作用的配方、真空二阶变分、纯态及混合自旋块恒等式通过")


if __name__ == "__main__":
    verify()
