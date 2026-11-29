"""从十九站的实际有向边复算轻子四分之一圈及双味制备的框架谱。"""
from itertools import product
from pathlib import Path
from runpy import run_path

import sympy as sp


def check_frame(phases, characteristic):
    projections = []
    for a, b in ((0, 1), (1, 2), (2, 0)):
        for phase in phases:
            state = sp.zeros(3, 1)
            state[a], state[b] = 1, -phase
            projections.append(state.conjugate() * state.T / 2)
    basis = sp.Matrix.hstack(*(p.reshape(9, 1) for p in projections))
    frame = basis * basis.H
    t = sp.symbols("t")
    assert sp.expand(frame.charpoly(t).as_expr() - characteristic(t)) == 0
    if len(phases) == 4:
        trace_direction = sp.eye(3).reshape(9, 1)
        assert frame == sp.eye(9) + trace_direction * trace_direction.H
    dual = (frame.inv() * basis).applyfunc(sp.expand)
    assert (dual * basis.H).applyfunc(sp.expand) == sp.eye(9)

    # 实际强度对调两端保持；四分之一圈区分一对共轭传播。
    g = sp.Matrix([[1, 1+sp.I, -1], [1+sp.I, 0, sp.I], [-1, sp.I, 2]])
    signal = g.reshape(9, 1)
    rho = signal * signal.H
    def table(lift):
        return sp.Matrix(len(projections), len(projections),
                         lambda i, j: sp.expand(sp.trace(
                             sp.kronecker_product(projections[i], projections[j]) * lift)))
    data = table(rho)
    assert data == data.T and table(rho.conjugate()) != data
    coefficients = dual * data * dual.T
    for a, b, c, d in product(range(3), repeat=4):
        assert sp.expand(coefficients[3*a+c, 3*b+d] - rho[3*a+b, 3*c+d]) == 0


def verify():
    shell = run_path(str(Path(__file__).with_name("ch39-shell-shortest-flux.py")))
    path = shell["SHORT"]
    assert len(path) - 1 == 22
    assert shell["path_phase"](path) == (3, 1)
    assert shell["path_phase"](path[::-1]) == (3, -1)
    transport = (3 + sp.I * sp.sqrt(3)) / sp.sqrt(12)
    assert sp.simplify(transport**-3) == -sp.I
    assert sp.simplify(transport**-6) == -1
    shell["certify_lengths"]()
    prefix, suffix = shell["split_sixty_degree_loops"]()
    site = min(prefix)
    half_turn = prefix[site] + suffix[site][1:]
    assert len(half_turn) - 1 == 40 and shell["path_phase"](half_turn) == (1, 1)
    assert sp.expand(((1-sp.sqrt(3)*sp.I)/2)**3) == -1
    assert all(3*c % 12 != 6 for c in (-1, 0, 1))
    assert sp.cyclotomic_poly(9, sp.Symbol("t")).as_poly().degree() == 6
    check_frame((1, sp.I, -sp.I), lambda t: (t-1)**5*(t-sp.Rational(1, 4))**2
                *(t**2-7*t/2+1))
    check_frame((1, sp.I, -sp.I, -1), lambda t: (t-1)**8*(t-4))
    print("22 步原壳闭路的轻子相位为 −i；9、12 个制备态的单站框架下界分别为 1/4、1。")


if __name__ == "__main__":
    verify()
