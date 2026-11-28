"""认证十九站按超荷传播的外尔谱，检验全热时间规范迹比。"""
from itertools import pairwise
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

graph = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))
CHARGES = (1, -4, 2, -3, 6)
COLOR_WEAK = (-1, 1, 1, -1, 0)
HYPERCHARGE = (-2, 1, 0, 0, 1)
SIGN_CHANGES = (2346292, 2346294)


def charged_spectra(index):
    h = acb.zeta_zero(index).imag
    return [[v.real for v in graph["laplacian"](q, h).eig(multiple=True)] for q in CHARGES]


def signed_terms(levels, coefficients):
    terms = sorted(((x, c) for spec, c in zip(levels, coefficients) if c for x in spec),
                   key=lambda term: float(term[0].mid()))
    assert all(x < y for (x, _), (y, _) in pairwise(terms))
    return terms


def positive_quadratic_spline(terms):
    # 初、末段由系数符号与零至二阶矩的精确抵消决定。
    assert terms[0][1] > 0 and terms[-1][1] < 0
    a, b, d = 0, arb(0), arb(0)
    for j, ((x, weight), (y, _)) in enumerate(pairwise(terms)):
        a += weight
        h = y-x
        right = d+2*b*h+a*h*h
        if 0 < j < len(terms)-2:
            assert d > 0 and right > 0
            if a > 0:
                vertex = -b/a
                if not (vertex < 0 or vertex > h):
                    assert d-b*b/a > 0
        d, b = right, b+a*h


def heat(terms, t):
    return sum(c*(-t*x).exp() for x, c in terms)


def verify():
    ctx.prec = 320
    assert sum(COLOR_WEAK) == sum(HYPERCHARGE) == 0
    for n in range(2346268, 2346315, 2):
        levels = charged_spectra(n)
        positive_quadratic_spline(signed_terms(levels, COLOR_WEAK))
        hyper = signed_terms(levels, HYPERCHARGE)
        if n not in SIGN_CHANGES:
            positive_quadratic_spline(hyper)
            continue
        signs = [heat(hyper, t) for t in (arb(1)/100, arb(1), arb(16))]
        assert signs[0] > 0 and signs[1] < 0
        if n == 2346294:
            assert signs[2] > 0
        else:
            assert signs[2] < 0
        print("翻号编号及 t=0.01、1、16 时的超荷差", n, [v.str(8) for v in signs])
    print("全热时间严格色弱次序 24 枚，超荷严格同向 22 枚，超荷翻号 2 枚")


if __name__ == "__main__":
    verify()
