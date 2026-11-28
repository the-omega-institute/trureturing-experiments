"""在纯色通量探针上比较有限壳行列式下界与四维物质零模。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

bare = run_path(str(Path(__file__).with_name("ch39-bare-color-fermion.py")))
graph = bare["graph"]
profiles = (*bare["profiles"], (-8, 4, 4), (-6, 1, 5))


def verify():
    ctx.prec = 256
    geo, soft = graph["geo"], graph["soft"]
    pole = soft["pole"]
    sites = geo["sites"]
    p, x, y = sites[pole], sites[0], sites[2]
    radius = geo["dot"](p, p)
    real = radius * (radius + geo["dot"](p,x) + geo["dot"](x,y) + geo["dot"](y,p))
    imag_square = radius * geo["det"](p,x,y)**2
    trace_square = Fraction(4*real**2, real**2 + imag_square)
    assert trace_square == Fraction(6342348, 1588291)
    spokes = [(i,j) for i,j,_,_ in geo["edges"] if pole in (i,j)]
    assert len(spokes) == 18 and len(soft["star"]["orbit"]) == 3
    assert soft["point"]["study"]["offset"] > 30
    [(length, z)] = [(d, z) for i,j,d,z in geo["edges"] if (i,j) == (0,2)]
    assert length == 32
    charges = sorted({abs(k) for row in profiles for k in row})
    assert charges == [1, 2, 4, 5, 6, 8, 9]
    # 三条软辐边的权各大于 1/2，生成树加一条弦给出一个正的十九阶主项。
    delta = arb(1)/5000
    assert all(abs(1-z**q)**2 / 8 > delta for q in charges)
    for zero in acb.zeta_zeros(1, 14):
        for q in charges:
            d = graph["laplacian"](q, zero.imag).det()
            assert d.imag.contains(0) and d.real > delta
    four_dimensional = [2*sum(k*k for k in row) for row in profiles]
    assert four_dimensional == [48, 244, 192, 124]
    print("闭路迹的平方、单荷壳行列式统一下界", trace_square, delta.str(6))
    print("十四枚实际零点复核的行列式数、四种色型的 Higgs 消失阶",
          14*len(charges), four_dimensional)
    for heavier, weight in zip(four_dimensional[1:],
                               (Fraction(3,49), Fraction(1,12), Fraction(3,19)), strict=True):
        assert (1-weight)*four_dimensional[0] + weight*heavier == 60


if __name__ == "__main__":
    verify()
