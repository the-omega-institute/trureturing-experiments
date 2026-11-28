"""从十九站几何边相位恢复对角磁通，复算最小 Maxwell 作用与四维指标。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import acb, ctx

graph = run_path(str(Path(__file__).with_name("ch39-bare-color-fermion.py")))["graph"]


def verify():
    ctx.prec = 256
    geo, soft = graph["geo"], graph["soft"]
    pole = soft["pole"]
    p, x, y = (geo["sites"][i] for i in (pole, 0, 2))
    radius = geo["dot"](p, p)
    real = radius * (radius + geo["dot"](p, x) + geo["dot"](x, y) + geo["dot"](y, p))
    imag_square = radius * geo["det"](p, x, y)**2
    assert Fraction(4*real**2, real**2 + imag_square) == Fraction(6342348, 1588291)
    entries = [(m, n, m*n, m*m + n*n) for m in range(-3,5) for n in (1-m,)]
    assert all(e == 1-2*index and index % 2 == 0 for m,n,index,e in entries)
    print("两球等面积时的通量、单位荷指标和归一能量", entries)

    for number in (1, 14, 2346292):
        height = acb.zeta_zero(number).imag
        phases = geo["phases"](height)
        lap = graph["laplacian"](1,height)
        delta = (23/graph["arb"](25))*graph["arb"](2)**-20 / (
            height**2 + soft["point"]["study"]["offset"])
        for i,j,d,native in geo["edges"]:
            spoke = pole in (i,j)
            tuned = spoke and (i in soft["star"]["orbit"] or j in soft["star"]["orbit"])
            weight = 1-delta if tuned else 1
            unit = acb(1) if spoke else geo["unit"](i,j)
            extra = acb(1) if spoke else (-1 if d == 200 else 1)*phases.get(d,1)
            raw = -lap[i,j]/weight
            assert abs(raw - unit*extra).upper() < graph["arb"]("1e-45")
            assert abs((acb(1) if spoke else native*phases.get(d,1)) - raw).upper() < graph["arb"]("1e-45")
        print("扣除已知钟与弦长符号后核验的零点及边数", number, len(geo["edges"]))


if __name__ == "__main__":
    verify()
