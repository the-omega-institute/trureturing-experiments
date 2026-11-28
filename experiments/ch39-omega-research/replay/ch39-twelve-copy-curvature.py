"""五个有限阶闭路的正标记读数、最少十二份物质及有限质量改动的曲率差。"""
from fractions import Fraction
from math import lcm
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
source = run_path(str(ROOT / "ch39-shell-casimir-mass-source.py"))
three = run_path(str(ROOT / "ch39-three-height-heavy-dirac-trace.py"))
graph = run_path(str(ROOT / "ch39-three-ray-chiral-boundary.py"))


def marked(q, law):
    # 干涉后进入差端口的概率，精确使用 1,√3 两个有理坐标。
    values = [source["TRACE"][(q*k) % 12] for k in law]
    assert sum(p*b for p, (_, b) in zip(law.values(), values)) == 0
    return sum(p*(2-a)/4 for p, (a, _) in zip(law.values(), values))


def einstein_kernel(m):
    # 不含公共系数的单模 Einstein 读数；固有时带 [1/100,1/20]。
    low, high = -m/100, -m/20
    return 100*low.exp()-20*high.exp()+m*(low.ei()-high.ei())


def verify():
    ctx.prec = 320
    positive = {1: Fraction(4, 9), 3: Fraction(1, 9), 5: Fraction(4, 9)}
    reference = {0: Fraction(1, 12), 4: Fraction(2, 3), 6: Fraction(1, 4)}
    charges = three["CHARGES"]
    prob_plus = [marked(q,positive) for q in charges]
    prob_minus = [marked(q,reference) for q in charges]
    delta = [p-s for p, s in zip(prob_plus, prob_minus)]
    assert lcm(*(d.denominator for d in delta)) == 12
    counts_plus = [int(12*p) for p in prob_plus]
    counts_minus = [int(12*p) for p in prob_minus]
    assert counts_plus == [6,8,4,6,12] and counts_minus == [9,6,6,3,0]
    assert all(12*p == n for p, n in zip(prob_plus+prob_minus,counts_plus+counts_minus))
    heights, boundary, _, _, beta = three["three_height_weights"](graph)
    output = [arb(0), arb(0)]
    for r, (charge, dimension) in enumerate(zip(charges, (6,3,3,2,1))):
        for height, weight in zip(heights, beta):
            matrix = graph["laplacian"](charge, height)
            reduced = graph["high_squares"](matrix, boundary)
            ev = matrix.eig(algorithm="rump")
            assert all(z.imag.contains(0) for z in ev)
            for model, levels in enumerate(([z.real for z in ev], reduced)):
                for m in levels:
                    contrast = einstein_kernel(m)-2*einstein_kernel(m+1)+einstein_kernel(m+2)
                    output[model] += weight * dimension * (counts_plus[r]-counts_minus[r])*contrast/6
    assert arb("-.000466637138") < output[0] < arb("-.000466637137")
    assert arb(".035986639272") < output[1] < arb(".035986639274")
    print("十二份中的正、参照标记数", counts_plus, counts_minus)
    print("两组有限质量改动的归一曲率差", *(x.str(14) for x in output))


if __name__ == "__main__":
    verify()
