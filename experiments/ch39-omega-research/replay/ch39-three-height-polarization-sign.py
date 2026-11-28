"""同三高度的同向规范流极化组合如何区分十九站谱与十六重谱。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
three = run_path(str(ROOT / "ch39-three-height-heavy-dirac-trace.py"))
polarization = run_path(str(ROOT / "ch39-spacelike-four-height-polarization.py"))


def subtracted_kernel(mass_squared, momentum_squared):
    # 精确积分 z log(1+p z/M)。p=0 已由减除规约固定。
    d = 1 + 4 * mass_squared / momentum_squared
    inv_root = 1 / d.sqrt()
    j = inv_root * inv_root.atanh()
    return (d * (1 - d / 3) * j + d / 3 - arb(8) / 9) / 2


def verify():
    ctx.prec = 320
    barrier = polarization["barrier"]
    graph = barrier["order"]["graph"]
    heights, boundary, _, _, beta = three["three_height_weights"](graph)
    coefficients = [a - 2 * b for a, b in zip(three["A"], three["B"])]
    assert sum(coefficients) == 0
    assert three["trace_polynomial"](graph, ()) == (4290, -180, 18)
    slopes = [[arb(0), arb(0)] for _ in range(2)]
    increments = [[arb(0), arb(0), arb(0), arb(0)] for _ in range(2)]
    curvature = [arb(0), arb(0)]
    total = 0
    for charge, coeff in zip(three["CHARGES"], coefficients):
        terms = []
        for height, weight in zip(heights, beta):
            matrix = graph["laplacian"](charge, height)
            eigenvalues = matrix.eig(algorithm="rump")
            assert all(x.imag.contains(0) for x in eigenvalues)
            full = [x.real for x in eigenvalues]
            heavy = graph["high_squares"](matrix, boundary)
            assert len(full) == 19 and len(heavy) == 16
            terms.extend((x, weight if coeff > 0 else -weight) for x in full)
            for model, (values, result) in enumerate(zip((full, heavy), slopes)):
                for mass_squared in values:
                    assert mass_squared > 0
                    for p in (1, 2, 3):
                        increments[model][p] -= coeff * weight * subtracted_kernel(mass_squared, arb(p))
                    # [1/100,1/20] 上的有界固有时曲率混合导数，已除去 1/(6π)。
                    band = (-mass_squared / 100).exp() * (-(-mass_squared / 25).expm1())
                    curvature[model] -= coeff * weight * band / mass_squared
                    result[0] -= coeff * weight / (30 * mass_squared)
                    result[1] -= coeff * weight * polarization["slope_kernel"](mass_squared, arb(1))
        total += barrier["positive_half"](terms, arb(11), arb(1) / 50)
        total += barrier["positive_half"]([(-x, -w) for x, w in terms], arb(-11), arb(1) / 50)
    assert total == 285
    assert arb("-.000485287") < curvature[0] < arb("-.000485285")
    assert arb(".03712043") < curvature[1] < arb(".03712044")
    print("有限固有时带上的归一化混合曲率导数", *(x.str(14) for x in curvature))
    full, heavy = slopes
    assert arb("-.086304") < full[0] < full[1] < arb("-.064590")
    assert arb(".0027751") < heavy[1] < heavy[0] < arb(".0028134")
    assert arb("-.074625516") < increments[0][1] < arb("-.074625515")
    assert arb(".0027942173") < increments[1][1] < arb(".0027942174")
    print("十九站半区间证书", total, "两种谱的有限动量增量", *(row[1].str(12) for row in increments))
    second_differences = []
    for model, row in enumerate(increments):
        diff2 = row[2] - 2 * row[1] + row[0]
        diff3 = row[3] - 3 * row[2] + 3 * row[1] - row[0]
        sign = 1 if model == 0 else -1
        assert sign * diff2 > 0 and sign * diff3 < 0
        second_differences.append(diff2)
        print("二、三阶等距动量差", diff2.str(12), diff3.str(12))
    sharp_error = (second_differences[0] - second_differences[1]) / 8
    assert arb(".0022078") < sharp_error < arb(".0022079")
    for name, result in zip(("十九站", "十六重"), slopes):
        print(name, "零与单位动量平方斜率", *(x.str(14) for x in result))


if __name__ == "__main__":
    verify()
