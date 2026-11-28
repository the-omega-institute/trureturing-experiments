"""同三高度的同向规范流极化组合如何区分十九站谱与十六重谱。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
three = run_path(str(ROOT / "ch39-three-height-heavy-dirac-trace.py"))
polarization = run_path(str(ROOT / "ch39-spacelike-four-height-polarization.py"))


def verify():
    ctx.prec = 320
    barrier = polarization["barrier"]
    graph = barrier["order"]["graph"]
    heights, boundary, _, _, beta = three["three_height_weights"](graph)
    coefficients = [a - 2 * b for a, b in zip(three["A"], three["B"])]
    assert sum(coefficients) == 0
    assert three["trace_polynomial"](graph, ()) == (4290, -180, 18)
    slopes = [[arb(0), arb(0)] for _ in range(2)]
    increments = [arb(0), arb(0)]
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
                    d = 1 + 4 * mass_squared
                    inv_root = 1 / d.sqrt()
                    j = inv_root * inv_root.atanh()
                    unit_polarization = (d * (1 - d / 3) * j + d / 3 - arb(8) / 9) / 2
                    increments[model] -= coeff * weight * unit_polarization
                    result[0] -= coeff * weight / (30 * mass_squared)
                    result[1] -= coeff * weight * polarization["slope_kernel"](mass_squared, arb(1))
        total += barrier["positive_half"](terms, arb(11), arb(1) / 50)
        total += barrier["positive_half"]([(-x, -w) for x, w in terms], arb(-11), arb(1) / 50)
    assert total == 285
    full, heavy = slopes
    assert arb("-.086304") < full[0] < full[1] < arb("-.064590")
    assert arb(".0027751") < heavy[1] < heavy[0] < arb(".0028134")
    assert arb("-.074625516") < increments[0] < arb("-.074625515")
    assert arb(".0027942173") < increments[1] < arb(".0027942174")
    print("十九站半区间证书", total, "两种谱的有限动量增量", *(x.str(12) for x in increments))
    for name, result in zip(("十九站", "十六重"), slopes):
        print(name, "零与单位动量平方斜率", *(x.str(14) for x in result))


if __name__ == "__main__":
    verify()
