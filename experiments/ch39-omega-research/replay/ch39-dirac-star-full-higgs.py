"""恢复全壳荷三动能后，包围规范配平处的最低 Higgs 平方质量。"""

from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

star = run_path(str(Path(__file__).with_name("ch39-dirac-star-higgs-profile.py")))


def lowest_two(matrix):
    values = matrix.eig(multiple=True)
    assert all(v.imag.contains(0) and v.real > 0 for v in values)
    return sorted((v.real.lower() for v in values))[:2], min(v.real.upper() for v in values)


def verify():
    ctx.prec = 256
    lower, upper = star["weak"]["phases"]["bounding_matrices"](3)
    bottom, _ = lowest_two(lower+36*star["star"](lower=True))
    _, top = lowest_two(upper+72*star["star"]())
    assert bottom[0] > arb("1.29394") and top < arb("3.71308") and bottom[1] > arb("41.7612")
    print("全相位最低平方质量上下界与第二平方质量下界", bottom[0].str(12), top.str(12), bottom[1].str(12))
    readings = []
    # 两枚均单独调到其规范根。端点由原三线读数复核。
    for z, lo, hi in ((2346268, "12.65322", "12.65327"), (2346270, "12.74558", "12.74562")):
        h = acb.zeta_zero(z).imag
        relay = star["star"](h)
        charges, weights = star["dirac"]["ledger"]["CHARGES"], star["dirac"]["weights"]
        fermions = [(w, star["graph"]["laplacian"](q, h)) for q, w in zip(charges, weights)]
        lo, hi = arb(lo), arb(hi)
        assert star["residual"](fermions, relay, lo) > 0 and star["residual"](fermions, relay, hi) < 0
        higgs = star["graph"]["laplacian"](3, h)
        bottom, _ = lowest_two(higgs+4*lo*relay)
        _, top = lowest_two(higgs+4*hi*relay)
        readings.append(bottom[0].union(top))
        print("单独规范配平的实际高度、最低希格斯平方质量", z, readings[-1].str(12))
    mismatch = abs(readings[0]-readings[1])/2
    print("共用一个加性质量反项后的最坏误差下界", mismatch.lower().str(12))
    assert mismatch > arb(".27077")


if __name__ == "__main__":
    verify()
