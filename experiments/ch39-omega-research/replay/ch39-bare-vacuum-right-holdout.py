"""复核右侧两组事前符号预报，隔离十六重谱两个不同的响应零点。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

band = run_path(str(Path(__file__).with_name("ch39-bare-vacuum-curvature-band.py")))


def crossing(terms, lo, hi):
    # 中段严格递减，两侧的整段符号覆盖热迹的全部零点。
    a, b = arb(15) / 1000, arb(2) / 100
    derivative = [(mass, -weight * mass) for mass, weight in terms]
    cover = (band["heat_sign"](terms, lo, a, 1),
             band["heat_sign"](derivative, a, b, -1),
             band["heat_sign"](terms, b, hi, -1))
    for t, sign in (("0.0173383371719", 1), ("0.0173383371721", -1)):
        assert sign * sum(w * (-m * arb(t)).exp() for m, w in terms) > 0
    print("位移 +2 十六重热迹唯一零点在 (0.0173383371719, 0.0173383371721)，分段数", cover)

    for component, name, left, right in (
            (1, "负真空三差", "169.80402", "169.80404"),
            (0, "曲率二差", "170.30220", "170.30222")):
        lower = band["mass_differences"](terms, arb(left))[component]
        upper = band["mass_differences"](terms, arb(right))[component]
        assert lower < 0 < upper
        print(name, "唯一零点的区间端点和读数", left, right, lower.str(7), upper.str(7))


def verify():
    ctx.prec = 320
    lo, hi = arb(1) / 100, arb(1) / 20
    for shift in (2, 3):
        nineteen, sixteen = band["spectral_terms"](shift)
        n = band["heat_sign"](nineteen, lo, hi, -1)
        print("位移、十九站整段负、覆盖段数、比值下确界", shift, n,
              band["zero_mass_ratio"](nineteen).str(12))
        if shift == 2:
            crossing(sixteen, lo, hi)
        else:
            n = band["heat_sign"](sixteen, lo, hi, 1)
            print("位移、十六重整段正、覆盖段数、比值下确界", shift, n,
                  band["zero_mass_ratio"](sixteen).str(12))


if __name__ == "__main__":
    verify()
