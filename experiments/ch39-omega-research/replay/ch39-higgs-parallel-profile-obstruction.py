"""保持原星图平行轮廓的任意正质量修正，其二十四高度共同精度。"""

from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

full = run_path(str(Path(__file__).with_name("ch39-dirac-star-full-higgs.py")))
star = full["star"]


def verify():
    ctx.prec = 256
    lower, gauge_lower, upper, finite_upper_end = {}, {}, {}, {}
    ones = acb_mat([[1] for _ in range(19)])
    stiffness = 10**8
    for z in range(2346268, 2346315, 2):
        h = acb.zeta_zero(z).imag
        kernel = star["graph"]["laplacian"](3, h)
        relay = star["star"](h)
        lo, hi = full["lowest_two"](kernel)
        lower[z] = lo[0].union(hi)
        gauge_lower[z] = full["lowest_two"](kernel+36*relay)[0][0]
        vector = kernel*ones
        ray = sum(vector.entries()).real/19
        variance = sum(abs(v-ray)**2 for v in vector.entries())/19
        upper[z] = ray
        margin = stiffness*(1-arb("1e-6"))-ray
        assert margin > 0
        finite_upper_end[z] = ray - variance/margin
    assert all(lower[2346274] > lower[z] for z in lower if z != 2346274)
    assert all(upper[2346270] < upper[z] for z in upper if z != 2346270)
    necessary = (max(lower.values())-min(upper.values()))/2
    sufficient = (max(lower.values())-min(finite_upper_end.values()))/2
    after_gauge = (max(gauge_lower.values())-min(upper.values()))/2
    print("任意保持平行轮廓的正修正、有限星图可达的最优误差包围",
          necessary.lower().str(12), sufficient.upper().str(12))
    print("已安装规范配平辐边时再加任意上述正修正的误差下界", after_gauge.str(12))
    assert necessary > arb(".80602") and sufficient < arb(".80603")
    assert after_gauge > arb("1.06884")


if __name__ == "__main__":
    verify()
