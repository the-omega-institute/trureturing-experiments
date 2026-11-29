"""用高斯矩控制完整静态阈值展开的三阶余项及两枚零点的有限区间符号。"""

from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb

curvature = run_path(str(Path(__file__).with_name("ch39-shell-connected-threshold-curvature.py")))
model = curvature["model"]


def verify():
    moment = arb(".324")
    endpoint = arb(".01")
    for scale, grids in zip((37257, 78597), curvature["options"]):
        for grid, zero in product(grids, range(35, 44)):
            a, diagonal = model["density_kernel"](scale, zero, grid)
            g = a.inv()
            assert all(d < arb(".25") for d in diagonal)
            assert sum(g[i, i].real*d for i, d in enumerate(diagonal)) < moment
            k = curvature["second"]["second_order"](scale, zero, grid)
            assert k.trace().real < 2
            assert max(sum(abs(k[i, j]) for j in range(k.ncols())) for i in range(k.nrows())) < arb(".042")
    # 白化的未归一化协方差分子与配分函数的矩余项。
    u = endpoint*moment
    poly = 1+3*u+14*u**2
    relative = moment**3*(3*6+14*2+84*u+24*poly+6)/(1-2*u)
    assert relative < arb("2.7")

    # 用算子序比较有序本征值，并将相对误差转到九层对数。
    ratio = relative/(1-endpoint**2*arb(".042"))
    log_error = arb(9)/2*ratio/(1-ratio*endpoint**3)
    drift = arb(".25")+endpoint*arb(".042")
    distance = 2-endpoint*drift
    projection = 10*drift/(2*distance)
    inverse = drift/(1-endpoint**2*arb(".042"))
    per_shell = log_error+projection+inverse
    assert per_shell < 15
    four_terms = 4*per_shell
    for z, leading, cutoff in [(38, "1.75e-9", "2.9e-11"), (43, "2.67e-10", "4.4e-12")]:
        assert arb(leading)-four_terms*arb(cutoff) > 0
        print(z, "二阶符号覆盖正耦合至", cutoff, flush=True)
    print("白化逆协方差和单壳九层对数质量的三阶余项系数上界", relative, per_shell)


if __name__ == "__main__":
    verify()
