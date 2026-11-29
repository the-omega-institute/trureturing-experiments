"""连续时间、三维有限周期格的规范化谱权及极点平方质量方差下界。"""

from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb

finite = run_path(str(Path(__file__).with_name("ch39-shell-momentum-all-volumes.py")))
model = finite["previous"]["model"]


def mixed_moment_floor(scale, zero, far):
    a, _ = model["density_kernel"](scale, zero, far)
    assert model["density_spectrum"](arb(0), scale, zero, far)[0] > 1
    size = a.nrows()
    lower = acb_mat(size, size)
    for i in range(size):
        # 单个实探针的自由位置方差，乘另一复场两个实分量的方差和。
        h = a[i, i].real
        lower[i, i] = 1/(2*((h+6)*(h+10)).sqrt())
    return finite["low_energy_bound"](lower, a, arb("3e-6")/16), size


def verify():
    options = finite["previous"]["prior"]["options"]
    results = [mixed_moment_floor(scale, zero, far) for scale, grids in zip((37257, 78597), options)
               for far, zero in product(grids, range(35, 44))]
    assert len(results) == 108
    moment = min(value for value, _ in results)
    sites = max(size for _, size in results)
    # λ 乘空间体积不超过 10⁻⁵ 时，用自由试探基态与一个截断四次矩比较。
    infidelity = sites*arb("1e-5")/(4*arb(5).sqrt())
    retained = 1-arb(9)/36-36*infidelity.sqrt()
    assert retained > arb(".5") and moment*retained > arb(".007")
    print("108个核的自由混合矩共同下界", moment.str(12))
    print("空间体积乘耦合不超过 10⁻⁵ 时保留的比例及谱方差除以耦合平方的下界",
          retained.str(10), (moment*retained).str(10))


if __name__ == "__main__":
    verify()
