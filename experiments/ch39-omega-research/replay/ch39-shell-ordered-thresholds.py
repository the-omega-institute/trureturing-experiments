"""在连续壳耦合下隔离各低本征值，认证九味运行中阈值的顺序。"""

from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import arb

model = run_path(str(Path(__file__).with_name("ch39-finite-shell-density-hessian.py")))
prior = model["model"]["prior"]
cells = 8
half_width = arb(1)/(200*cells)
analytic_radius = arb(1)/500


def check_shell(scale, far, zero, center):
    values = model["density_spectrum"](center, scale, zero, far)
    _, diagonal = model["density_kernel"](scale, zero, far)
    lower = min(x.lower() for x in diagonal)
    upper = max(x.upper() for x in diagonal)
    spread = upper-lower
    assert 0 < lower and upper < arb(".25")
    # 去掉 D 的标量中点，实参数移动时相邻有序根的间距至多损失 |δ| spread。
    gaps = [b-a-half_width*spread for a, b in zip(values[:9], values[1:10])]
    min_gap = min(x.lower() for x in gaps)
    assert min_gap > arb(".00029")
    # 任意实中心的复圆盘内，每个低根去标量后的移动半径至多为 R spread/2。
    assert analytic_radius*spread < min_gap
    displacement = half_width*upper
    low = [v+arb(0, displacement.upper()) for v in values[:9]]
    assert all(1 < v < 16 for v in low)
    assert all(v-displacement > 100000 for v in values[9:])
    return min_gap, [v.log()/2 for v in low]


def verify():
    options = [[g for n in range(len(c)+1) for g in combinations(c, n)]
               for c in ((632, 804), (632, 724, 804))]
    log_r = prior["r"].log()
    first_fermion = prior["tau"]-max(prior["fermion"])
    prefix = model["model"]["flow"]["prefix_time"]
    min_gap = arb(1)
    first_margin = arb(10)
    last_margin = arb(10)
    for cell in range(cells):
        center = (2*cell+1)*half_width
        bounds = {}
        for scale, choices in zip((37257, 78597), options):
            for far, zero in product(choices, range(35, 44)):
                gap, masses = check_shell(scale, far, zero, center)
                min_gap = min(min_gap, gap)
                bounds[scale, far, zero] = masses
        for small, large in product(*options):
            shift = (sum(bounds[78597, large, 35])-sum(bounds[37257, small, 35]))/9
            assert abs(shift) < arb(".002")
            for zero in range(35, 44):
                for scale, far, calibration in [(37257, small, shift), (78597, large, arb(0))]:
                    logs = bounds[scale, far, zero]
                    start = prior["tau"]-log_r+calibration
                    first_margin = min(first_margin, (start+logs[0]-prefix).lower())
                    last_margin = min(last_margin, (first_fermion-start-logs[-1]).lower())
    assert first_margin > arb(".435") and last_margin > arb("1.252")
    # 在每个复圆盘，低根距其实中心的移动小于 R/4，故 |Log(root)/2| < 2。
    ratio = half_width/analytic_radius
    remainder = 2*ratio**65/(1-ratio)
    assert remainder < arb("5e-33")
    print("整个耦合窗的相邻平方质量间距下界", min_gap)
    print("首个标量在公共运行前缀后的间距下界", first_margin)
    print("末个标量与首个费米阈值的间距下界", last_margin)
    print("每个低对数质量在每格中点的六十四阶 Taylor 余项上界", remainder)


if __name__ == "__main__":
    verify()
