"""连续时间有限空间格上最低可见极点的位置、谱权和九高度排序。"""

from pathlib import Path
from runpy import run_path

from flint import arb

canonical = run_path(str(Path(__file__).with_name("ch39-shell-canonical-pole-variance.py")))
model = canonical["model"]
options = canonical["finite"]["previous"]["prior"]["options"]


def verify():
    # 空间边长均至少为二，故体积至少为八。
    volume_coupling = arb(1)/5000
    coupling = volume_coupling/8
    heights = {}
    weights = []
    gaps = []
    for zero in range(35, 44):
        bounds = []
        for scale, grids in zip((37257, 78597), options):
            for far in grids:
                a, _ = model["density_kernel"](scale, zero, far)
                vals = model["density_spectrum"](arb(0), scale, zero, far)
                first, second = vals[0].sqrt(), vals[1].sqrt()
                assert 1 < first < second
                delta = a.nrows()*volume_coupling/(4*arb(5).sqrt())
                lower = first-delta
                next_lower = min(second, 3*first)-delta
                # 探针的谱权一阶平方能量矩与条件高斯位置矩界。
                mean_square = vals[0]+coupling/(2*arb(5).sqrt())
                upper = mean_square.sqrt()
                assert lower > 0 and upper < next_lower
                weights.append(1-(mean_square-lower**2)/(next_lower**2-lower**2))
                gaps.append(next_lower-upper)
                bounds.append(lower.union(upper))
        heights[zero] = min(v.lower() for v in bounds).union(max(v.upper() for v in bounds))
    order = sorted(heights, key=lambda z: float(heights[z].mid()))
    separation = min((heights[b].lower()-heights[a].upper()).lower() for a,b in zip(order, order[1:]))
    assert order == [39, 40, 36, 38, 42, 43, 41, 37, 35]
    assert separation > arb(".00307") and min(gaps) > arb(".0687")
    assert min(weights) > arb(".9865")
    print("最低可见极点的激发能从小到大的零点编号", order)
    print("九高度窗口间距、第二种激发能的间距、极点归一化谱权下界",
          separation.str(10), min(gaps).str(10), min(weights).str(10))
    for z in order:
        print(z, heights[z].lower().str(10), heights[z].upper().str(10))


if __name__ == "__main__":
    verify()
