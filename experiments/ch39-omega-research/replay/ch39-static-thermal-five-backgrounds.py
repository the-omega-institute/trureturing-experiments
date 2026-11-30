"""用同一站点的固定势、五个指针水平和联合热平衡选择五窗正背景。"""
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, ctx

readout = run_path(str(Path(__file__).with_name("ch39-free-shell-zero-labels.py")))
cover = readout["cover"]
geometry = cover["geometry"]
heights = (36, 96, 170, 104, 53)
thresholds = (95912, 128362, 152436, 206333)
beta = 3


def pressure(matrix):
    levels, _, g, rate = readout["spectral_witness"](matrix)
    assert g < arb(".01")
    # 取极分解的酉因子，按 Weyl 界同时控制每个本征值和每粒子压强。
    error = rate + g*(cover["row_bound"](matrix) + max(abs(x) for x in levels))
    lowest = min(levels)
    value = -lowest + sum((-beta*(x-lowest)).exp() for x in levels).log()/beta
    return value + arb(0, error)


def occupancy_slope(grid):
    mat = geometry["normalized"](grid[0], 35, grid[1])
    rest = range(9, mat.nrows())
    high = cover["block"](mat, rest, rest)
    assert geometry["finite"]["negative_inertia"](high, [1]*len(rest), 160000) == 0
    B = cover["absolute"](cover["block"](mat, range(9), rest))
    c = cover["row_bound"](B * cover["absolute"](high.inv()) * B.transpose())
    change = acb_mat(9, len(rest))
    for i, j in geometry["clock_links"](grid):
        change[i, j-9] = abs(mat[i, j])
    speed = (cover["row_bound"](change)*cover["row_bound"](change.transpose())).sqrt()
    # 加偏势 v 后低簇在 [-1/2,19]，高簇不低于 160000。
    norm_y = (c/160000).sqrt()/(1-arb(19)/160000)
    low_derivative = arb(8).sqrt() + 2*speed*19*norm_y/160000
    high_weight = (mat.nrows()-9)*(-arb(beta)*(160000-19)).exp()
    return beta*(low_derivative + speed*high_weight) + 2*speed/(160000-19)


def verify():
    geometry["study"]["source"]["native"]["refresh_geometry"]()
    ctx.prec = 160
    grids = geometry["six"]["grids"]
    meshes = grids(37257, (632, 804)) + grids(78597, (632, 724, 804))
    scores = []
    slopes = []
    for grid in meshes:
        slope = occupancy_slope(grid)
        slopes.append(slope)
        for position, h in enumerate(heights):
            mat = geometry["normalized"](grid[0], h, grid[1])
            values = []
            for level in range(5):
                shifted = acb_mat(mat)
                shifted[4, 4] += arb(2-level)/4
                values.append(pressure(shifted))
            for j, target in enumerate(thresholds):
                excess = 4*(values[j+1]-values[j]) - arb(target)/10**6
                directed = excess if position > j else -excess
                scores.append((directed - slope/50000)/4)
    gap = min(scores)
    wrong = 4*(-beta*16000*gap).exp()
    assert max(slopes) < 9 and gap > arb(".00014") and wrong < arb(".005")
    print("五窗整窗的占据斜率上界、相邻自由能差下界、16000 份联合热态错配上界",
          max(slopes).str(10), gap.str(11), wrong.str(11))


if __name__ == "__main__":
    verify()
