"""整塔色权、跨网格裸质量迹与两个质量矩的逐端点实现。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb

native = run_path(str(Path(__file__).with_name("ch39-native-color-masses.py")))
six = native["six"]


def rank_one_contact(small, large, data, means, linear, constant):
    dimension = {g: len(data[g, 36]) + 1 for g in small + large}

    def bare(g, k):
        return dimension[g]*k + linear[g]/2

    def floor_moment(g, k):
        return dimension[g]*k**2 + linear[g]*k + constant[g]

    # 对所有实 k 的下界。第一段是开口向下的二次式，第二段为递增直线。
    lower = arb("20.586021")
    switch = arb("233025.64")
    a, b, c = (37257, (804,)), (78597, (632,)), (78597, (804,))
    def gap(x, k):
        return floor_moment(b, k) - floor_moment(x, k) - 2*lower*bare(x, k)/dimension[x]

    assert bare(a, arb(94392)) < 0
    assert dimension[b] < dimension[a] and gap(a, arb(94392)) > 0 and gap(a, switch) > 0
    assert dimension[b] == dimension[c] and linear[b] - linear[c] > 2*lower
    assert gap(c, switch) > 0

    k, l = arb(233026), arb(861467208096)
    normalized = six["spectrum"].__globals__["normalized_stiffness"]
    inertia = six["spectrum"].__globals__["finite"]["negative_inertia"]
    completed = {}
    ratios = []
    for g in small + large:
        d = dimension[g]
        matrix = normalized(g[0], 36, g[1]) / means[g]
        green = matrix.inv()
        # 九站支撑对任何方向的上界；坐标 9 给出同一重站的充分条件。
        light = acb_mat([[green[i, j] for j in range(9)] for i in range(9)])
        assert inertia(light, [1]*9, 1/arb("2.313")) == 0
        assert data[g, 36][8] < means[g]*arb("2.313")
        contact = green[9, 9]
        assert contact.imag.contains(0) and 0 < contact.real < 1/arb(216000)
        mass = bare(g, k)
        norm_squared = d*(l - floor_moment(g, k))/2
        assert mass > 0 and 0 < norm_squared < arb("20.58603")*mass
        assert mass - norm_squared*contact.real > 0
        ratios.append(norm_squared/mass)

        extended = acb_mat(d, d)
        for i in range(d-1):
            for j in range(d-1):
                extended[i, j] = matrix[i, j]
        extended[d-1, d-1] = mass
        extended[9, d-1] = extended[d-1, 9] = norm_squared.sqrt()
        square = extended*extended
        completed[g] = (sum(extended[i, i].real for i in range(d))/d,
                        sum(square[i, i].real for i in range(d))/d)
    assert max(ratios) > lower
    print("单模接触的最优最大混合强度下界与重站构造上界", lower.str(9), max(ratios).str(14))
    return completed


def endpoint_modes(small, large, data, means, signed_moments):
    # 全部质量平方除以本端标定量，故 A、B 两端可用同一对矩常数。
    linear = {}
    constant = {}
    without_modes = {}
    completed = {}
    for grid in small + large:
        mean = means[grid]
        old = [v / mean for v in data[grid, 35]]
        levels = [v / mean for v in data[grid, 36]]
        first = sum(v*v.log() for v in levels) - sum(v*v.log() for v in old)
        square_sum = sum(v*v for v in levels)
        second = square_sum - sum(v*v for v in old)
        trace = sum(levels)
        without_modes[grid] = (trace/len(levels) - first, square_sum/len(levels) - second)

        # 一个自由裸值时，二阶矩减去目标等于 d*k² + linear*k + constant。
        dim = len(levels) + 1
        offset = dim*first - trace
        linear[grid] = 2*offset
        constant[grid] = (square_sum + offset**2)/dim - second

        # 两个裸值的和与平方和。严格不等式保证两根实且均为正。
        dim = len(levels) + 2
        bare_sum = dim*(10**6 + first) - trace
        bare_squares = dim*(25*10**12 + second) - square_sum
        assert bare_sum > 0 and bare_sum**2/2 < bare_squares < bare_sum**2
        difference = (2*bare_squares - bare_sum**2).sqrt()
        masses = [(bare_sum - difference)/2, (bare_sum + difference)/2]
        assert 0 < masses[0] < masses[1]
        extended = levels + masses
        completed[grid] = (sum(extended)/dim, sum(v*v for v in extended)/dim)

    base, far632, far804 = (37257, ()), (37257, (632,)), (37257, (804,))
    # 若任一小网格没有裸模，它独自固定两个常数。切换 632 类的网格
    # 在零裸模与单裸模两种选择下均无法沿用这对常数。
    for grid in small:
        partner = grid[0], tuple(sorted(set(grid[1]) ^ {632}))
        k, l = without_modes[grid]
        assert not (without_modes[partner][0] - k).contains(0)
        dim = len(data[partner, 36]) + 1
        assert not (dim*k*k + linear[partner]*k + constant[partner] - l).contains(0)
    for other, lower in ((far632, 97719), (far804, 98527)):
        slope = linear[base] - linear[other]
        assert not slope.contains(0)
        required = (constant[other] - constant[base]) / slope
        assert lower < required < lower + 1
        print("单裸模所需共同一阶常数", other[1], required.str(14))

    def squares(grid, height):
        return sum(v*v for v in data[grid, height])

    coupled = rank_one_contact(small, large, data, means, linear, constant)
    for a, b in product(small, large):
        scale = means[b]/means[a]
        # 从原四行直接求目标，核验每对网格的两个带号矩。
        target_first = signed_moments[a[1], b[1]]
        target_second = (scale**2 * (squares(a, 36) - squares(a, 35))
                         - (squares(b, 36) - squares(b, 35)))
        for realization in (completed, coupled):
            for index, target in enumerate((target_first, target_second)):
                residual = (means[b]**(index+1)*(realization[a][index] - realization[b][index])
                            - target)
                assert residual.contains(0) and abs(residual) < arb("1e-150")
    print("两个解耦模与一个重站接触模分别配平两个质量矩的网格对数", len(small)*len(large))


def verify():
    native["refresh_geometry"]()
    small = six["grids"](37257,(632,804))
    large = six["grids"](78597,(632,724,804))
    data = {(g,h):six["spectrum"](g[0],h,g[1]) for g,h in product(small+large,(35,36))}
    means = {g:(sum(v.log() for v in data[g,35][:9])/9).exp() for g in small+large}
    signed_moments, intercepts, slopes = {}, {}, {}
    for a,b in product(small,large):
        scale = means[b]/means[a]
        rows = [[scale*v for v in data[a,h]] for h in (35,36)]
        rows.extend([data[b,36],data[b,35]])
        assert [len(row) for row in rows] == [43,43,37,37]
        traces = [sum(row) for row in rows]
        assert (traces[0]-traces[1]).contains(0) and (traces[2]-traces[3]).contains(0)
        pair = a[1],b[1]
        signed_moments[pair] = -sum(sign*sum(v*v.log() for v in row)
                                    for sign,row in zip((1,-1,1,-1),rows))
        intercepts[pair] = (traces[1]-traces[2])/6
        slopes[pair] = (37*traces[1]-43*traces[2])/6
    positive = ((632,), (724,804))
    negative = ((804,), (632,))
    assert signed_moments[positive] > arb("1.2544e-7")
    assert signed_moments[negative] < -arb("2.2830e-6")
    intercept_gap = intercepts[negative]-intercepts[positive]
    slope_gap = slopes[negative]-slopes[positive]
    assert intercept_gap > arb("31.2357") and slope_gap > arb("1155.72")
    assert sum(m > 0 for m in signed_moments.values()) == 7
    assert sum(m < 0 for m in signed_moments.values()) == 25
    same_large = ((632,804), (724,804))
    assert signed_moments[same_large] < 0
    assert intercepts[same_large]-intercepts[positive] > arb("1.5142e-5")
    print("全动量所需带号平方质量迹的两例", signed_moments[positive].str(12),
          signed_moments[negative].str(12))
    print("裸平均平方质量的互斥间距，常数项与 1/n 项",intercept_gap.str(12),slope_gap.str(12))
    print("固定大壳网格的两次反向要求，常数项",
          (intercepts[same_large]-intercepts[positive]).str(12))
    endpoint_modes(small, large, data, means, signed_moments)


if __name__ == "__main__":
    verify()
