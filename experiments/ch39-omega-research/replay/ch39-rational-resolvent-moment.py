"""固定有理高斯质量梯级，从有限壳核预报对角质量迹所需的变号与排序。"""
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

tower = run_path(str(Path(__file__).with_name("ch39-whole-tower-trace.py")))
six = tower["six"]
weights = [(arb(2)**j, arb(693147)/1000000 * arb(4)**j) for j in range(-12, 25)]


def readouts(row):
    entropy = sum(v*v.log() for v in row)
    gaussian = sum(w*sum(1/(v+q) for v in row) for q, w in weights)
    return entropy, gaussian


def verify():
    tower["native"]["refresh_geometry"]()
    small = six["grids"](37257, (632, 804))
    large = six["grids"](78597, (632, 724, 804))
    by_grid, units, second_residual, doublet = {}, {}, {}, {}
    for g in small + large:
        source = six["spectrum"](g[0], 35, g[1])
        units[g] = (sum(v.log() for v in source[:9])/9).exp()
        assert 1 < units[g] < 5 and min(source)/units[g] > arb(len(source))/2**52
        old = [v/units[g] for v in source]
        baseline = readouts(old)
        dimension = len(old) + 1
        source_trace = sum(old)
        source_squares = sum(v*v for v in old)
        common_mean = 2**30
        bare = dimension*(common_mean - baseline[1]) - source_trace
        assert bare > 0
        source_mass = bare + dimension*baseline[1]
        assert ((source_trace + source_mass)/dimension - common_mean).contains(0)
        # 在参考端固定两裸模的长度，并以 Cayley 变换改变其迹。
        d = len(old) + 2
        total = d*10**6 - source_trace
        squares = d*(25*10**12) - source_squares
        gap = (2*squares - total**2).sqrt()
        low, high = (total-gap)/2, (total+gap)/2
        assert 0 < low < high
        for h in range(36, 52):
            levels = six["spectrum"](g[0], h, g[1])
            assert min(levels)/units[g] > arb(len(levels))/2**52
            new = [v/units[g] for v in levels]
            values = readouts(new)
            mass = bare + dimension*values[1]
            assert mass > 0
            change = (sum(new) + mass)/dimension - common_mean
            assert abs(change - (values[1] - baseline[1])) < arb("1e-160")
            source_shift = values[1] - baseline[1]
            tau = d*source_shift/(2*gap)
            t = tau + (total/gap)*tau**2
            c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
            left, right = c*low + s*high, c*high - s*low
            assert 0 < left < right
            mean_change = (sum(new) + left + right)/d - 10**6
            assert abs(mean_change-source_shift) < arb("1e-14")
            moment2 = (sum(v*v for v in new) + left**2 + right**2)/d
            assert (moment2-25*10**12).contains(0)
            doublet[g,h] = mean_change
            square_drift = sum(v*v for v in new) - source_squares
            assert square_drift.contains(0)
            second_residual[g,h] = ((square_drift + (mass-source_mass)*(mass+source_mass))
                                    / dimension - square_drift)
            by_grid[g, h] = tuple(x-y for x,y in zip(values, baseline))
    # 共轭对称舍入的单矩阵算子误差至多 n/2^52。各移位的标量导数模小于一。
    # 组内排序可先消去第35枚；两种检验均只剩 2 个小壳和 2 个大壳矩阵。
    rounding = 2*(43**2 + 37**2)*(len(weights)*arb(693147)/1000000)/2**52
    assert rounding < arb("3.7e-11")
    assert rounding + 2*arb("1.257e-12") < arb("1.44e-10")
    for heights in (range(36, 44), range(44, 52)):
        errors, signs, orders = [], 0, 0
        second_spans, determinants, doublet_errors = [], [], []
        for a, b in product(small, large):
            pairs = {h: tuple(units[b]*(x-y) for x,y in zip(by_grid[a,h], by_grid[b,h]))
                     for h in heights}
            drift = [units[b]**2*(second_residual[a,h] - second_residual[b,h]) for h in heights]
            second_spans.append(max(v.lower() for v in drift) - min(v.upper() for v in drift))
            rows = []
            for h in list(heights)[:5]:
                x, y = (10**5*by_grid[g,h][1] for g in (a, b))
                rows.append([1, x, y, x*x, y*y])
            det = abs(arb_mat(rows).det())
            determinants.append(det)
            assert det > 0
            assert any(v[0] > 0 for v in pairs.values()) and any(v[0] < 0 for v in pairs.values())
            for h in heights:
                predicted = units[b]*(doublet[a,h] - doublet[b,h])
                doublet_errors.append(abs(predicted - pairs[h][0]).upper())
            for exact, predicted in pairs.values():
                assert abs(exact)/units[b] > arb("7.57e-10")
                errors.append(abs(exact - predicted).upper())
                signs += int(exact*predicted > 0)
            for i, j in combinations(heights, 2):
                x, y = pairs[i]
                u, v = pairs[j]
                assert abs(x-u)/units[b] > arb("1.44e-10")
                orders += int((x-u)*(y-v) > 0)
        bound = arb("1.257e-12") if heights.start == 36 else arb("1.171e-12")
        assert signs == 256 and orders == 896 and max(errors) < bound
        assert min(second_spans) > (31470000000 if heights.start == 36 else 24608000000)
        assert max(doublet_errors) < (arb("1.2531e-12") if heights.start == 36 else arb("1.1585e-12"))
        assert min(determinants) > (368000000 if heights.start == 36 else 346000000000)
        print("Cayley 双模第一矩最大误差", max(doublet_errors).str(14), flush=True)
        print("五个高度的最小绝对行列式",min(determinants).str(14),flush=True)
        print("同一高斯作用所得二阶矩残差的最小跨高度极差", min(second_spans).str(14), flush=True)
        print(heights, "符号、两两排序、最大绝对误差", signs, orders, max(errors).str(14),flush=True)


if __name__ == "__main__":
    verify()
