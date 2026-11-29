"""固定有理高斯质量梯级，从有限壳核预报对角质量迹所需的变号与排序。"""
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import arb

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
    by_grid, units, second_residual = {}, {}, {}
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
        for h in range(36, 52):
            levels = six["spectrum"](g[0], h, g[1])
            assert min(levels)/units[g] > arb(len(levels))/2**52
            new = [v/units[g] for v in levels]
            values = readouts(new)
            mass = bare + dimension*values[1]
            assert mass > 0
            change = (sum(new) + mass)/dimension - common_mean
            assert abs(change - (values[1] - baseline[1])) < arb("1e-160")
            square_drift = sum(v*v for v in new) - source_squares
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
        second_spans = []
        for a, b in product(small, large):
            pairs = {h: tuple(units[b]*(x-y) for x,y in zip(by_grid[a,h], by_grid[b,h]))
                     for h in heights}
            drift = [units[b]**2*(second_residual[a,h] - second_residual[b,h]) for h in heights]
            second_spans.append(max(v.lower() for v in drift) - min(v.upper() for v in drift))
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
        print("同一高斯作用所得二阶矩残差的最小跨高度极差", min(second_spans).str(14), flush=True)
        print(heights, "符号、两两排序、最大绝对误差", signs, orders, max(errors).str(14),flush=True)


if __name__ == "__main__":
    verify()
