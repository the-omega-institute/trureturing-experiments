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
    by_grid, units = {}, {}
    for g in small + large:
        source = six["spectrum"](g[0], 35, g[1])
        units[g] = (sum(v.log() for v in source[:9])/9).exp()
        assert 1 < units[g] < 5 and min(source)/units[g] > arb(len(source))/2**52
        baseline = readouts([v/units[g] for v in source])
        for h in range(36, 52):
            levels = six["spectrum"](g[0], h, g[1])
            assert min(levels)/units[g] > arb(len(levels))/2**52
            values = readouts([v/units[g] for v in levels])
            by_grid[g, h] = tuple(x-y for x,y in zip(values, baseline))
    # 共轭对称舍入的单矩阵算子误差至多 n/2^52。各移位的标量导数模小于一。
    # 组内排序可先消去第35枚；两种检验均只剩 2 个小壳和 2 个大壳矩阵。
    rounding = 2*(43**2 + 37**2)*(len(weights)*arb(693147)/1000000)/2**52
    assert rounding < arb("3.7e-11")
    assert rounding + 2*arb("1.257e-12") < arb("1.44e-10")
    for heights in (range(36, 44), range(44, 52)):
        errors, signs, orders = [], 0, 0
        for a, b in product(small, large):
            pairs = {h: tuple(units[b]*(x-y) for x,y in zip(by_grid[a,h], by_grid[b,h]))
                     for h in heights}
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
        print(heights, "符号、两两排序、最大绝对误差", signs, orders, max(errors).str(14),flush=True)


if __name__ == "__main__":
    verify()
