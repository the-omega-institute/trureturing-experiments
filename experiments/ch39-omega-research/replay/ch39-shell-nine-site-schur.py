"""检验原壳的九站静态响应能否实现齐次磁平移，允许任意逐站复重标。"""
from itertools import combinations, permutations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

geo = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
STATIONS = range(19)
PRECISION = 10**7
FIRST = ((11, 12, 18), (10, 17, 13), (9, 15, 16))
SECOND = ((2, 3, 8), (1, 4, 6), (5, 0, 7))


def triangles(index):
    h = geo["matrix"](0, geo["phases"](acb.zeta_zero(index).imag))
    for size in range(1, 20):
        minor = acb_mat([[h[i, j] for j in range(size)] for i in range(size)])
        assert minor.det().real > 0
    g = h.inv()
    weights = {}
    for i, j in combinations(STATIONS, 2):
        correlation = abs(g[i, j])**2 / (g[i, i].real*g[j, j].real)
        assert correlation > 0
        weights[i, j] = int((PRECISION*correlation.log()).floor().unique_fmpz())
    table = {}
    for triple in combinations(STATIONS, 3):
        points = [weights[edge] for edge in combinations(triple, 2)]
        for perm in permutations(triple):
            table[perm] = min(points), max(points)
    return table


def spread(parallel, table):
    values = [table[triple] for triple in parallel]
    return max(hi for _, hi in values)-min(lo for lo, _ in values)


def remaining_directions(rows):
    p, q, r = rows
    for slope in (0, 1, -1):
        yield [(p[x], q[(x+slope) % 3], r[(x+2*slope) % 3]) for x in range(3)]


def certifies_minimum(tables, witness, optimum):
    directions = [witness, *remaining_directions(witness)]
    assert max(spread(d, t) for d in directions for t in tables) == optimum
    # 严格改善要求每一行及其并集在每个高度的整数跨幅都小于 optimum。
    rows = [(p, sum(1 << i for i in p)) for p in combinations(STATIONS, 3)
            if all(spread([p], table) < optimum for table in tables)]
    for outer, (p, pmask) in enumerate(rows):
        for middle, (q, qmask) in enumerate(rows[:outer]):
            if pmask & qmask or any(spread((p, q), t) >= optimum for t in tables):
                continue
            for r, rmask in rows[:middle]:
                if (pmask | qmask) & rmask or any(spread((p, q, r), t) >= optimum for t in tables):
                    continue
                # 任意三行顺序和第一行的三列顺序都是 F_3 上的仿射重标。
                for q_order in permutations(q):
                    for r_order in permutations(r):
                        dirs = remaining_directions((p, q_order, r_order))
                        assert any(spread(d, t) >= optimum for d in dirs for t in tables)
    return ((arb(optimum-1)/PRECISION).exp(), (arb(optimum+1)/PRECISION).exp())


if __name__ == "__main__":
    first, second = (triangles(n) for n in (2345698, 2346228))
    cases = [
        ("2345698", [first], FIRST, 11496405, "3.15705", "3.15707"),
        ("2346228", [second], SECOND, 26089213, "13.58438", "13.58440"),
        ("两高度共用排列", [first, second], SECOND, 26089213, "13.58438", "13.58440"),
    ]
    for name, tables, rows, optimum, lower, upper in cases:
        low, high = certifies_minimum(tables, rows, optimum)
        assert arb(lower) < low and high < arb(upper)
        print(name, "最佳同位移强度倍率位于", lower, upper, "之间，达到整数跨幅的排列", rows)
