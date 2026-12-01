"""十九站原边上的二次钟路径、精确傅里叶系数和单路径最短长度。"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import pairwise, permutations
from math import comb
from pathlib import Path
from runpy import run_path

from flint import fmpz

HERE = Path(__file__).resolve().parent
shell = run_path(str(HERE / "ch39-shell-shortest-flux.py"))
pure_clock = run_path(str(HERE / "ch39-shell-pure-clock-path.py"))
sites, edges = shell["sites"], shell["edges"]
numerator, walk_product = shell["numerator"], shell["walk_product"]
clock_lengths = (724, 804)
triangle_numerators = {724: (30, 1), 804: (69, 2)}
clock_edges = {edge: d for edge, d in edges.items() if d in clock_lengths}
neighbours = {i: [j for j in range(len(sites)) if tuple(sorted((i, j))) in edges]
              for i in range(len(sites))}


def edge_length(i, j):
    return edges.get(tuple(sorted((i, j))))


def walks(path, stop, steps, reduced):
    if steps == 0:
        if path[-1] == stop:
            yield path
        return
    for u in neighbours[path[-1]]:
        if not reduced or len(path) < 2 or u != path[-2]:
            yield from walks((*path, u), stop, steps - 1, reduced)


def signature(path):
    # 闭合端点后，静态乘积相当于除以该边的 B。补上的反边钟计数加回去。
    a, b, count = walk_product((*path, path[0]))
    d = edge_length(path[0], path[-1])
    count[d] += 1 if path[0] < path[-1] else -1
    return (count[724], count[804]), (a, b)


@cache
def square_root_factor(n):
    outside = inside = 1
    for p, e in fmpz(n).factor():
        p = int(p)
        outside *= p ** (e // 2)
        inside *= p ** (e % 2)
    return outside, inside


def radical_coordinates(a, b):
    outside, inside = square_root_factor(a*a + 3*b*b)
    return inside, Fraction(a, outside), Fraction(b, outside)


def verify_frequencies():
    # 原钟的角差用三个独立平方类所在的多二次域认证。
    square_classes = []
    for d in (244, *clock_lengths):
        cos = 1 - Fraction(d, 2*shell["R"])
        assert (2*cos).denominator != 1
        sin_squared = 1 - cos*cos
        square_classes.append(square_root_factor(
            sin_squared.numerator * sin_squared.denominator)[1])
    assert square_classes == [2*13*31*61, 2*7*181, 2*3*37*67]


def verify_single_walks():
    # 复用纯 724 闭路的 121 步下界。删除一条反向 724 边，得到 120 步开走步。
    pure_clock["length_bound"]()
    closed = pure_clock["closed_walk"]()
    assert closed[0] == closed[-1] and len(closed) == 122
    assert pure_clock["signature"](closed) == (1, 0, 1, 0)
    assert set(pairwise(closed)).isdisjoint(pairwise(closed[::-1]))
    cut = next(idx for idx, edge in enumerate(pairwise(closed)) if edge == (6, 1))
    cycle = closed[:-1]
    opened = tuple(cycle[cut+1:] + cycle[:cut+1])
    assert (opened[0], opened[-1], len(opened)-1) == (1, 6, 120)

    # Norm(a+b√−3) 对 37 的估值模二，沿路径乘积相加。
    for (i, j), d in edges.items():
        a, b = numerator(i, j)
        n = a*a + 3*b*b
        _, squarefree = square_root_factor(n)
        assert (squarefree % 37 == 0) == (d == 804)

    orbit = set()
    for permutation in permutations(range(3)):
        image = [sites.index(tuple(site[k] for k in permutation)) for site in sites]
        path = tuple(image[i] for i in opened)
        orbit.add((path[0], path[-1]))
        assert signature(path) == ((2, 0), (1, 0))
        assert signature(path[::-1]) == ((-2, 0), (1, 0))
    assert orbit == {edge for edge, d in clock_edges.items() if d == 724}


def certify_edge(i, j, d):
    direction = 1 if i < j else -1
    axis = clock_lengths.index(d)
    target = tuple(2*direction if k == axis else 0 for k in range(2))
    counts = []
    target_groups = defaultdict(Counter)
    filtered_clock = []
    length_pattern = (d, 68, 544, d) if direction == 1 else (d, 544, 68, d)
    for step in range(1, 5):
        count = matches = 0
        for path in walks((i,), j, step, reduced=True):
            count += 1
            assert set(pairwise(path)).isdisjoint(pairwise(path[::-1]))
            freq, (a, b) = signature(path)
            # 除目标单项式后，频谱没有成对的非零相反指数。
            assert direction * freq[axis] <= 2
            if direction * freq[axis] == 2:
                assert direction * freq[1-axis] <= 0
            if freq == target:
                matches += 1
                assert b
                n, real, imag = radical_coordinates(a, b)
                target_groups[n][real, imag] += 1
            if tuple(edge_length(u, v) for u, v in pairwise(path)) == length_pattern:
                assert freq == target
                assert path[2] == 14
                filtered_clock.append((a, b))
        counts.append((count, matches))
    assert counts == [(1, 0), (9, 0), (124, 0), (1793, 17)]
    a, b = triangle_numerators[d]
    assert Counter(filtered_clock) == Counter(((a, b), (a, -b)))

    # 八个平方根类内，六个各含一个正实共轭对，一个含两个负实共轭对，
    # 最后一类只有一个虚部非零的项。同类的虚部抵消要求成对取项。
    profiles = Counter()
    for terms in target_groups.values():
        if terms.total() == 1:
            profiles["singleton"] += 1
            continue
        (real, imag), count = next(iter(terms.items()))
        assert imag and terms == {(real, imag): count, (real, -imag): count}
        profiles[("positive" if real > 0 else "negative", count)] += 1
    assert profiles == {"singleton": 1, ("positive", 1): 6, ("negative", 2): 1}
    return sorted(target_groups)


def certify_unfiltered(i, j, d):
    # 原矩阵的非对角元是 -U。四次幂中，四边项的符号为正，
    # 三边加一次驻站的符号为负。后者对这个相对系数只增加实部。
    three = []
    four = []
    counts = []
    direction = 1 if i < j else -1
    other = sum(clock_lengths) - d
    unwanted = (-direction, 2*direction) if d == 724 else (2*direction, -direction)
    imag_sign = 1 if numerator(i, j)[1] > 0 else -1
    for step in range(1, 5):
        count = 0
        for path in walks((i,), j, step, reduced=False):
            count += 1
            freq, pair = signature(path)
            if freq == unwanted:
                assert step in (3, 4)
                if step == 4:
                    assert sorted(edge_length(u, v) for u, v in pairwise(path)) == sorted(
                        (d, other, other, 200))
                (three if step == 3 else four).append(pair)
        counts.append(count)
    assert counts == [1, 9, 151, 2169]
    assert three == [(1, 0)]
    assert four == [(-25143, imag_sign*2915)]*2
    assert radical_coordinates(*four[0]) == (
        2451, Fraction(-25143, 518), Fraction(imag_sign*2915, 518))
    if i == 0:
        print(f"{d} 未筛选四步的相对系数，指数 {unwanted}，零能虚部为 "
              f"{imag_sign*2915}√3/(259√2451)")


def verify():
    assert len(clock_edges) == 12 and len(edges) == 135
    assert all(numerator(i, 14) == (1, 0) for i in range(len(sites)) if i != 14)
    verify_frequencies()
    for d, (a, b) in triangle_numerators.items():
        triangles = Counter()
        outer = Counter()
        for (i, j), length in clock_edges.items():
            if length == d:
                assert i < 6 <= j < 9
                assert (edge_length(i, 14), edge_length(j, 14)) == (544, 68)
                outer[i] += 1
                triangles[j, numerator(i, j)] += 1
        assert outer == dict.fromkeys(range(6), 1)
        assert triangles == {(j, (a, sign*b)): 1 for j in range(6, 9) for sign in (-1, 1)}
        # 直接在原五荷表示中求和时，规范化分母也保持正值。
        for q in (1, 4, 6, 2, 3):
            assert sum(comb(q, 2*k)*a**(q-2*k)*(-3*b*b)**k
                       for k in range(q//2 + 1)) > 0
    norm_classes = defaultdict(set)
    for (i, j), d in clock_edges.items():
        for u, v in ((i, j), (j, i)):
            classes = certify_edge(u, v, d)
            norm_classes[d].add(tuple(classes))
            certify_unfiltered(u, v, d)
    assert norm_classes[724] == {
        (903, 15067, 195391, 640227, 716079, 6911373, 6914271, 7269717)}
    assert norm_classes[804] == {
        (4773, 392977, 431161, 9066369, 33604473, 36531543, 36546861, 38425647)}
    assert set(next(iter(norm_classes[724]))).isdisjoint(next(iter(norm_classes[804])))
    verify_single_walks()
    print("十二条钟边及其反向均通过：最短等权四步，每条只需两路。")
    print("平均值除以 30/√903 或 69/√4773。有限等权路径和的两类非零实增益必不同。")
    print("最短单路径：724 为 120 步，804 任意有限长度均无解。")


if __name__ == "__main__":
    verify()
