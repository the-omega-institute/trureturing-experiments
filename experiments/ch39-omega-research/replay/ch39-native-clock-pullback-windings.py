"""复算原壳最短双钟闭路对，以及同切片的两种横向 Wilson 绕数。"""

from collections import Counter
from itertools import combinations, permutations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx, fmpz_mat


def directed_edges(geo):
    edges = {}
    for i, j, distance, unit in geo["edges"]:
        u, v = int(distance == 724), int(distance == 804)
        edges[i, j] = (u, v, unit)
        edges[j, i] = (-u, -v, unit.conjugate())
    return edges


def steps(loop):
    return tuple(zip(loop, loop[1:] + loop[:1], strict=True))


def clock_address(edges, loop):
    payload = [edges[edge] for edge in steps(loop)]
    return sum(u for u, _, _ in payload), sum(v for _, v, _ in payload)


def fundamental_loops(geo, edges):
    sites = geo["sites"]
    pole = sites.index((17, 17, 17))
    assert len(sites) == 19 and len(geo["edges"]) == 135 and pole == 14
    assert all(edges[pole, i][:2] == (0, 0) for i in range(19) if i != pole)
    addresses = [clock_address(edges, (pole, i, j))
                 for i, j, _, _ in geo["edges"] if pole not in (i, j)]
    counts = Counter(addresses)
    assert counts == {(0, 0): 105, (1, 0): 6, (0, 1): 6}
    matrix = fmpz_mat(addresses).transpose()
    smith = matrix.snf()
    assert list(smith.entries()).count(0) == 2 * len(addresses) - 2
    assert smith[0, 0] == smith[1, 1] == 1
    print("基本环、钟字符计数、核秩", len(addresses), sorted(counts.items()),
          len(addresses) - matrix.rank())


def shortest_pair_counts(edges):
    by_length = {}
    for length in (3, 4):
        counts = Counter()
        for first, *rest in combinations(range(19), length):
            for tail in permutations(rest):
                if tail[0] > tail[-1]:
                    continue
                loop = (first, *tail)
                if all(edge in edges for edge in steps(loop)):
                    u, v = clock_address(edges, loop)
                    counts[max((u, v), (-u, -v))] += 1
        by_length[length] = counts
    assert [counts.total() for counts in by_length.values()] == [529, 5025]
    for (a, b), expected in zip(((3, 3), (3, 4), (4, 4)),
                                ((1, 0), (2, 0), (4, 108)), strict=True):
        determinants = Counter()
        for (u, v), count_a in by_length[a].items():
            for (s, t), count_b in by_length[b].items():
                determinants[abs(u * t - v * s)] += count_a * count_b
        # 非零行列式自动排除同一条环，同长度时除以交换两环的重数。
        pairs = determinants[3] // (2 if a == b else 1)
        assert (max(determinants), pairs) == expected
        print("两环步数、最大行列式绝对值、绝对值三的无序对数", a, b, max(determinants), pairs)


def scan_winding(values):
    # 连续线性扫描每段至多 2/5 圈，主支给出的正是这一段的实提升。
    turns = arb(0)
    for first, second in zip(values, values[1:] + values[:1], strict=True):
        change = (second / first).arg() / (2 * arb.pi())
        assert abs(change) < arb(1) / 2
        turns += change
    integer = turns.unique_fmpz()
    assert integer is not None
    return int(integer)


def scan(loops, edges, clocks, transverse_axes):
    root = acb(0, 2 * arb.pi() / 5).exp()
    columns = []
    for clock in transverse_axes:
        traces = [[] for _ in loops]
        for k in range(5):
            a = clocks[724] * (root ** k if clock == 724 else 1)
            b = clocks[804] * (root ** k if clock == 804 else 1)
            for trace, loop in zip(traces, loops, strict=True):
                phase = acb(1)
                for edge in steps(loop):
                    u, v, unit = edges[edge]
                    phase *= unit * a ** u * b ** v
                trace.append(phase)
        columns.append([scan_winding(trace) for trace in traces])
    assert all(column[2:] == [0, 0] for column in columns)
    winding = fmpz_mat([column[:2] for column in columns]).transpose()
    # (x1,x2,y1,y2) 取向下混合通量为 -N_ij，两个纯面通量均为零。
    flux = fmpz_mat(4, 4)
    for i in range(2):
        for j in range(2):
            flux[i, 2 + j] = -winding[i, j]
            flux[2 + j, i] = winding[i, j]
    index = flux[0, 1] * flux[2, 3] - flux[0, 2] * flux[1, 3] + flux[0, 3] * flux[1, 2]
    assert index == -winding.det()
    return winding.tolist(), index


def main():
    geo = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
    ctx.prec = 192
    edges = directed_edges(geo)
    fundamental_loops(geo, edges)
    shortest_pair_counts(edges)

    loops = [(0, 7, 3, 6), (0, 7, 4, 6), (14, 0, 2), (14, 0, 6)]
    assert [clock_address(edges, loop) for loop in loops] == [(1, 1), (2, -1), (0, 0), (0, 0)]
    pivots = [(7, 3), (7, 4), (0, 2), (0, 6)]
    minor = fmpz_mat([[steps(loop).count((i, j)) - steps(loop).count((j, i))
                       for i, j in pivots] for loop in loops])
    assert minor.det() == 1
    for loop in loops:
        print("原站号、钟字符、整坐标", loop, clock_address(edges, loop), [geo["sites"][i] for i in loop])
    for zero in (1, 11431):
        clocks = geo["phases"](acb.zeta_zero(zero).imag)
        for axes, expected in (((724, 724), ([[1, 1], [2, 2]], 0)),
                               ((724, 804), ([[1, 1], [2, -1]], 3))):
            measured = scan(loops, edges, clocks, axes)
            assert measured == expected
            print("原零点、横向扫描的边类、恢复的绕数与普通指标", zero, axes, measured)


if __name__ == "__main__":
    main()
