"""在两种最优壳细分的完整矩阵上，核对相邻真实零点的四阶谱矩。"""

from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

source = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
edges = source["edges"]


def fourth_moment(scale, clocks):
    segments = {632: 2, 724: 3 if scale == 37257 else 2, 804: 2}
    size = 19 + sum(segments.get(d, 1) - 1 for _, _, d, _ in edges)
    assert size == (43 if scale == 37257 else 37)
    adjacency = acb_mat(size, size)
    next_vertex = 19
    for start, end, length, phase in edges:
        count = segments.get(length, 1) - 1
        path = [start, *range(next_vertex, next_vertex + count), end]
        next_vertex += count
        # 边内逐点选标架，将整边相位放在该链第一步。
        weight = phase * clocks.get(length, 1)
        for a, b in zip(path, path[1:]):
            adjacency[a, b] = weight
            adjacency[b, a] = weight.conjugate()
            weight = acb(1)
    squared = adjacency * adjacency
    return sum(abs(v)**2 for v in squared.entries())


def oriented_coefficient():
    table = {(i, j): (d, phase) for i, j, d, phase in edges}
    subtotal = acb(0)
    count = 0
    for i, j, k in combinations(range(19), 3):
        pairs = ((i, j), (j, k), (i, k))
        if not all(p in table for p in pairs):
            continue
        lengths, phases = zip(*(table[p] for p in pairs))
        if lengths.count(724) != 1 or sum(d > 544 for d in lengths) != 1:
            continue
        phase = phases[0] * phases[1] * phases[2].conjugate()
        subtotal += phase.conjugate() if lengths[2] == 724 else phase
        count += 1
    assert count == 36
    assert arb("23.9523137202") < subtotal.real < arb("23.9523137203")
    return subtotal


def verify():
    coefficient = oriented_coefficient()
    readings = [source["phases"](acb.zeta_zero(n).imag) for n in (35, 36)]
    change = {scale: fourth_moment(scale, readings[1]) - fourth_moment(scale, readings[0])
              for scale in (37257, 78597)}
    observed = change[78597] - change[37257]
    predicted = 8 * (coefficient * (readings[1][724] - readings[0][724])).real
    assert (observed - predicted).contains(0)
    assert arb("-91.228968240") < observed < arb("-91.228968239")
    print("两种细分在第 36 与第 35 个正零点间的四阶谱矩增量", *(x.str(16) for x in change.values()))
    print("直接矩阵与三角环给出的增量之差", observed.str(16), predicted.str(16))


if __name__ == "__main__":
    verify()
