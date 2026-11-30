"""在逐站相位与共同重编号下，由三张端点矩阵辨认双钟与参考弧的整个长度层。"""

from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
model = run_path(str(ROOT / "ch39-arc-relative-determinant.py"))


def recover(first, fourth, later, gap, error):
    n = first.nrows()
    # 每个非零复条目的相对误差有独立上界。三个数据集分别容许逐站换相位。
    factor = (1+error)/(1-error)
    ratio_error = (1/factor).union(factor)
    lengths = {}
    for i, j in combinations(range(n), 2):
        if first[i, j].is_zero():
            assert fourth[i, j].is_zero() and later[i, j].is_zero()
            continue
        ratio = abs(first[i, j])/abs(fourth[i, j])*ratio_error
        assert ratio > 1
        lengths[i, j] = ratio.acosh()**2

    candidates = {}
    degrees = {}
    for p in range(n):
        incident = [v for e, v in lengths.items() if p in e]
        degrees[p] = len(incident)
        if len(incident) == n-1:
            candidates[p] = max(v.lower() for v in incident).union(max(v.upper() for v in incident))
    pole, = [p for p, longest in candidates.items()
             if all(longest < v for q, v in candidates.items() if p != q)]
    assert gap*arb.pi()/2 < 2*arb.pi()-arb("1.2")

    changes = []
    phase_error = 6*error.asin()
    for i, j in lengths:
        if pole in (i, j):
            continue
        old = first[pole, i]*first[i, j]*first[j, pole]
        new = later[pole, i]*later[i, j]*later[j, pole]
        angle = abs((new/old).arg()) + arb(0, phase_error.upper())
        if angle.contains(0):
            continue
        assert 0 < angle < arb("1.2")
        changes.append(((i, j), angle/gap))

    # 为有界误差包围精确共频类。只用正的两种不同频率及第一轴的 27 带记录。
    groups = []
    for edge, frequency in sorted(changes, key=lambda pair: float(pair[1].mid())):
        if groups and groups[-1][0].overlaps(frequency):
            groups[-1][0] = groups[-1][0].intersection(frequency)
            groups[-1][1].append(edge)
        else:
            groups.append([frequency, [edge]])
    assert len(groups) == 2 and [len(edges) for _, edges in groups] == [6, 6]
    (a, axis), (b, second) = groups
    assert abs(8*a-arb(27).log()) < arb(1)/32 < abs(8*b-arb(27).log())

    def common_length(edges):
        value = lengths[edges[0]]
        for edge in edges[1:]:
            value = value.intersection(lengths[edge])
        return value

    la, lb = common_length(axis), common_length(second)
    gain = (lb-la)/(b-a)
    assert gain > 0
    reference = la - gain*a
    matches = [edge for edge, v in lengths.items() if v.overlaps(reference)]
    assert len(matches) == 6
    # 参考弧是模型的一种长度层；六条候选共有同一长度，其他每条均排除。
    # 原网络也有独立的接线核对。十八条外六站至内三站的弦中，未变相位的六条构成参考层。
    near = set(candidates) - {pole}
    far = {p for p, degree in degrees.items() if degree == min(degrees.values())}
    assert len(near) == 3 and len(far) == 6
    cross = {tuple(sorted((i, j))) for i in near for j in far}
    assert all(e in lengths for e in cross)
    assert cross - set(axis) - set(second) == set(matches)
    lr = common_length(matches)
    reference = reference.intersection(lr)
    shortest = min(v.lower() for v in lengths.values()).union(min(v.upper() for v in lengths.values()))
    ratio = shortest/(la-reference)
    assert arb(".270") < ratio < arb(".287")
    return pole, set(axis), set(second), set(matches), a, b, reference, ratio


def verify():
    ctx.prec = 192
    h0, h1 = [acb.zeta_zero(i).imag for i in (35, 36)]
    s = arb(10000)
    raw = [model["matrix"](u, model["phases"](h))
           for u, h in ((s, h0), (4*s, h0), (s, h1))]

    def permute_and_gauge(data, order, seed):
        phases = [acb(0, arb((i+1)**2*seed)/17).exp() for i in order]
        return acb_mat([[phases[a]*data[i, j]*phases[b].conjugate() for b, j in enumerate(order)]
                        for a, i in enumerate(order)])

    positions = model["sites"]
    cycle = [positions.index((yy, zz, xx)) for xx, yy, zz in positions]
    for matrix in raw:
        assert all((matrix[cycle[i], cycle[j]]-matrix[i,j]).contains(0)
                   for i in range(19) for j in range(19))
    for shuffled in (False, True):
        order = [(7*i+3) % 19 for i in range(19)] if shuffled else list(range(19))
        matrices = [permute_and_gauge(m, order, seed) for m, seed in zip(raw, (3, 7, 11))]
        result = recover(*matrices, h1-h0, arb("1e-5"))
        # 真实条目先受一次相对误差，再按同一误差作反演包围。两次合并的
        # 模比因子和角误差均小于以 2.01e-5 直接在可信中心作的包围。
        e = arb("1e-5")
        outer = arb("2.01e-5")
        assert ((1+e)/(1-e))**2 < (1+outer)/(1-outer)
        assert 2*e.asin() < outer.asin()
        enlarged = recover(*matrices, h1-h0, outer)
        assert enlarged[:4] == result[:4]
        assert order[result[0]] == 14
        for original, recovered in zip((724, 804, 244), result[1:4]):
            recovered_edges = {tuple(sorted((order[i], order[j]))) for i, j in recovered}
            assert recovered_edges == {(i, j) for i, j, d, _ in model["edges"] if d == original}
            assert all(tuple(sorted((cycle[i], cycle[j]))) != (i, j) for i, j in recovered_edges)
        print("重编号、各轴角频率、参考边长度读数、最短角与第一角频率的比",
              shuffled, *(v.str(12, more=True) for v in result[4:]))


if __name__ == "__main__":
    verify()
