"""固定参考壳与随高度变化的静态谱源对六处平方谱力的最优误差。"""
from itertools import accumulate
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat

coherence = run_path(str(Path(__file__).with_name("ch39-four-resolvent-coherence.py")))
source = coherence["source"]
heights = coherence["heights"]


def sorted_modes(model, height):
    phases = model["phases"](acb.zeta_zero(height).imag)
    stiffness = source["station"]["stiffness"](model, phases, -4)
    eigenvalues, vectors = stiffness.eig(right=True, algorithm="rump")
    modes = []
    for j, eigenvalue in enumerate(eigenvalues):
        v = acb_mat([[vectors[i,j]] for i in range(19)])
        modes.append((eigenvalue.real, v))
    modes.sort(key=lambda item: item[0].mid())
    assert all(a[0] < b[0] for a, b in zip(modes, modes[1:]))
    return modes


def expectation(moment, v):
    adj = v.conjugate().transpose()
    result = (adj*moment*v)[0,0].real/(adj*v)[0,0].real
    assert result > 0
    return result


def source_columns():
    moments, scales = coherence["moments_and_scales"]()
    model = source["pair"]["charged"]["equal"]["shell"]()[0]
    fixed = [[s*expectation(M, v) for s, M in zip(scales, moments)]
             for _, v in sorted_modes(model, 35)]
    entries, populations = [], []
    for i, (height, s, M) in enumerate(zip(heights, scales, moments)):
        row = []
        for level, v in sorted_modes(model, height):
            value = s*expectation(M, v)
            entries.append((level, i, value))
            row.append(value)
        populations.append(row)
    entries.sort(key=lambda item: item[0].mid())
    assert all(a[0] < b[0] for a, b in zip(entries, entries[1:]))
    running, moving = [arb(0)]*6, []
    for _, i, value in entries:
        running[i] += value
        moving.append(running[:])
    return fixed, moving, populations


def prefixes(columns):
    return [list(row) for row in zip(*(accumulate(col) for col in zip(*columns)))]


def unrestricted_reference(fixed, moving):
    # 两个正权与交错误差由第 1342、36、236 枚三行确定。
    active = (0, 7)
    first, eighth = ([v/fixed[j][0] for v in fixed[j]] for j in active)
    rows, signs = (0, 1, 5), (1, -1, 1)
    system = arb_mat([[first[i], eighth[i], -sign] for i, sign in zip(rows, signs)])
    a, b, error = system.solve(arb_mat([[1]]*3)).entries()
    assert a > 0 and b > 0 and arb(".113685") < error < arb(".113687")
    assert all(abs(a*first[i]+b*eighth[i]-1) < error for i in (2, 3, 4))
    dual = arb_mat([[first[i] for i in rows], [eighth[i] for i in rows], signs])
    y = dual.solve(arb_mat([[0],[0],[1]])).entries()
    assert all(t*s > 0 for t, s in zip(y, signs))
    other = [col for j, col in enumerate(fixed) if j not in active]
    assert all(sum(t*col[i] for t, i in zip(y, rows)) > 0 for col in other+moving)
    print("任意参考谱正权的最优误差", error.str(9), "由谱秩一与八共同达到")


def monotone_error(columns, candidate, lo, hi):
    lower = arb(lo)
    assert all((1-lower)*col[0] > (1+lower)*col[-1] for col in columns)
    c = 2/(candidate[0]+candidate[-1])
    assert all(abs(c*x-1) < arb(hi) for x in candidate)
    print("非增共同谱函数的误差区间", lo, hi)


def fixed_trace(populations):
    means = [sum(row)/19 for row in populations]
    for row, mean in zip(populations, means):
        assert all(s/k > mean for k, s in enumerate(list(accumulate(row))[:-1], 1))
        assert all(row[0] > v for v in row[1:])
        assert all(row[17] < v for j, v in enumerate(row) if j != 17)
    assert all(means[0] > m for m in means[1:])
    target = populations[-1][0]
    assert all(row[0] > target for row in populations[:-1])
    error = (means[0]-target)/(means[0]+target)
    assert arb(".667454") < error < arb(".667456")
    # 最大允许读数由第236枚纯基态给出。把每行的概率从基态移至第十八态。
    delta = [(m-target)/(r[0]-r[17]) for m, r in zip(means, populations)]
    assert 0 < delta[1] < delta[0] < arb(1)/19
    assert all(t < 0 for t in delta[2:])
    assert arb(".042134") < delta[0] < arb(".042136")
    print("各高度独立选被动态、共用迹时最优误差", error.str(9),
          "精确匹配所需的最少最大迹距离", delta[0].str(9))


if __name__ == "__main__":
    fixed, moving, populations = source_columns()
    unrestricted_reference(fixed, moving)
    reference_cuts = prefixes(fixed)
    monotone_error(reference_cuts+moving, reference_cuts[3], ".974102", ".974104")
    monotone_error(moving, moving[28], ".979224", ".979226")
    fixed_trace(populations)
