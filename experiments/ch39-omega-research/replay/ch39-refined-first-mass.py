"""极小壳细分上的弧长刚度、集总质量与最低广义本征值。"""

from functools import cache
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

root = Path(__file__).resolve().parent
model = run_path(str(root / "ch39-arc-relative-determinant.py"))
geometry = run_path(str(root / "ch39-two-arc-dilation-cutoffs.py"))
targets = dict(zip((632, 724, 804), ((23, 7, 17), *geometry["TARGETS"])))


@cache
def steps(scale, length, use_far):
    if length not in targets:
        return (arb(1),)
    points = geometry["arc_points"](scale, targets[length])
    assert len(points) == 4
    if (scale, length) != (37257, 724):
        middle = points[2 if use_far else 1]
        points = [points[0], middle, points[-1]]
    sizes = []
    for start, end in zip(points, points[1:]):
        assert geometry["chord_cost"](start, end, scale) <= 544
        cosine = arb(geometry["dot"](start, end)) / (867*scale**2)
        sizes.append(cosine.acos() / model["theta"](length))
    assert (sum(sizes)-1).contains(0)
    return tuple(sizes)


def pencil(scale, zero, far_classes=(), *, phases=None):
    size = {37257: 43, 78597: 37}[scale]
    matrix = acb_mat(size, size)
    mass = [arb(1)]*19
    for i, v in enumerate(model["V"]):
        matrix[i, i] = v
    if phases is None:
        phases = model["phases"](acb.zeta_zero(zero).imag)
    for i, j, length, rotation in model["edges"]:
        lengths = steps(scale, length, length in far_classes)
        if length in targets:
            assert model["sites"][i] in model["outer"]
        chain = [i, *range(len(mass), len(mass)+len(lengths)-1), j]
        density = model["rho"] * model["theta"](length)
        for left, right in zip(lengths, lengths[1:]):
            mass.append(density*(left+right)/2)
        phase = rotation * phases.get(length, 1)
        for a, b, h in zip(chain, chain[1:], lengths):
            stiffness = 1/h
            matrix[a, a] += stiffness
            matrix[b, b] += stiffness
            matrix[a, b] = -stiffness*phase
            matrix[b, a] = matrix[a, b].conjugate()
            phase = acb(1)
    assert len(mass) == size and all(m > 0 for m in mass)
    return matrix, mass


def negative_inertia(stiffness, mass, value):
    """用实枢轴的区间 LDL* 合同消元，计数小于 value 的广义本征值。"""
    a = acb_mat(stiffness)
    for i, m in enumerate(mass):
        a[i, i] -= value*m
    negative = 0
    for j in range(len(mass)):
        pivot = a[j, j].real
        assert not pivot.contains(0)
        negative += int(pivot < 0)
        for k in range(j+1, len(mass)):
            ratio = a[k, j] / pivot
            for i in range(j+1, k+1):
                a[k, i] -= ratio * a[i, j].conjugate()
    return negative


def verify():
    from itertools import combinations

    # 各行按类数、再按 632、724、804 的字典序选择远侧中继。
    # 每项表示一个开区间 (b, b+1)*10^-8；两端点的惯性分别为 0 和 1。
    lower_ticks = {
        (37257, 35): [174283375, 174284118, 174283498, 174284241],
        (37257, 36): [142331037, 142331623, 142331118, 142331703],
        (78597, 35): [174283867, 174285265, 174284565, 174284901,
                      174285963, 174286299, 174285599, 174286997],
        (78597, 36): [142331631, 142332734, 142332088, 142332309,
                      142333191, 142333412, 142332766, 142333869],
    }
    for (scale, zero), ticks in lower_ticks.items():
        classes = (632, 804) if scale == 37257 else (632, 724, 804)
        choices = [group for n in range(len(classes)+1) for group in combinations(classes, n)]
        for group, tick in zip(choices, ticks, strict=True):
            stiffness, mass = pencil(scale, zero, group)
            lo, hi = (arb(k)/10**8 for k in (tick, tick+1))
            assert negative_inertia(stiffness, mass, lo) == 0, (scale, zero, group, tick)
            assert negative_inertia(stiffness, mass, hi) == 1, (scale, zero, group, tick)
    for zero in (35, 36):
        first, second = lower_ticks[37257, zero], lower_ticks[78597, zero]
        assert len(set(first + second)) == 12
        cross_gap = min(abs(a-b)-1 for a in first for b in second)
        print(f"第 {zero} 个零点，十二个最低平方质量区间互异；跨网格间距 > {cross_gap}/10^8")
        assert cross_gap > 0


if __name__ == "__main__":
    verify()
