"""以七个横截闭隙点判定第 39 枚零点两手的 SU(2) 五链接线。"""

from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

base = run_path(str(Path(__file__).with_name("ch39-wilson-transverse-chern.py")))
left_u, left_v, _, _, left_w = (word[3] for word in base["words"])
left_mass = arb(139) / 40
frame = arb_mat(base["steps"]).transpose() / 2
nodes = (0, 1, -1, 2, -2)
interpolate = arb_mat([[h**i for i in range(5)] for h in nodes]).inv()
slices = ("-.049", "-.041", "-.032", "-.026", "-.015", "-.009", "-.004")


def certified_root(fourth):
    center = arb_mat([[arb(x)] for x in ("-1.4586340218", "-1.1293491793", "-1.0529725677")])
    for _ in range(18):
        value, jacobian, _ = base["evaluate"](center.entries(), fourth)
        correction = jacobian.solve(value)
        center = (center - correction).mid()
        if base["norm"](correction) < arb("1e-48"):
            break

    radius = arb("1e-43")
    box = [x + arb(0, radius) for x in center.entries()]
    value, jacobian, _ = base["evaluate"](center.entries(), fourth)
    inverse = jacobian.inv().mid()
    _, full_jacobian, pivot = base["evaluate"](box, fourth)
    identity = arb_mat([[int(i == j) for j in range(3)] for i in range(3)])
    contraction = base["norm"](identity - inverse * full_jacobian)
    shift = base["norm"](inverse * value)
    assert abs(inverse.det()) > 0 and abs(pivot) > 0
    assert contraction < arb(".01") and shift + contraction * radius < radius
    return [*box, fourth, -sum(box) - fourth]


def kinetic_and_scalar(phases):
    cosine = [k.cos() for k in phases]
    sine = [k.sin() for k in phases]
    assert all(abs(x) > 0 for x in cosine)
    for j in (0, 1):
        assert abs(cosine[j] + cosine[j + 2]) > 0
        assert abs((phases[j] + phases[j + 2]).sin()) > 0

    transport = arb_mat([
        [frame[i, 0] * cosine[0] - frame[i, 2] * cosine[2],
         frame[i, 1] * cosine[1] - frame[i, 3] * cosine[3],
         frame[i, 4] * cosine[4]]
        for i in range(4)
    ] + [[sine[0] - sine[2], sine[1] - sine[3], sine[4]]])
    traces = (left_u, left_v, left_u, left_v, left_w)
    scalar = arb_mat([
        [sum(frame[i, j] * sine[j] * traces[j] for j in range(5))]
        for i in range(4)
    ] + [[5 - left_mass - sum(c * t for c, t in zip(cosine, traces))]])
    return transport, scalar


def gap_polynomial(transport, scalar, a, b, w, dot):
    gram = arb_mat([
        [1 - a*a, dot, a*(w - 1)],
        [dot, 1 - b*b, b*(1 - w)],
        [a*(w - 1), b*(1 - w), 1 - w*w],
    ])
    color = transport * gram * transport.transpose()
    trace = color.trace()
    total = (scalar.transpose() * scalar)[0, 0] + trace
    cross = (scalar.transpose() * color * scalar)[0, 0]
    return total**2 - 4*cross - 2*(trace**2 - (color * color).trace())


def coefficient_row(phases):
    transport, left_scalar = kinetic_and_scalar(phases)
    even_values, odd_values = [], []
    for h in nodes:
        a, b, w = h * left_u, h * left_v, h * left_w
        dot_squared = (1 - a*a)*(1 - b*b) - (1 - w)/2
        f0, plus, minus = [
            gap_polynomial(transport, h * left_scalar, a, b, w, dot)
            for dot in (0, 1, -1)
        ]
        even_values.append([f0 + ((plus + minus)/2 - f0) * dot_squared])
        odd_values.append([(plus - minus)/2])
    even = (interpolate * arb_mat(even_values)).entries()
    odd = (interpolate * arb_mat(odd_values)).entries()
    assert all(entry.contains(0) for entry in odd[3:])
    return even + odd[:3]


def charge_conversion():
    u, v, _, _, w = (word[:3] for word in base["words"])

    def dot(x, y):
        return sum(a*b for a, b in zip(x, y))

    s, t, d = dot(u, u), dot(v, v), dot(u, v)
    minimum_peak = (s*t - d*d)/(s + t + 2*abs(d))
    assert dot(w, w) < minimum_peak
    assert arb(".00455772855") < minimum_peak < arb(".00455772856")

    cosine = abs(d)/(s*t).sqrt()
    overlap = (1 + cosine)/2
    assert overlap >= cosine and overlap > ((1 - cosine**2)/2).sqrt()
    # 两个转动各自的相邻本征相位给出最小弦距。
    assert 4*(1-s) > 1 and 4*(1-t) > 1
    lower = (s + t - ((s-t)**2 + 4*s*t*overlap**2).sqrt())/10
    assert lower > arb(".00090958883")
    print("统一基底的最优最坏转换概率", minimum_peak.str(13))
    print("任意周期逐站基底的五链平均概率下界", lower.lower().str(13))


def verify():
    roots = [certified_root(base["fixed"] + arb(delta)) for delta in slices]
    secant_difference = 1/roots[0][4].cos() - 1/roots[1][4].cos()
    assert secant_difference > arb(".014")
    assert left_u > 0 and left_v > 0
    rows = [coefficient_row(root) for root in roots]
    determinant = arb_mat([row[1:] for row in rows]).det()
    assert abs(determinant) > arb("1.92e-24")
    left_dot = sum(x*y for x, y in zip(base["words"][0][:3], base["words"][1][:3]))
    witness = [1]*5 + [left_dot]*3
    assert all(sum(x*y for x, y in zip(row, witness)).contains(0) for row in rows)
    print("七个横截闭隙点。前两点第五相位正割差", secant_difference.str(12))
    print("七阶系数子式", determinant.str(12))
    charge_conversion()


if __name__ == "__main__":
    verify()
