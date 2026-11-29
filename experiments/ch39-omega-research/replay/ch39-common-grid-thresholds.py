"""在固定的第 35 枚源端比较逐对标定与十二张网格共用的四对 Q、L 阈值反演。"""

from itertools import combinations
from math import comb
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

ROOT = Path(__file__).resolve().parent
six = run_path(str(ROOT / "ch39-six-moving-thresholds.py"))
count = run_path(str(ROOT / "ch39-six-threshold-count.py"))
x, scales, H, lo, eta = (six[key] for key in ("x", "scale", "H", "lo", "eta"))
ANCHORS = tuple(arb(value) for value in (".002", ".009", ".018", ".026"))
REFERENCE = (37257, ())
COMMON_MEAN = arb("4.44")


def scalar_divided_power_weights():
    """先做单项式的 Newton 差商，再对平方质量取负幂。"""
    N = len(six["scalar"])
    result = []
    for n, scale in enumerate(scales, 1):
        complete = [arb(1)] + [arb(0)] * (N - n)
        for node in x[:n + 1]:
            for k in range(1, len(complete)):
                complete[k] += node * complete[k - 1]
        result.append([six["scalar"][k-1] * complete[k-n] / scale for k in range(n, N+1)])
        # |c_k|<=4^(-k)/(2k)，h_(k-n)<=binom(k,n) x_3^(k-n)，且 s<1。
        # k>=N+1 时相邻项的比小于 2*x_3/4；每个本征值的差商尾界单独相加。
        k = N + 1
        tail = comb(k, n) * x[-1]**(k-n) / (2*k*4**k*abs(scale)) / (1-x[-1]/2)
        assert tail < arb("1e-65")
    return result


def mass_data(levels):
    # 各网格的完整负幂和及九个轻层的几何均值直接从该网格原谱计算。
    log_light = sum(v.log() for v in levels[:9])
    powers = [arb(0)] * len(six["scalar"])
    for v in levels:
        inverse = 1/v
        term = arb(1)
        for k in range(len(powers)):
            term *= inverse
            powers[k] += term
    return levels, log_light, powers


def drift(source, target, calibration, weights):
    # 返回该网格从源到目标高度所需的校正。单侧旧标定时传入与另一网格有关的倍率。
    for levels, _, _ in (source, target):
        assert all(1 < calibration*v < 1024 for v in levels[:9])
        assert all(calibration*v > 1024 for v in levels[9:])
    values = [(target[1] - source[1])/2]
    moments = [(a-b)/calibration**k for k, (a, b) in enumerate(zip(source[2], target[2]), 1)]
    error = arb(0, arb("1e-65")*(len(source[0]) + len(target[0])))
    for n, row in enumerate(weights, 1):
        values.append(sum(c*m for c, m in zip(row, moments[n-1:])) + error)
    return arb_mat([[v] for v in values])


def rectangle_differences(data, weights):
    small = (REFERENCE, (37257, (632, 804)))
    large = ((78597, (632,)), (78597, (804,)))
    rectangle = arb_mat(4, 1)
    for i, a in enumerate(small):
        for j, b in enumerate(large):
            calibration = ((data[b, 35][1]-data[a, 35][1])/9).exp()
            d = drift(data[a, 35], data[a, 36], calibration, weights)
            d -= drift(data[b, 35], data[b, 36], arb(1), weights)
            rectangle += (-1)**(i+j) * d
    assert rectangle[0, 0].contains(0)
    for n, expected in enumerate(("1.7614316698e-14", "1.6062919334e-13", "3.2620231610e-13"), 1):
        assert abs(abs(rectangle[n, 0])/arb(expected)-1) < arb("5e-10")
    raw = []
    for j in range(1, 4):
        term = arb(0)
        factor = arb(1)
        for n in range(1, j + 1):
            factor *= x[j]-x[n-1]
            term += scales[n-1] * rectangle[n, 0] * factor
        raw.append(abs(term)/4)
    print("旧标定三项归一化差商矩形差", *(abs(v).str(13) for v in rectangle.entries()[1:]))
    print("旧标定三项原减法读数逐项的最大残差下界", *(v.str(13) for v in raw))
    for reading, floor in zip(raw, ("8.80715e-23", "1.76143e-22", "2.64214e-22")):
        assert reading > arb(floor)


def total_phi(points):
    return sum((six["phi"](s) for s in points), arb_mat(4, 1))


def positive_jacobian(points, enclose=False):
    rows = [[1/(2*s) for s in points]]
    for n in range(1, 4):
        row = []
        for s in points:
            spread = arb(0, (eta*s**n/2).upper()) if enclose else 0
            row.append(s**(n-1)/2 + spread)
        rows.append(row)
    return arb_mat(rows)


def solve_four(rhs):
    center = list(ANCHORS)
    for _ in range(10):
        correction = positive_jacobian(center).inv() * (total_phi(center) - rhs)
        center = [(s - v).mid() for s, v in zip(center, correction.entries())]
    radius = arb("1e-9")
    box = [s + arb(0, radius) for s in center]
    assert all(lo < s < H for s in box) and all(a < b for a, b in zip(box, box[1:]))
    inverse = positive_jacobian(center).inv()
    residual = max(abs(v).upper() for v in (inverse * (total_phi(center) - rhs)).entries())
    aj = inverse * positive_jacobian(box, enclose=True)
    contraction = max(sum(abs(aj[i, j] - int(i == j)).upper() for j in range(4)) for i in range(4))
    assert contraction < 1 and residual + contraction*radius < radius
    return box, contraction


def exclude_four_real_endpoints(rhs):
    # 对任意四个允许的实端点，|2n Phi_n(s)-s^n| <= n eta s^(n+1)/(n+1)。
    powers = []
    for n in range(1, 4):
        error = (4*n*eta*H**(n+1)/(n+1)).upper()
        powers.append(2*n*rhs[n, 0] + arb(0, error))
    p1, p2, p3 = powers
    e2 = (p1**2-p2)/2
    e3 = (p1**3-3*p1*p2+2*p3)/6
    e4 = (2*rhs[0, 0]).exp()
    # 四个 100s 的首一多项式与其导数的结式即判别式。四实根时为非负差平方积。
    coefficients = [arb(1), -100*p1, 100**2*e2, -100**3*e3, 100**4*e4]
    derivative = [(4-j)*v for j, v in enumerate(coefficients[:-1])]
    sylvester = arb_mat(7, 7)
    for i in range(3):
        for j, value in enumerate(coefficients):
            sylvester[i, i+j] = value
    for i in range(4):
        for j, value in enumerate(derivative):
            sylvester[i+3, i+j] = value
    discriminant = sylvester.det()
    assert discriminant < arb("-.75")
    print("第39枚大壳三组全远网格的四实根判别式上下界",
          discriminant.lower().str(12), discriminant.upper().str(12))


def verify():
    weights = scalar_divided_power_weights()
    small = six["grids"](37257, (632, 804))
    large = six["grids"](78597, (632, 724, 804))
    grids = small + large
    data = {(g, h): mass_data(six["spectrum"](g[0], h, g[1])) for g in grids for h in range(35, 40)}
    rectangle_differences(data, weights)

    assert count["maximum_changes"]((1, 1, 1)) == 2
    # 三对等权 Q+L 在任意两网格之间至多给三个单位有向区间，逐块同一源锚相消。
    three_interval_error = 7 * eta * H**4 * 3 * (H/lo).log()/2
    source_phi = total_phi(ANCHORS)
    cal = {g: COMMON_MEAN / (data[g, 35][1]/9).exp() for g in grids}
    for h in range(36, 40):
        tg = {g: drift(data[g, 35], data[g, h], cal[g], weights) for g in grids}
        solutions = []
        for g in grids:
            # 同一高度固定使用参考网格的漂移，不依赖临时选来比较的另一张网格。
            rhs = source_phi + (tg[g] - tg[REFERENCE])/4
            if g == (78597, (632, 724, 804)) and h == 39:
                exclude_four_real_endpoints(rhs)
            else:
                solutions.append(solve_four(rhs))
        assert len(solutions) == (11 if h == 39 else 12)
        margins = {}
        for a, b in combinations(grids, 2):
            v = ((tg[a] - tg[b])/4).entries()
            margin = abs(v[3])-3*H*abs(v[2])-3*H**2*abs(v[1])-H**3*abs(v[0])
            margins[a, b] = (margin - three_interval_error).lower()
        witness = max(margins, key=margins.get)
        best = margins[witness]
        boxes = [s for box, _ in solutions for s in box]
        print("高度、网格数、全部质量端点的外界、最大压缩率、三对排除余量",
              h, len(solutions), min(s.lower() for s in boxes).str(12),
              max(s.upper() for s in boxes).str(12), max(c for _, c in solutions).str(9), best.str(9))
        assert best > 0
        print("排除三对的网格见证", witness)


if __name__ == "__main__":
    verify()
