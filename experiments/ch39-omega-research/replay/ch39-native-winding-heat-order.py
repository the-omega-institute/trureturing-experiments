"""原十九站的一绕与两绕传播：全相位最早翻号步数与六个实际高度的全时证书。"""
from fractions import Fraction
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

order = run_path(str(Path(__file__).with_name("ch39-charged-weyl-spectral-order.py")))
graph = order["graph"]
HEIGHTS = (1500028, 2345698, 2346228, 2346292, 2346312, 4000011)
# 3 至 11 步对两个任意时钟相位的逐步下界，单位 1/1000。
FLOORS = (6, 15, 21, 23, 21, 17, 12, 7, 1)


def actual_spectra(index):
    height = acb.zeta_zero(index).imag
    return [[v.real for v in graph["laplacian"](q, height).eig(multiple=True)]
            for q in (2, 1)]


def six_heights_and_reversal():
    for index in HEIGHTS:
        levels = actual_spectra(index)
        terms = order["signed_terms"](levels, (1, -1))
        order["positive_quadratic_spline"](terms)
        print("全时严格为正的编号和 t=1 的迹差", index, order["heat"](terms, arb(1)).str(12))

    terms = order["signed_terms"](actual_spectra(396), (1, -1))
    short, long = (order["heat"](terms, t) for t in (arb(1)/10, arb(1)))
    twelve = sum(c*(1-x/36)**12 for x, c in terms)
    assert arb(".01186341") < short < arb(".01186343")
    assert arb("-.01843338") < long < arb("-.01843335")
    assert arb("-.00081594") < twelve < arb("-.00081592")
    print("第 396 个零点的两个热迹差和十二步差", *(v.str(14) for v in (short, long, twelve)))


def power_traces(step):
    # 用首一特征多项式的 Newton 恒等式取前 11 个幂迹。
    poly = step.charpoly()
    coefficients = [poly[19-j] for j in range(12)]
    traces = [arb(19)]
    for k in range(1, 12):
        traces.append(-(k*coefficients[k] + sum(coefficients[j]*traces[k-j] for j in range(1, k))))
    return traces


def unsoftened_steps(q):
    pole = graph["soft"]["pole"]
    base = acb_mat([[int(i == j) for j in range(19)] for i in range(19)])
    clocks = {724: [], 804: []}
    edges = graph["geo"]["edges"]
    degree = [0]*19
    for i, j, chord, static in edges:
        degree[i] += 1
        degree[j] += 1
        entry = (acb(1) if pole in (i, j) else static**q)/36
        base[i, j], base[j, i] = entry, entry.conjugate()
        if pole not in (i, j) and chord in clocks:
            clocks[chord].append((i, j, entry))
    assert max(degree) == 18
    for i, d in enumerate(degree):
        base[i, i] -= arb(d)/36
    return base, clocks


def transform_2d(rows):
    row_transforms = [acb.dft(row) for row in rows]
    columns = [acb.dft(column) for column in zip(*row_transforms)]
    return list(zip(*columns))


def certify_grid(samples, floor, perturbation):
    size = len(samples)
    fine = 128
    spectrum = transform_2d(samples)
    padded = [[acb(0) for _ in range(fine)] for _ in range(fine)]
    curvature = arb(0)
    for i, row in enumerate(spectrum):
        u = i if i <= size//2 else i-size
        for j, value in enumerate(row):
            v = j if j <= size//2 else j-size
            coefficient = value/(size*size)
            padded[u % fine][v % fine] = coefficient
            curvature += (u*u+v*v)*abs(coefficient)
    # 正向 DFT 在加密网格的负角求值，仍遍历整个网格。
    values = transform_2d(padded)
    mesh_error = (2*arb.pi()/fine)**2 * curvature/8
    grid_floor = min(z.real.lower() for row in values for z in row)
    bound = grid_floor-mesh_error-perturbation
    assert bound > arb(floor)/1000, (floor, bound)
    return bound


def all_phases():
    # k<=11，荷二每一钟频率绝对值至多 22。45 点完整恢复每维所有系数。
    size = 45
    roots = [(acb(0, 2*arb.pi()*s/size)).exp() for s in range(size)]
    samples = [[[acb(0) for _ in roots] for _ in roots] for _ in FLOORS]
    for charge, sign in ((1, -1), (2, 1)):
        step, clocks = unsoftened_steps(charge)
        phases = [z**charge for z in roots]
        for i, first in enumerate(phases):
            for a, b, entry in clocks[724]:
                step[a, b] = entry*first
                step[b, a] = step[a, b].conjugate()
            for j, second in enumerate(phases):
                for a, b, entry in clocks[804]:
                    step[a, b] = entry*second
                    step[b, a] = step[a, b].conjugate()
                traces = power_traces(step)
                for k in range(3, 12):
                    samples[k-3][i][j] += sign*traces[k]
    soft = graph["soft"]
    assert soft["point"]["study"]["offset"] > 30
    assert len(soft["star"]["orbit"]) == 3
    # 仅三根辐条减权。两个荷的 k 步迹差合计误差 <= 2*k*6*delta/36。
    delta_max = arb(23)/(25*30*2**20)
    for k, (sample, floor) in enumerate(zip(samples, FLOORS), 3):
        bound = certify_grid(sample, floor, 2*k*6*delta_max/36)
        print("全相位步数与经认证的统一下界", k, bound.lower().str(10))


def short_heat():
    # 同时下界 3..11 步。对 exp(uP) 的余项用相邻项比 u/13 作上界。
    u = Fraction(18, 5)
    positive = sum(Fraction(v, 1000)*u**k/factorial(k) for k, v in enumerate(FLOORS, 3))
    remainder = 19*u**12/factorial(12)/(1-u/13)
    assert positive > remainder


if __name__ == "__main__":
    ctx.prec = 224
    six_heights_and_reversal()
    all_phases()
    short_heat()
