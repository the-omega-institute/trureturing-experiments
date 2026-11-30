"""未知中继网格下，用原站位自由传播的概率区分第 35 至 99 枚零点。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb, ctx

cover = run_path(str(Path(__file__).with_name("ch39-full-phase-color-cover.py")))
geometry = cover["geometry"]


def probability_lipschitz(grid):
    matrix = geometry["normalized"](grid[0], 35, grid[1])
    rest = range(9, matrix.nrows())
    block = cover["block"]
    absolute = cover["absolute"]
    row_bound = cover["row_bound"]
    high = block(matrix, rest, rest)
    assert geometry["finite"]["negative_inertia"](high, [1]*len(rest), 160000) == 0
    coupling = absolute(block(matrix, range(9), rest))
    cross = row_bound(coupling * absolute(high.inv()) * coupling.transpose())
    site_energy = max(matrix[i, i].real for i in range(9))
    leakage_amplitude = (cross / 160000).sqrt() + (site_energy / 160000).sqrt()
    links = acb_mat(9, len(rest))
    for i, j in geometry["clock_links"](grid):
        links[i, j-9] = abs(matrix[i, j])
    change = (row_bound(links)*row_bound(links.transpose())).sqrt()
    return 4*24*change*leakage_amplitude


def spectral_witness(matrix):
    # 浮点数只提出基和能量，低精度有理舍入后的余项全用球算术核验。
    values, vectors = np.linalg.eigh(np.array(matrix.tolist(), dtype=complex))
    denominator = 2**54

    def rounded(x):
        return arb(round(float(x) * denominator)) / denominator

    basis = acb_mat([[acb(rounded(z.real), rounded(z.imag)) for z in row] for row in vectors])
    levels = [rounded(x) for x in values]
    n = len(levels)
    adjoint = basis.conjugate().transpose()
    gram = basis * adjoint
    residual = matrix * basis
    for i in range(n):
        gram[i, i] -= 1
        for j in range(n):
            residual[i, j] -= basis[i, j] * levels[j]

    def frobenius(mat):
        return sum(z.real*z.real + z.imag*z.imag for row in mat.tolist() for z in row).sqrt()

    defect = frobenius(gram)
    rate = frobenius(residual) * (1 + defect).sqrt()
    return levels, basis, defect, rate


def readings(matrix, include_return):
    levels, basis, defect, rate = spectral_witness(matrix)

    def observe(time, start, ends):
        error = defect + time*rate
        assert error < arb(".0001")
        weights = [(acb(0, -time*e)).exp() * basis[start, k].conjugate()
                   for k, e in enumerate(levels)]
        result = []
        for i in ends:
            amplitude = sum(basis[i, k]*w for k, w in enumerate(weights))
            # 精确振幅模 <= 1，故概率变化 <= (2+error)*error。
            result.append(abs(amplitude)**2 + arb(0, (2+error)*error))
        return result

    return observe(24, 3, range(9)), observe(12, 3, (3,)) if include_return else []


def verify():
    geometry["study"]["source"]["native"]["refresh_geometry"]()
    ctx.prec = 144
    grids = geometry["six"]["grids"]
    meshes = grids(37257, (632, 804)) + grids(78597, (632, 724, 804))
    heights = range(35, 100)
    envelopes = {h: [] for h in heights}
    returns = {h: [] for h in range(35, 40)}
    for h in heights:
        for scale, far in meshes:
            matrix = geometry["normalized"](scale, h, far)
            row, chance = readings(matrix, h < 40)
            envelopes[h].append(row)
            if chance:
                returns[h].append(chance[0])
    boxes = {h: [bounds(column) for column in zip(*rows)] for h, rows in envelopes.items()}
    gaps = [(max(distance(a, b) for a, b in zip(boxes[h], boxes[k])), h, k)
            for h, k in combinations(heights, 2)]
    closest, first, second = min(gaps, key=lambda item: item[0].lower())
    assert all(gap > arb(".0605") for gap, _, _ in gaps), (closest, first, second)
    early = min(distance(bounds(returns[h]), bounds(returns[k])) for h, k in combinations(returns, 2))
    assert early > arb(".0844")
    shots = 4200
    error = 18*(-2*shots*arb(".0302")**2).exp()
    assert error < arb(".01")
    slope = max(probability_lipschitz(g) for g in meshes)
    assert slope < 5547
    assert closest - 2*slope/10**6 > arb(".0495")
    assert 18*(-2*7000*arb(".0247")**2).exp() < arb(".004")
    assert 65*(arb(1)/10**6/arb.pi())**2 > arb("6.58e-12")
    print("65 个高度、十二网格的九读数最小分离保证及最近编号",
          closest.str(12), first, second)
    print("五个高度的单站回返分离保证、4200 次九读数分类失败上界",
          early.str(12), error.str(12))


def bounds(values):
    return min(z.lower() for z in values), max(z.upper() for z in values)


def distance(a, b):
    return max(a[0]-b[1], b[0]-a[1])


if __name__ == "__main__":
    verify()
