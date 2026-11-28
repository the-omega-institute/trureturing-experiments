"""超荷和色背景直接乘到原十九站边联络上，核查两种质量处方的读数。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz_mat

root = Path(__file__).resolve().parent
model = run_path(str(root/"ch39-color-holonomy-gravity.py"))
graph, three = model["graph"], model["three"]
profiles = (model["group"]["COLOR4"], model["group"]["COLOR5"])
charges = three["CHARGES"]
dimensions = (6, 3, 3, 2, 1)
color_signs = (1, -1, -1, 0, 0)


def periods(rows):
    coefficients = Counter()
    for q, dim, sign in zip(charges, dimensions, color_signs):
        coefficients[abs(2*q)] += dim*len(rows)
        if sign:
            for row in rows:
                for k in row:
                    coefficients[abs(q+sign*k)] -= dim//3
        else:
            coefficients[abs(q)] -= dim*len(rows)
    assert sum(coefficients.values()) == 0
    return {j: n for j, n in coefficients.items() if n}


def flat_spectra(boundary, deficit):
    flat = fmpz_mat(19, 19)
    for i, j, _, _ in graph["geo"]["edges"]:
        flat[i, i] += 1
        flat[j, j] += 1
        flat[i, j] = flat[j, i] = -1
    rows = fmpz_mat([[flat[i, j] for j in range(19)] for i in range(19) if i not in boundary])
    square = rows*rows.transpose()
    # 三根软边的同心星图给 ||L-Lflat|| <= 4 delta。删行不增范数。
    # 对两种矩阵乘积用 ||L||,||Lflat|| <= 36 传播同一误差。
    result = []
    for matrix, error in ((flat, 4*deficit), (square, 288*deficit)):
        values = []
        for z, multiplicity in matrix.charpoly().complex_roots():
            assert z.imag.contains(0)
            values.extend([z.real+arb(0, error.upper())]*multiplicity)
        assert len(values) == matrix.nrows()
        result.append(values)
    return result


def spectra_at(q, h, boundary, deficit):
    if q == 0:
        return flat_spectra(boundary, deficit)
    matrix = graph["laplacian"](q, h)
    eigenvalues = matrix.eig(multiple=True)
    assert all(z.imag.contains(0) for z in eigenvalues)
    return [z.real for z in eigenvalues], graph["high_squares"](matrix, boundary)


def verify():
    ctx.prec = 320
    heights, boundary, deficits, _, beta = three["three_height_weights"](graph)
    coefficients = [periods(rows) for rows in profiles]
    print("两种制备的有符号整数重数", coefficients)
    result = [[[arb(0), arb(0)] for _ in range(2)] for _ in profiles]
    for h, b, deficit in zip(heights, beta, deficits):
        for q in sorted(set().union(*coefficients)):
            spectra = spectra_at(q, h, boundary, deficit)
            for kind, spectrum in enumerate(spectra):
                masses = [1+x for x in spectrum]
                assert all(m > 0 for m in masses)
                curve = sum(model["curvature"]["einstein_kernel"](m+1)
                            -model["curvature"]["einstein_kernel"](m) for m in masses)
                current = sum(model["gauge"]["subtracted_kernel"](m, arb(1)) for m in masses)
                for idx, (rows, coeffs) in enumerate(zip(profiles, coefficients)):
                    w = b*coeffs.get(q, 0)/len(rows)
                    result[idx][0][kind] += w*curve
                    result[idx][1][kind] += w*current
    ranges = (((-.00968, -.00967), (1.2104, 1.2106), (.01802, .01804), (-.00248, -.00247)),
              ((-.01221, -.01219), (1.4003, 1.4005), (.02776, .02778), (-.00293, -.00291)))
    for (curve, current), bounds in zip(result, ranges):
        assert all(arb(str(lo)) < value < arb(str(hi))
                   for value, (lo, hi) in zip(curve+current, bounds))
    for rows, (curve, current) in zip(profiles, result):
        print("原十九站边、色谱型和两质量处方的有限曲率响应", rows[0],
              *(x.str(14) for x in curve))
        print("同一质量清单的单位流极化", *(x.str(14) for x in current))


if __name__ == "__main__":
    verify()
