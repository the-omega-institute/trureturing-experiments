"""用区间算术检验十九站原边在三射线轻空间上形成的观测基。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat, ctx
import numpy as np


shell = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))
BOUNDARY = shell["boundary_sites"]()
INTERIOR = [i for i in range(19) if i not in BOUNDARY]
OUTER = {0, 3, 4}
EDGES = [(i, j) for i, j, _, _ in shell["geo"]["edges"]
         if (i in OUTER or i in BOUNDARY) and j in BOUNDARY]
ZEROS = (11429, 11430, 11431, 11432, 11433, 2346312)


def submatrix(matrix, rows, cols):
    return acb_mat([[matrix[i, j] for j in cols] for i in rows])


def boundary_embedding(lap):
    harmonic = -submatrix(lap, INTERIOR, INTERIOR).solve(submatrix(lap, INTERIOR, BOUNDARY))
    embedding = acb_mat(19, 3)
    for a, i in enumerate(BOUNDARY):
        embedding[i, a] = 1
    for k, i in enumerate(INTERIOR):
        for a in range(3):
            embedding[i, a] = harmonic[k, a]
    return embedding


def analysis_matrix(height):
    lap = shell["laplacian"](-3, height)
    embedding = boundary_embedding(lap)
    result = []
    root_two = arb(2).sqrt()
    for i, j in EDGES:
        # 所选十二条均为远离极点的单位电导边。
        unit = -lap[i, j]
        row = [embedding[i, k] - unit * embedding[j, k] for k in range(3)]
        values = [(value.real**2 + value.imag**2) for value in row]
        for a, b in combinations(range(3), 2):
            entry = row[a].conjugate() * row[b]
            values.extend((root_two * entry.real, root_two * entry.imag))
        result.append(values)
    return arb_mat(result)


def hs(matrix):
    return sum((v.abs_upper()**2 for v in matrix.entries()), arb(0)).sqrt()


def certificate(center, radius):
    midpoint = analysis_matrix(center)
    seed = np.array([[float(midpoint[i, j].mid()) for j in range(9)] for i in range(12)])
    scale = 2**36
    left = arb_mat([[arb(int(round(x*scale)))/scale for x in row] for row in np.linalg.pinv(seed)])
    eye = arb_mat(9, 9)
    for i in range(9):
        eye[i, i] = 1
    design = analysis_matrix(center + arb(0, radius))
    error = hs(left * design - eye)
    return (1-error)/hs(left)


def verify():
    ctx.prec = 192
    assert BOUNDARY == [8, 7, 6] and len(EDGES) == 12
    geo = shell["geo"]
    sites = geo["sites"]
    assert {sites[i] for i in OUTER} == {(1, 5, 29), (5, 29, 1), (29, 1, 5)}
    assert all(i != 14 and j != 14 for i, j in EDGES)
    print("原边", EDGES)
    for index in ZEROS:
        center = acb.zeta_zero(index).imag
        half_width = arb(1)/200
        parts = 8
        radius = half_width/parts
        bound = min(certificate(center + (2*k+1-parts)*radius, radius).lower()
                    for k in range(parts))
        assert bound > arb(1)/10
        print(index, bound.str(10), flush=True)


if __name__ == "__main__":
    verify()
