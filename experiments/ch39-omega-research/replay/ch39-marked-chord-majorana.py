"""检验同弦长磁边的三循环对称性及单个站点标记的味分辨能力。"""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx
import numpy as np
import sympy as sp


native = run_path(str(Path(__file__).with_name("ch39-majorana-native-edge-frame.py")))
shell = native["shell"]
geo = shell["geo"]
MARK = 10
CHANNELS = ([(d, False) for d in (52, 200, 372)]
            + [(d, True) for d in (200, 216, 296, 372, 504, 632)])


def grouped_rows(height):
    lap = shell["laplacian"](-3, height)
    k = native["boundary_embedding"](lap)
    groups = defaultdict(lambda: [arb(0) for _ in range(9)])
    root = arb(2).sqrt()
    for i, j, distance, _ in geo["edges"]:
        keys = [(distance, False)]
        if MARK in (i, j):
            keys.append((distance, True))
        keys = [key for key in keys if key in CHANNELS]
        if not keys:
            continue
        if 14 in (i, j):
            weight, phase = -lap[i, j].real, acb(1)
        else:
            weight, phase = arb(1), -lap[i, j]
        row = [k[i, a]-phase*k[j, a] for a in range(3)]
        values = [val.real**2 + val.imag**2 for val in row]
        for a, b in combinations(range(3), 2):
            entry = row[a].conjugate()*row[b]
            values.extend([root*entry.real, root*entry.imag])
        for key in keys:
            groups[key] = [x+weight*y for x, y in zip(groups[key], values, strict=True)]
    return groups


def numeric(matrix):
    return np.array([[float(matrix[i,j].mid()) for j in range(matrix.ncols())]
                     for i in range(matrix.nrows())])


def design(height):
    rows = grouped_rows(height)
    return arb_mat([rows[key] for key in CHANNELS])


def window_certificate(index, parts):
    center = acb.zeta_zero(index).imag
    scale = 2**36
    approximate = np.linalg.inv(numeric(design(center)))
    left = arb_mat([[arb(int(round(x*scale)))/scale for x in row] for row in approximate])
    eye = arb_mat(9, 9)
    for i in range(9):
        eye[i, i] = 1
    radius = arb(1)/(200*parts)
    worst = arb(0)
    for j in range(parts):
        window = center + (2*j+1-parts)*radius + arb(0, radius)
        error = native["hs"](left*design(window)-eye)
        worst = max(worst, error.upper())
    return (1-worst)/native["hs"](left)


def verify_symmetry():
    sites = geo["sites"]
    cycle = [sites.index((y,z,x)) for x,y,z in sites]
    boundary = native["BOUNDARY"]
    tuned = shell["soft"]["star"]["orbit"]
    assert cycle[14] == 14 and set(map(cycle.__getitem__, tuned)) == set(tuned)
    assert [cycle[i] for i in boundary] == [6, 8, 7]
    assert sites[MARK] == (7, 23, 17)
    edges = {(i, j): d for i, j, d, _ in geo["edges"]}
    for (i, j), distance in edges.items():
        ii, jj = cycle[i], cycle[j]
        assert edges[tuple(sorted((ii,jj)))] == distance
        if distance in (724, 804):
            assert ii < jj
    assert len(set(edges.values())) == 23


def verify_conjugate_pair():
    i = sp.I
    m = sp.Matrix([[1,1+i,1],[1+i,2,1],[1,1,3]])
    d = sp.diag(1, 2, 3)
    def doubled(block):
        s = sp.zeros(3).row_join(d).col_join(d.row_join(block))
        return sp.zeros(6).row_join(s.H).col_join(s.row_join(sp.zeros(6)))
    odd = sp.im(m[0,0]*m[1,1]*sp.conjugate(m[0,1])**2)
    assert m.det() != 0 and sp.expand(odd) == -4
    assert doubled(m).T == doubled(m.conjugate())
    metric = sp.diag(2,3,5,1,1,1,2,3,5,1,1,1)
    assert (2*i*metric-doubled(m)).det() == (2*i*metric-doubled(m.conjugate())).det()


if __name__ == "__main__":
    ctx.prec = 192
    verify_symmetry()
    verify_conjugate_pair()
    for index in native["ZEROS"]:
        bound = window_certificate(index, 24)
        assert bound > arb(4)/2500
        print(index, bound.str(8), flush=True)
