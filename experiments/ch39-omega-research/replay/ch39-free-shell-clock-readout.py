"""四对定点的自由转移概率同时区分整个双钟环面。"""
from collections import defaultdict
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

geometry = run_path(str(Path(__file__).with_name("ch39-rh-color-upper-density.py")))
time = arb(2) ** -28
pairs = {
    37257: ((16, 19, 3), (17, 23, 3), (16, 27, 2), (17, 31, 2)),
    78597: ((16, 35, 2), (17, 31, 2), (13, 32, 2), (16, 25, 2)),
}


def clock_graph(grid, matrix):
    phases = geometry["model"]["phases"](acb.zeta_zero(35).imag)
    labels = {}
    relay = 19
    for i, j, kind, _ in geometry["model"]["edges"]:
        count = len(geometry["finite"]["steps"](grid[0], kind, kind in grid[1])) - 1
        if kind in (724, 804):
            assert count > 0
            labels[i, relay] = (kind, (1, 0) if kind == 724 else (0, 1))
        relay += count
    assert relay == matrix.nrows() and len(labels) == 12
    graph = [[] for _ in range(relay)]
    for i in range(relay):
        for j in range(i + 1, relay):
            weight = matrix[i, j]
            if weight.is_zero():
                continue
            kind, (a, b) = labels.get((i, j), (None, (0, 0)))
            if kind is not None:
                weight /= phases[kind]
            graph[i].append((j, a, b, weight))
            graph[j].append((i, -a, -b, weight.conjugate()))
    return graph


def leading_coefficient(graph, i, j, distance, axis):
    paths = {(i, 0, 0): acb(1)}
    for _ in range(distance):
        assert not any(site == j for site, _, _ in paths)
        following = defaultdict(acb)
        for (site, x, y), amplitude in paths.items():
            for dest, a, b, weight in graph[site]:
                following[dest, x+a, y+b] += weight*amplitude
        paths = following
    terms = {(a, b): value for (site, a, b), value in paths.items() if site == j}
    coeff = defaultdict(acb)
    for (a, b), u in terms.items():
        for (c, d), v in terms.items():
            if (a-c, b-d) > (0, 0):
                coeff[a-c, b-d] += u*v.conjugate()
    assert set(coeff) == {axis} and abs(coeff[axis]) > 0
    return coeff[axis]


def grid_bounds(grid):
    matrix = geometry["normalized"](grid[0], 35, grid[1])
    graph = clock_graph(grid, matrix)
    majorant = acb_mat([[time * abs(z) for z in row] for row in matrix.tolist()])
    exponential = majorant.exp()
    weighted = majorant * exponential
    quadratures = []
    errors, scales = [], []
    for k, (i, j, d) in enumerate(pairs[grid[0]]):
        axis = (1, 0) if k < 2 else (0, 1)
        q = leading_coefficient(graph, i, j, d, axis)
        scale = 2*abs(q)*time ** (2*d)/factorial(d)**2
        first = (majorant ** d)[i, j].real/factorial(d)
        tail = 2*(exponential[i, j]*weighted[i, j]).real - 2*d*first*first
        quadratures.append(q/abs(q))
        errors.append(tail / scale)
        scales.append(scale)
    sine = min(abs((quadratures[i]*quadratures[i+1].conjugate()).imag) for i in (0, 2))
    margin = sine/2 - max(errors)
    assert margin > 0
    unitary = [(geometry["normalized"](grid[0], h, grid[1]) * acb(0, -time)).exp()
               for h in (36, 37)]
    clocks = [geometry["model"]["phases"](acb.zeta_zero(h).imag) for h in (36, 37)]
    difference = max(abs(clocks[0][k] - clocks[1][k]) for k in (724, 804))
    observed = max(abs(abs(unitary[0][i, j])**2 - abs(unitary[1][i, j])**2)
                   for i, j, _ in pairs[grid[0]])
    separation = min(scales)*margin
    assert observed > separation*difference
    return margin, separation, observed


def verify():
    geometry["study"]["source"]["native"]["refresh_geometry"]()
    grids = geometry["six"]["grids"]
    for scale, options in ((37257, (632, 804)), (78597, (632, 724, 804))):
        results = [grid_bounds(g) for g in grids(scale, options)]
        margin, separation, actual = (min(row) for row in zip(*results))
        assert separation > arb("6.27e-37" if scale == 37257 else "1.20e-30")
        print("尺寸、归一后分离下界、原始概率分离下界、36与37号实测概率差下界",
              {37257:43,78597:37}[scale], margin.str(12), separation.str(12), actual.str(12))


if __name__ == "__main__":
    verify()
