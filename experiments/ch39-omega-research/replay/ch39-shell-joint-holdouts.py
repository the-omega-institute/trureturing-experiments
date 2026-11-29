"""检验极小密度耦合区间内全部网格的第42与43枚留出行。"""

from concurrent.futures import ProcessPoolExecutor
from functools import cache
from itertools import combinations, product
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

crossing = run_path(str(Path(__file__).with_name("ch39-shell-heldout-crossing.py")))
model = crossing["model"]
half_width = arb(15)/10**9
radius = crossing["radius"]
nodes = 34
options = [[g for n in range(len(cl)+1) for g in combinations(cl, n)]
           for cl in ((632, 804), (632, 724, 804))]


def matching_grids(coupling):
    @cache
    def masses(scale, zero, far):
        values = model["density_spectrum"](coupling, scale, zero, far)
        return [v.log()/2 for v in values[:10]]

    large_readings = {}
    for small, large in product(*options):
        rows = list(model["model"]["matching_rows"](small, large, range(36, 44),
                    crossing["prefix_matrices"](), large_readings, masses))
        yield rows


def grid_sample(index):
    x = (arb.pi()*(2*index+1)/(2*nodes)).cos()
    return [[arb_mat(rows[:6]+[r]).det().str(55) for r in rows[-2:]]
            for rows in matching_grids(half_width*(1+x))]


def nodes_table(workers):
    if workers == 1:
        return list(map(grid_sample, range(nodes)))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(grid_sample, range(nodes)))


def verify_table(rows):
    crossing["analytic"]["uniform_running"]()
    entry_bound = crossing["complex_bound"]()
    contour_error = (factorial(7)*entry_bound**7*radius/(radius-half_width)
                     *(2*half_width/(radius-half_width))**nodes)
    worst, deepest = separate_pairs(rows, contour_error)
    assert min(worst) > arb("8e-133")
    print("覆盖32对网格的角区间数及最细等分数", len(worst), deepest)
    print("两行列式最大绝对值的全窗共同下界", min(worst), flush=True)


def separate_pairs(rows, contour_error):
    count = len(rows)
    cosines = [[(arb.pi()*k*(2*j+1)/(2*count)).cos() for j in range(count)] for k in range(count)]

    def cell_basis(index, parts):
        theta = arb.pi()*arb(index).union(index+1)/parts
        return [(k*theta).cos() for k in range(count)]

    initial_parts = 256
    initial_cells = [cell_basis(j, initial_parts) for j in range(initial_parts)]
    worst = []
    deepest = 0
    for i, meshes in enumerate(product(*options)):
        polynomials = []
        for column in range(2):
            values = [arb(row[i][column]) for row in rows]
            mids = [v.mid() for v in values]
            coefficients = [sum(v*c for v, c in zip(mids, row))*(1 if k == 0 else 2)/count
                            for k, row in enumerate(cosines)]
            # 各基数多项式的绝对值和不超过 sqrt(2n−1)，由离散余弦正交性。
            error = arb(2*count-1).sqrt()*max(v.rad() for v in values)+contour_error
            polynomials.append((coefficients, arb(0, error.upper())))

        pending = [(j, initial_parts, step) for j, step in enumerate(initial_cells)]
        while pending:
            index, parts, step = pending.pop()
            deepest = max(deepest, parts)
            bounds = [sum(c*b for c, b in zip(coefficients, step))+error
                      for coefficients, error in polynomials]
            lower = max(v.abs_lower() for v in bounds)
            if lower > 0:
                worst.append(lower)
            else:
                assert parts < 2**20, (meshes, index, parts, bounds)
                children = (2*index, 2*index+1)
                pending.extend((j, 2*parts, cell_basis(j, 2*parts)) for j in children)
    return worst, deepest


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=1)
    verify_table(nodes_table(parser.parse_args().workers))
