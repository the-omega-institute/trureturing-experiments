"""全耦合区间内以逐元插值检验八行的相容性。"""

from concurrent.futures import ProcessPoolExecutor
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

wide = run_path(str(Path(__file__).with_name("ch39-shell-wide-analytic-disc.py")))
prior = wide["prior"]
center = wide["center"]
radius = wide["radius"]
nodes = 40


def sample(index):
    x = (arb.pi()*(2*index+1)/(2*nodes)).cos()
    return [value.str(55) for grid in prior["matching_grids"](center*(1+x))
            for row in grid for value in row]


def full_table(workers):
    if workers == 1:
        return list(map(sample, range(nodes)))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(sample, range(nodes)))


def contour_error(bound, radius, width, count):
    return 2*bound*radius/(radius-width)*(width/(2*(radius-width)))**count


def transform(count):
    return arb_mat([[(arb.pi()*k*(2*j+1)/(2*count)).cos()*(1 if k == 0 else 2)/count
                     for j in range(count)] for k in range(count)])


def entry_polynomials(samples, bound):
    intervals = [[arb(v) for v in record] for record in samples]
    coefficients = transform(nodes)*arb_mat([[v.mid() for v in row] for row in intervals])
    tail = contour_error(bound, radius, center, nodes)
    errors = [arb(0, (tail+arb(2*nodes-1).sqrt()*max(v.rad() for v in col)).upper())
              for col in zip(*intervals)]
    return coefficients, errors


def local_determinants(coupling, coefficients, errors):
    x = coupling/center-1
    values = [arb(1), x]
    for _ in range(2, nodes):
        values.append(2*x*values[-1]-values[-2])
    entries = (arb_mat([values])*coefficients).entries()
    rows = [v+error for v, error in zip(entries, errors)]
    result = []
    cofactors = []
    for start in range(0, len(rows), 56):
        six = [rows[p:p+7] for p in range(start, start+42, 7)]
        augmented = [six+[rows[p:p+7]] for p in (start+42, start+49)]
        result.append([arb_mat(matrix).det() for matrix in augmented])
        shared = arb_mat([row[:6] for row in six]).det()
        cofactors.append(shared)
        for matrix in augmented:
            matching = [row[:6] for row in matrix]
            cofactors.extend(arb_mat(matching[:i]+matching[i+1:]).det() for i in range(6))
    return result, cofactors


def cofactor_sums(values, tail):
    count = len(values)
    coefficients = transform(count)*arb_mat([[v.mid() for v in row] for row in values])
    errors = [arb(2*count-1).sqrt()*max(v.rad() for v in col)+tail for col in zip(*values)]
    bounds = [sum(abs(coefficients[k, j]) for k in range(count))+e for j, e in enumerate(errors)]
    sums = []
    for start in range(0, len(bounds), 13):
        shared, *rest = bounds[start:start+13]
        sums.append((shared+max(sum(rest[:6]), sum(rest[6:]))).upper())
    assert all(v > 0 for v in sums)
    return sums


def verify_samples(samples):
    bound = prior["crossing"]["complex_bound"](arb(".008"))
    coefficients, errors = entry_polynomials(samples, bound)
    # 各子窗的圆盘都位于已经逐根隔离的同一个大圆盘内。
    inner_radius = radius-center
    edges = [arb(0), arb(3)/10**8]
    while edges[-1] < 2*center:
        edges.append(min(2*center, 2*edges[-1]))
    minima = []
    residuals = []
    for left, right in zip(edges, edges[1:]):
        width = (right-left)/2
        midpoint = (right+left)/2
        count = 2
        while contour_error(factorial(7)*bound**7, inner_radius, width, count) > arb("1e-140"):
            count += 1
        table = []
        minors = []
        for j in range(count):
            x = (arb.pi()*(2*j+1)/(2*count)).cos()
            dets, cofactors = local_determinants(midpoint+width*x, coefficients, errors)
            table.append(dets)
            minors.append(cofactors)
        tail = contour_error(factorial(7)*bound**7, inner_radius, width, count)
        lower, _ = prior["separate_pairs"](table, tail)
        minima.append(min(lower))
        scales = cofactor_sums(minors, contour_error(factorial(6)*bound**6, inner_radius, width, count))
        scaled = [[[v/scale for v in pair] for pair, scale in zip(row, scales)] for row in table]
        residual, _ = prior["separate_pairs"](scaled, tail/min(scales))
        residuals.append(min(residual))
        print("子窗、节点数、共同下界", left.str(5), right.str(5), count,
              min(lower).str(7), min(residual).str(7), flush=True)
    assert min(minima) > arb("8e-133") and min(residuals) > arb("6.5e-19")
    print("完整耦合区间的行列式与八行最坏残差下界", min(minima), min(residuals), flush=True)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=1)
    wide["verify"]()
    prior["crossing"]["analytic"]["uniform_running"]()
    verify_samples(full_table(parser.parse_args().workers))
