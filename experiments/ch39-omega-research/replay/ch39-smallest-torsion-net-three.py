"""原严格闭合单位荷双钟族的最小共同有限阶证书。"""
import os
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

from itertools import product
from math import gcd, lcm
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
fifth = run_path(str(ROOT / "ch39-fifth-root-index-torus.py"))
closed = fifth["closed"]

# 各非轴反号轨道只计算字典序最小的代表。
EXPECTED = {
    1: {},
    2: {(1, 1): 0},
    3: {(1, 1): 4, (1, 2): 2},
    4: {(1, 1): 2, (1, 2): 0, (1, 3): 2, (2, 1): 0, (2, 2): 0},
    5: {(1, 1): 3, (1, 2): 0, (1, 3): 0, (1, 4): 2,
        (2, 1): 1, (2, 2): 0, (2, 3): 0, (2, 4): 2},
}


def clock_roots():
    sqrt5 = arb(5).sqrt()
    generators = {
        1: acb(1),
        2: acb(-1),
        3: acb(-1, arb(3).sqrt())/2,
        4: acb(0, 1),
        5: acb((sqrt5-1)/4, ((5+sqrt5)/8).sqrt()),
    }
    return {n: fifth["powers"](root, n) for n, root in generators.items()}


def perturbed_schur(base, edges, offset, coeff, roots, a, b):
    n = len(roots)
    mat = base*1
    for (x, direction), (p, q) in edges.items():
        start = offset[x]
        end = offset[closed["shift"](x, closed["STEPS"][direction])]
        hop = coeff[direction]*(roots[(p*a+q*b) % n]-1)
        for i, j in product(range(4), repeat=2):
            mat[start+i, end+j] += hop[i, j]
            mat[end+j, start+i] += hop[i, j].conjugate()
    return mat


def exact_order(n, a, b):
    return lcm(n//gcd(n, a), n//gcd(n, b))


def verify():
    ctx.prec = 128
    assert closed["N"] == 13
    edges, sites = closed["paths"]()
    assert len(sites) == 259 and len(edges) == 425
    slopes = [max(abs(p)+abs(q) for (_, direction), (p, q) in edges.items()
                  if direction == j) for j in range(5)]
    assert slopes == [3, 3, 2, 2, 5]
    lipschitz = 2*sum(slopes)
    roots13 = fifth["powers"](fifth["primitive13"](), 13)
    g5, coeff = fifth["spin_coefficients"]()
    green = fifth["green_compression"](sites, roots13, g5, coeff)
    base, error = fifth["inverse_certificate"](green)
    del green
    inertia_gap = closed["prior"]["inertia_gap"]
    free, free_gap = inertia_gap(base)
    assert free == [518, 518] and free_gap > error
    print("free Schur inertia", free, "inverse error upper", error.upper().str(12),
          "free Schur gap lower", (free_gap-error).lower().str(12), flush=True)

    offset = {x: 4*i for i, x in enumerate(sites)}
    exact_three = []
    above_two = []
    width = arb(1)/10**6
    covered = 0
    for n, roots in clock_roots().items():
        non_axis = set(product(range(1, n), repeat=2))
        representatives = {(a, b) for a, b in non_axis if
                           (a, b) <= ((-a) % n, (-b) % n)}
        assert representatives == EXPECTED[n].keys()
        table = {}
        for a, b in sorted(representatives):
            mat = perturbed_schur(base, edges, offset, coeff, roots, a, b)
            counts, candidate_gap = inertia_gap(mat)
            gap = candidate_gap-error
            index = counts[0]-free[0]
            print(f"N={n} ({a},{b}) order={exact_order(n, a, b)} inertia={counts}"
                  f" F={index} Schur gap lower={gap.lower().str(12)}", flush=True)
            assert gap > 0 and index == EXPECTED[n][a, b]
            if index > 2:
                assert gap > lipschitz*width
            for point in {(a, b), ((-a) % n, (-b) % n)}:
                table[point] = index
        assert table.keys() == non_axis
        covered += len(table)
        print(f"N={n} certified non-axis grid entries={len(table)}", flush=True)
        for (a, b), index in sorted(table.items()):
            order = exact_order(n, a, b)
            if index == 3:
                exact_three.append((order, n, a, b))
            if index > 2:
                above_two.append((order, n, a, b))

    assert covered == 30
    assert exact_three == [(5, 5, 1, 1), (5, 5, 4, 4)]
    assert above_two == [(3, 3, 1, 1), (3, 3, 2, 2), *exact_three]
    print("least exact order for F=+3", min(item[0] for item in exact_three),
          "witnesses (order,N,a,b)", exact_three, flush=True)
    print("least exact order for F>2", min(item[0] for item in above_two),
          "witnesses through order 5 (order,N,a,b)", above_two, flush=True)
    print("certified unit-charge angle half-width in radians", width.str(10), flush=True)


if __name__ == "__main__":
    verify()
