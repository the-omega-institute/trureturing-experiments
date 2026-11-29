"""积分一个复高斯场后，对有限正密度耦合的精确二次核重算九味规范阈值。"""

from functools import cache, partial
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, arb_mat

root = Path(__file__).resolve().parent
model = run_path(str(root / "ch39-nine-yukawa-finite-matching.py"))
normalized_stiffness = run_path(str(root / "ch39-refined-nine-thresholds.py"))["normalized_stiffness"]


@cache
def density_kernel(scale, zero, far):
    a = normalized_stiffness(scale, zero, far)
    n = a.nrows()
    eye = acb_mat([[int(i == j) for j in range(n)] for i in range(n)])
    cov = (a+4*eye).inv()
    diagonal = [cov[i, i] for i in range(n)]
    assert all(v.imag.contains(0) and v.real > 0 for v in diagonal)
    return a, tuple(v.real for v in diagonal)


def density_spectrum(coupling, scale, zero, far):
    base, diagonal = density_kernel(scale, zero, far)
    a = acb_mat(base)
    n = a.nrows()
    for i in range(n):
        a[i, i] += coupling*diagonal[i]
    vals = a.eig(multiple=True)
    assert all(v.real > 0 and v.imag.contains(0) for v in vals)
    ordered = sorted((v.real for v in vals), key=lambda x:float(x.mid()))
    return ordered


@cache
def shifted_masses(denominator, scale, zero, far):
    ordered = density_spectrum(arb(1)/denominator, scale, zero, far)
    assert all(v < 16 for v in ordered[:9]) and all(v > 100000 for v in ordered[9:])
    return [v.log()/2 for v in ordered[:10]]


def verify():
    flow, rg = model["flow"], model["rg"]
    prefix, _ = flow["advance"](flow["initial"](), flow["prefix_time"], rg["G0"],
                                [2*b/rg["loop"] for b in rg["beta"]])
    options = [[g for n in range(len(classes)+1) for g in combinations(classes, n)]
               for classes in ((632, 804), (632, 724, 804))]
    for denominator in (1000, 100):
        large_readings = {}
        results = {42: [], 43: []}
        masses = partial(shifted_masses, denominator)
        for small, large in product(*options):
            raw = model["matching_rows"](small, large, range(36, 44), prefix, large_readings, masses)
            rows = [[v*k for v, k in zip(row, [10**12]*3+[10**22]*3+[10**12])] for row in raw]
            basis = arb_mat([r[:6] for r in rows[:6]]).det()
            assert not basis.contains(0)
            for z in results:
                final = arb_mat([*rows[:6], rows[z-36]]).det()/(10**12*basis)
                assert not final.contains(0), (denominator, small, large, z, final)
                results[z].append(final)
        for z, values in results.items():
            lower, upper, negative = {42: ("1.63e-13", "6e-12", 28),
                                      43: ("8.04e-14", "4.19e-12", 20)}[z]
            assert len(values) == 32 and sum(v < 0 for v in values) == negative
            assert all(arb(lower) < abs(v) < arb(upper) for v in values)
            print("密度耦合分母、目标高度、残差绝对值范围与负值数", denominator, z,
                  min(abs(v).lower() for v in values), max(abs(v).upper() for v in values),
                  sum(v < 0 for v in values), flush=True)


if __name__ == "__main__":
    verify()
