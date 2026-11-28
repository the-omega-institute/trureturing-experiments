"""核查第275个零点的必要概率与省去它时所有谐波实坐标的最小残差。"""
import json
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, ctx

root = Path(__file__).resolve().parent
cutoff = run_path(str(root/"ch39-actual-clock-face-cutoff.py"))


def mass_bound(coords, basis, sign):
    # 将待极小化的目标取为正或负的第275项概率。
    columns = [[arb(1), *v] for v in coords]
    matrix = arb_mat([columns[n-1] for n in basis]).transpose()
    rhs = arb_mat([[1]]+[[0]]*168)
    objective = [sign*int(n == 275) for n in range(1, 276)]
    weights = matrix.solve(rhs).entries()
    dual = matrix.transpose().solve(arb_mat([[objective[n-1]] for n in basis])).entries()
    assert len(set(basis)) == 169 and 275 in basis and min(weights) > 0
    for n, values in enumerate(columns, 1):
        if n not in basis:
            assert sum(x*y for x, y in zip(dual, values)) < objective[n-1]
    mass = weights[basis.index(275)]
    assert (sign*mass).overlaps(dual[0])
    return mass


def minimum_residue(coords, basis, active):
    # 正负168个实坐标共336行。活跃行给达到同一误差的线性方程。
    assert len(set(basis)) == len(set(active)) == 168 and max(basis) <= 274
    rows = [list(r) for r in zip(*coords[:274])]
    rows += [[-x for x in r] for r in rows]
    block = [[rows[i][n-1] for n in basis]+[-1] for i in active]
    mat = arb_mat([[1]*len(basis)+[0], *block])
    p = mat.solve(arb_mat([[1]]+[[0]]*len(active))).entries()
    weights, dist = p[:-1], p[-1]
    assert min(weights) > 0 and dist > 0
    for i, row in enumerate(rows):
        if i not in active:
            assert sum(w*row[n-1] for w, n in zip(weights,basis)) < dist
    # 转置方程给活跃行的非负混合。该混合在所有样本点都至少为 dist。
    dual = mat.transpose().solve(arb_mat([[0]]*len(basis)+[[1]])).entries()
    coeffs = [-x for x in dual[1:]]
    assert min(coeffs) > 0 and dist.overlaps(dual[0]) and sum(coeffs).contains(1)
    for n in range(1,275):
        if n not in basis:
            assert sum(c*rows[i][n-1] for c,i in zip(coeffs,active)) > dual[0]
    return dist


def verify():
    ctx.prec = 256
    cert = json.loads((root/"ch39-actual-clock-face-margin.json").read_text())
    coords = list(cutoff["coordinates"](275))
    low = mass_bound(coords, cert["min"], 1)
    high = mass_bound(coords, cert["max"], -1)
    dist = minimum_residue(coords, cert["support"], cert["rows"])
    assert arb(".00447538354") < low < arb(".00447538355")
    assert arb(".01527030167") < high < arb(".01527030168")
    assert arb(".00054470830") < dist < arb(".00054470832")
    print("第275个编号的概率锐界与前274个编号的实坐标误差", *(x.str(15) for x in (low, high, dist)))


if __name__ == "__main__":
    verify()
