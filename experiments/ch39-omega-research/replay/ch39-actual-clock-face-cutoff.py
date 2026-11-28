"""只用实际零点的双钟相位平均所有 84 个带钟谐波，核查首个可行编号。"""
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

root = Path(__file__).resolve().parent
static = run_path(str(root/"ch39-static-face-color-preparation.py"))


def frequency_vectors():
    flows = {(clock[724], clock[804]) for length in (3, 4)
             for _, _, clock in static["cycle_products"](length)}
    return sorted({(k*i, k*j) if (i, j) > (0, 0) else (-k*i, -k*j)
                   for i, j in flows if i or j for k in range(1, 12)})


def verify():
    ctx.prec = 256
    proof = json.loads((root/"ch39-actual-clock-face-cutoff.json").read_text())
    nodes, dual = proof["numbers"], proof["dual"]
    assert len(nodes) == len(set(nodes)) == 169 and max(nodes) == 275 and min(nodes) >= 1
    vectors = frequency_vectors()
    assert len(vectors) == 84 and len(dual) == 168
    geo = static["shell"]["geo"]
    a, b = geo["a"], geo["b"]
    speeds = [i*a+j*b for i,j in vectors]
    columns, excluded = [], []
    for n, zero in enumerate(acb.zeta_zeros(1, max(nodes)), 1):
        values = [acb(0, w*zero.imag).exp() for w in speeds]
        coords = [z.real for z in values]+[z.imag for z in values]
        if n in nodes:
            columns.append([arb(1), *coords])
        if n < max(nodes):
            excluded.append(sum(d*x for d,x in zip(dual,coords)))
    assert nodes == sorted(nodes) and min(v.lower() for v in excluded) > 9992
    matrix = arb_mat(columns).transpose()
    rhs = arb_mat([[1]]+[[0]]*(len(nodes)-1))
    masses = matrix.solve(rhs).entries()
    assert min(v.lower() for v in masses) > arb(".0000349")
    assert max(v.rad() for v in masses) < arb("1e-36")
    assert sum(masses).contains(1)
    print("最高必需编号、正权个数、最小权、前274点的分离多项式最小值",
          max(nodes), len(nodes), min(masses).str(15), min(excluded).str(15))


if __name__ == "__main__":
    verify()
