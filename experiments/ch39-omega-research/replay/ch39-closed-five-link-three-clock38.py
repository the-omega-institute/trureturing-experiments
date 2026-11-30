"""同一局部双钟纹理的严格闭合第五链：实际第 37 与 38 枚的完整格指数。"""
from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
prior = run_path(str(ROOT / "ch39-rh-driven-local-index-certificate.py"))
patches = run_path(str(ROOT / "ch39-closed-five-link-three-patches.py"))
N, STEPS, SHAPE = patches["N"], patches["STEPS"], prior["SHAPE"]
shift = patches["shift"]


def paths():
    box = set(product(*(range(d) for d in SHAPE)))
    edges = {}
    for x in sorted(box):
        for j in range(4):
            if shift(x, STEPS[j]) in box:
                p, q = prior["search"]["addresses"](x, j, SHAPE, "symmetric")
                if p or q:
                    edges[x, j] = p, -q
    assert len(edges) == 290
    for x in product(range(N), repeat=4):
        y, s, t = x, 0, 0
        for j in range(4):
            p, q = edges.get((y, j), (0, 0))
            s, t = s+p, t+q
            y = shift(y, STEPS[j])
        assert shift(y, STEPS[4]) == x
        if s or t:
            edges[y, 4] = -s, -t
    assert len(edges) == 425
    sites = sorted({y for x, j in edges for y in (x, shift(x, STEPS[j]))})
    assert len(sites) == 259
    return edges, sites


def inf_norm(matrix):
    return max(sum(abs(matrix[i, j]) for j in range(matrix.ncols())).upper()
               for i in range(matrix.nrows()))


def base_candidate(sites):
    g, coeff = prior["local_green"](np.asarray(sites))
    candidate = np.linalg.inv(np.array(g.tolist(), dtype=complex))
    x = acb_mat(((candidate+candidate.conj().T)/2).tolist())
    residual = -(g*x)
    for i in range(g.nrows()):
        residual[i, i] += 1
    r = inf_norm(residual)
    assert r < arb("1e-8")
    error = inf_norm(x)*r/(1-r)
    assert error < arb("1e-6")
    return x, error, coeff


def verify():
    ctx.prec = 128
    edges, sites = paths()
    base, error, coeff = base_candidate(sites)
    free, free_gap = prior["inertia_gap"](base)
    assert free == [518, 518] and free_gap > error
    print("自由压缩的负、正惯性和近似逆误差上界", free, error.upper().str(12), flush=True)
    offset = {x: 4*i for i, x in enumerate(sites)}
    lipschitz = [max(abs(p)+abs(q) for (x, j), (p, q) in edges.items() if j == k)
                 for k in range(5)]
    assert lipschitz == [3, 3, 2, 2, 5]
    for index, expected in ((37, 2), (38, 3)):
        a, b = prior["search"]["clocks"](index)
        mat = base*1
        for (x, j), (p, q) in edges.items():
            i, l = offset[x], offset[shift(x, STEPS[j])]
            hop = coeff[j]*(acb(0, p*a+q*b).exp()-1)
            for s, t in product(range(4), repeat=2):
                mat[i+s, l+t] += hop[s, t]
                mat[l+t, i+s] += hop[s, t].conjugate()
        counts, gap = prior["inertia_gap"](mat)
        width = arb(3)/10000
        assert gap-error > 2*sum(lipschitz)*width
        assert counts[0]-free[0] == expected
        phases = [acb(0, v).exp().arg() for v in (a, b)]
        assert abs(phases[0]) > width and abs(phases[0]) + width < arb.pi()
        print(index, "负正惯性、完整净指数、Schur 谱隙下界、两角主值",
              counts, expected, (gap-error).lower().str(10), [z.str(15) for z in phases], flush=True)
    print("第38枚附近正反两个净三方盒的归一面积", (2*(width/arb.pi())**2).str(14))


if __name__ == "__main__":
    verify()
