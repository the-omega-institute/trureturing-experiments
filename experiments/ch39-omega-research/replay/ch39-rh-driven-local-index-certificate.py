"""认证第37枚正零点的单方盒完整净指数，并把 Schur 谱隙延拓到双角开盒。"""
import os
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
original = run_path(str(ROOT / "ch39-full-index-three-local-patches.py"))
search = run_path(str(ROOT / "ch39-rh-driven-local-index-search.py"))
SHAPE = (4,4,3,3)


def local_green(sites):
    roots = [acb(0, 2*arb.pi()*j/13).exp() for j in range(13)]
    _, hops = original["source"]["transport"](None)
    coeff = [acb_mat([[v[2*i,2*j] for j in range(4)] for i in range(4)]) for v in hops]
    g5 = acb_mat(np.diag([1,1,-1,-1]).tolist())
    spin = [g5] + [(c-c.conjugate().transpose())*acb(0,1) for c in coeff]
    green = original["green_table"](roots, spin)
    blocks = {}
    size = 4*len(sites)
    g = acb_mat(size,size)
    for i, x in enumerate(sites):
        for j, y in enumerate(sites):
            delta = tuple(int(v) for v in x-y)
            if delta not in blocks:
                blocks[delta] = green(delta)
            block = blocks[delta]
            for a,b in product(range(4), repeat=2):
                g[4*i+a,4*j+b] = block[a,b]
    return g, coeff


def local_defect(sites, edges, coeff, a, b):
    size = 4*len(sites)
    e = acb_mat(size,size)
    changed = 0
    for i,j,direction in edges:
        p,q = search["addresses"](sites[i], direction, SHAPE, "symmetric")
        angle = int(p)*a + int(q)*b
        if angle == 0:
            continue
        change = coeff[direction]*(acb(0,angle).exp()-1)
        for s,r in product(range(4), repeat=2):
            e[4*i+s,4*j+r] += change[s,r]
            e[4*j+r,4*i+s] += change[s,r].conjugate()
        changed += 1
    return e, changed


def inertia_gap(mat):
    # 浮点只提名两个子空间。用区间合同型及严格行对角占优给出认证。
    vals, vecs = np.linalg.eigh(np.array(mat.tolist(), dtype=complex))
    gap = next(arb(10)**(-j) for j in range(8) if float(10**(-j)) < min(abs(vals))*0.8)
    counts = []
    for sign in (-1,1):
        basis = vecs[:, sign*vals > 0]
        cols = acb_mat(basis.tolist())
        adj = cols.conjugate().transpose()
        shift = mat*sign
        for j in range(mat.nrows()):
            shift[j,j] -= gap
        cert = adj*(shift*cols)
        assert all(cert[i,i].real > sum(abs(cert[i,j]) for j in range(cert.ncols()) if i!=j)
                   for i in range(cert.nrows()))
        counts.append(cols.ncols())
    assert sum(counts)==mat.nrows()
    return counts, gap


def verify():
    ctx.prec = 112
    sites, edges = search["geometry"](SHAPE)
    assert len(sites) == 144
    g, coeff = local_green(sites)
    print("自由 Green 压缩完成", flush=True)
    base = g.inv()
    free, free_gap = inertia_gap(base)
    assert free == [288,288]
    print("自由 Schur 负正惯性与严格谱隙下界", free, free_gap.str(8), flush=True)
    a, b = search["clocks"](37)
    print("实际正零点 37 的双角模 2π", *((x - (x/(2*arb.pi())).floor()*2*arb.pi()).str(13) for x in (a,b)), flush=True)
    for name, x, y, wanted in (("反向第二平面", a, -b, 3), ("同向两平面", a, b, -3),
                               ("只留第一钟", a, arb(0), 0), ("只留第二钟", arb(0), -b, 0)):
        e, changed = local_defect(sites, edges, coeff, x, y)
        counts, gap = inertia_gap(base+e)
        index = counts[0]-free[0]
        assert index == wanted
        print(name, "改边数", changed, "负正惯性", counts, "局部 Schur 谱隙 >", gap.str(7),
              "全格净指数", index, flush=True)
        if index == 3:
            width = arb(1)/10**5
            assert 20*width < gap
            print("净三双角半宽", width.str(5), "RH 下相对下密度 >=", (width**2/arb.pi()**2).str(12), flush=True)


if __name__ == "__main__":
    verify()
