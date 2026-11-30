"""第五步固定为四个坐标输运乘积的伴随，完整十三格上的一至三处局部指数。"""
from functools import cache
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
prior = run_path(str(ROOT / "ch39-full-index-three-local-patches.py"))
N, STEPS = prior["SIZE"], prior["STEPS"]
CENTERS = [(0, 0, 0, 0), (4, 4, 4, 4), (8, 8, 8, 8)]
# 起点、坐标步序号（从零数）、十三次单位根的指数。
PATCH = [((0, 0, 0, 0), 1, 5), ((0, 1, 0, 0), 0, 5),
         ((1, 1, 0, 0), 2, 9), ((1, 1, 0, 0), 3, 5),
         ((1, 1, 0, 1), 2, 5)]


def shift(x, step):
    return tuple((a+b) % N for a, b in zip(x, step))


def closed_edges(count):
    coords = {(shift(c, x), j): k for c in CENTERS[:count] for x, j, k in PATCH}
    assert len(coords) == 5*count
    edges = [(x, j, k) for (x, j), k in coords.items()]
    # 枚举全部前向四步路径。T5 的起点在四步末端，系数取沿途乘积的共轭。
    for x in product(range(N), repeat=4):
        y, power = x, 0
        for j in range(4):
            power += coords.get((y, j), 0)
            y = shift(y, STEPS[j])
        assert shift(y, STEPS[4]) == x
        if power % N:
            edges.append((y, 4, -power % N))
    assert len(edges) == 10*count
    return edges


def verify():
    ctx.prec = 192
    roots = [acb(0, 2*arb.pi()*j/N).exp() for j in range(N)]
    _, raw = prior["source"]["transport"](None)
    coeff = [acb_mat([[a[2*i, 2*j] for j in range(4)] for i in range(4)]) for a in raw]
    chirality = acb_mat([[int(i==j)*(1 if i<2 else -1) for j in range(4)] for i in range(4)])
    spin = [chirality, *[(a-a.conjugate().transpose())*acb(0, 1) for a in coeff]]
    green = cache(prior["green_table"](roots, spin))
    for count in (1, 2, 3):
        edges = closed_edges(count)
        sites = sorted({y for x, j, _ in edges for y in (x, shift(x, STEPS[j]))})
        assert len(sites) == 12*count
        offset = {x: 4*i for i, x in enumerate(sites)}
        size = 4*len(sites)
        g = acb_mat(size, size)
        for x, y in product(sites, repeat=2):
            block = green(tuple((a-b) % N for a, b in zip(x, y)))
            for i, j in product(range(4), repeat=2):
                g[offset[x]+i, offset[y]+j] = block[i, j]
        perturb = acb_mat(size, size)
        for x, j, k in edges:
            s, t = offset[x], offset[shift(x, STEPS[j])]
            hop = coeff[j]*(roots[k]-1)
            for a, b in product(range(4), repeat=2):
                perturb[s+a, t+b] += hop[a, b]
                perturb[t+b, s+a] += hop[a, b].conjugate()
        schur = g.inv()
        old, new = prior["inertia"](schur), prior["inertia"](schur+perturb)
        print("补丁、受影响正向边与站点数，原/新 Schur 惯性（负、正），完整指数",
              count, len(edges), len(sites), old, new, new[0]-old[0], flush=True)
        assert new[0]-old[0] == count


if __name__ == "__main__":
    verify()
