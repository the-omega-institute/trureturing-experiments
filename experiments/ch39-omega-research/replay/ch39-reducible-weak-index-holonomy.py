"""检验原五步的电荷共轭，以及十三格上加入共同超荷后的奇指数反例。"""
from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
source = run_path(str(ROOT / "ch39-weyl-full-clock-endpoint.py"))
N = 13
M = N*N


def magnetic_kernel():
    mass, lifted = source["transport"](None)
    coeff = [acb_mat([[a[2*i, 2*j] for j in range(4)] for i in range(4)]) for a in lifted]
    jspin = acb_mat([[0, 1], [-1, 0]])
    conjugator = source["kron"](source["eye"](2), jspin)
    assert conjugator*conjugator.conjugate() == -source["eye"](4)
    for a in coeff:
        residue = conjugator*a.conjugate()*source["adj"](conjugator) - a
        assert all(z.contains(0) and abs(z) < arb("1e-40") for z in residue.entries())
    roots = [acb(0, 2*arb.pi()*i/N).exp() for i in range(N)]
    h = acb_mat(4*M, 4*M)
    for x, z in product(range(N), repeat=2):
        p = N*x+z
        for i in range(4):
            h[i*M+p, i*M+p] += mass[2*i, 2*i]
        # 在 p2=p4=0 扇区，有 S⊗1, C⊗1, 1⊗S, 1⊗C 和四项积的伴随。
        edges = [((x+1)%N, z, 0), (x, z, x), (x, (z+1)%N, 0), (x, z, z),
                 ((x-1)%N, (z-1)%N, -x-z)]
        for a, (u, v, phase) in zip(coeff, edges):
            end = N*u+v
            for i, j in product(range(4), repeat=2):
                hop = a[i, j]*roots[phase % N]
                row, col = i*M+p, j*M+end
                h[row, col] += hop
                h[col, row] += hop.conjugate()
    return h


def inertia(h):
    eigenvalues, vectors = np.linalg.eigh(np.array(h.tolist(), dtype=complex))
    counts = []
    for sign in (-1, 1):
        trial = acb_mat(vectors[:, sign*eigenvalues > 0].tolist())
        # 双精度列只提议子空间；用区间合同矩阵证明该子空间严格定号。
        compressed = trial.conjugate().transpose()*(sign*(h*trial)-arb(".01")*trial)
        n = compressed.nrows()
        lower = min((compressed[i, i].real - sum(abs(compressed[i, j])
                     for j in range(n) if j != i)).lower() for i in range(n))
        assert lower > 0
        counts.append(n)
        print("定号方向、独立列数、移去 0.01 后 Gershgorin 下界", sign, n, lower.str(12))
    assert sum(counts) == h.nrows()
    return tuple(counts)


def verify():
    ctx.prec = 320
    h = magnetic_kernel()
    determinant = h.det()
    print("676 阶单线块行列式", determinant.str(10), flush=True)
    assert determinant.imag.contains(0) and determinant.real < 0
    assert M == 169 and M % 2 and h.nrows() // 2 == 338
    ctx.prec = 160
    negatives, positives = inertia(h)
    assert (negatives, positives) == (341, 335)
    block_index = (negatives-positives)//2
    assert block_index == 3 and M*block_index == 507
    print("单个磁块、十三格磁单线与带超荷双重态的净指数", block_index, 507, 507)


if __name__ == "__main__":
    verify()
