"""五等分相位格的全格 Wilson 惯性证书，仅由有限代数输入生成。"""
import os
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

from itertools import product
from math import comb
from pathlib import Path
from runpy import run_path
from fractions import Fraction

import numpy as np
from flint import acb, acb_mat, arb, ctx, fmpq

ROOT = Path(__file__).resolve().parent
closed = run_path(str(ROOT / "ch39-closed-five-link-three-clock38.py"))
prior = closed["prior"]
N, STEPS = closed["N"], closed["STEPS"]
shift = closed["shift"]


def poly(coefficients, x):
    result = 0
    for coefficient in reversed(coefficients):
        result = result*x + coefficient
    return result


def primitive13():
    # P(t)=1+sum_{j=1}^6 S_j(t), S_0=2, S_1=t,
    # S_{j+1}=t*S_j-S_{j-1}; S_j(z+1/z)=z^j+z^-j.
    p = (-1, 3, 6, -4, -5, 1, 1)
    lo, hi = Fraction(177, 100), Fraction(178, 100)
    assert poly(p, lo) < 0 < poly(p, hi)
    shifted = [sum(p[j]*comb(j, k)*lo**(j-k)
                   for j in range(k, len(p))) for k in range(len(p))]
    # P(lo+y) 严格递增于 y>=0，故隔离区间内有全体实根中最大者。
    assert all(c > 0 for c in shifted[1:])
    for _ in range(ctx.prec + 16):
        mid = (lo+hi)/2
        if poly(p, mid) < 0:
            lo = mid
        else:
            hi = mid
    assert poly(p, lo) < 0 < poly(p, hi)
    center, radius = (lo+hi)/2, (hi-lo)/2
    t = arb(fmpq(center.numerator, center.denominator),
            fmpq(radius.numerator, radius.denominator))
    assert t > 0 and t < 2
    return acb(t/2, (1-t*t/4).sqrt())


def powers(root, order):
    result = [acb(1)]
    for _ in range(1, order):
        result.append(result[-1]*root)
    return result


def spin_coefficients():
    # s=0，内部线是单位链。直接用 Pauli 与单纯形方向生成四维自旋。
    eye = acb_mat([[1, 0], [0, 1]])
    pauli = [acb_mat([[0, 1], [1, 0]]),
             acb_mat([[0, -1j], [1j, 0]]),
             acb_mat([[1, 0], [0, -1]])]
    identity = acb_mat(np.eye(4, dtype=int).tolist())
    g5 = acb_mat(np.diag([1, 1, -1, -1]).tolist())
    coeff = []
    for j, row in enumerate(((1,1,1), (1,-1,-1), (-1,1,-1),
                             (-1,-1,1), (0,0,0))):
        up = eye*((-1 if j<4 else 4)/(2*arb(5).sqrt()))
        up += acb(0, 1)*sum((p*k for p,k in zip(pauli,row)), acb_mat(2,2))/2
        gamma = acb_mat(4,4)
        for s,t in product(range(2), repeat=2):
            gamma[s,t+2] = up[s,t]
            gamma[t+2,s] = up[s,t].conjugate()
        coeff.append(g5*(gamma-identity)/2)
    return g5, coeff


def green_compression(sites, roots, g5, coeff):
    spin = [g5] + [(c-c.conjugate().transpose())*acb(0,1) for c in coeff]
    green = prior["original"]["green_table"](roots, spin)
    blocks = {}
    size = 4*len(sites)
    g = acb_mat(size, size)
    for i,x in enumerate(sites):
        for j,y in enumerate(sites):
            delta = tuple(u-v for u,v in zip(x,y))
            if delta not in blocks:
                blocks[delta] = green(delta)
            block = blocks[delta]
            for s,t in product(range(4), repeat=2):
                g[4*i+s,4*j+t] = block[s,t]
    return g


def inverse_certificate(g):
    candidate = np.linalg.inv(np.array(g.tolist(), dtype=complex))
    x = acb_mat(((candidate+candidate.conj().T)/2).tolist())
    residual = -(g*x)
    for i in range(g.nrows()):
        residual[i,i] += 1
    norm = closed["inf_norm"]
    r = norm(residual)
    assert r < arb(1)/10**8
    error = norm(x)*r/(1-r)
    assert error < arb(1)/10**6
    return x, error


def defect(base, edges, offset, coeff, roots, a, b):
    mat = base*1
    for (x,j),(p,q) in edges.items():
        i, l = offset[x], offset[shift(x, STEPS[j])]
        hop = coeff[j]*(roots[(p*a+q*b)%5]-1)
        for s,t in product(range(4), repeat=2):
            mat[i+s,l+t] += hop[s,t]
            mat[l+t,i+s] += hop[s,t].conjugate()
    return mat


def verify():
    ctx.prec = 128
    edges, sites = closed["paths"]()
    assert len(sites) == 259 and len(edges) == 425
    slopes = [max(abs(p)+abs(q) for (x,j),(p,q) in edges.items() if j==k)
              for k in range(5)]
    assert slopes == [3,3,2,2,5]
    roots13 = powers(primitive13(), 13)
    sqrt5 = arb(5).sqrt()
    roots5 = powers(acb((sqrt5-1)/4, ((5+sqrt5)/8).sqrt()), 5)
    g5, coeff = spin_coefficients()
    g = green_compression(sites, roots13, g5, coeff)
    print("全 13^4 Fourier 纤维的 259 站压缩完成", flush=True)
    base, error = inverse_certificate(g)
    del g
    inertia_gap = prior["inertia_gap"]
    free, free_gap = inertia_gap(base)
    assert free == [518,518] and free_gap > error
    print("自由 Schur 惯性", free, "逆误差上界", error.upper().str(12),
          "真实隙下界", (free_gap-error).lower().str(12), flush=True)

    offset = {x:4*i for i,x in enumerate(sites)}
    expected = {(0,1):0, (0,2):0, (1,0):0, (2,0):0}
    expected.update({(a,b):f for a,row in ((1,(3,0,2,0)), (2,(1,0,2,0)))
                     for b,f in zip((1,2,4,3), row)})
    table = {(0,0):0}
    gaps = {(0,0):free_gap-error}
    for (a,b), want in expected.items():
        mat = defect(base, edges, offset, coeff, roots5, a, b)
        counts, gap = inertia_gap(mat)
        index = counts[0]-free[0]
        true_gap = gap-error
        assert index == want and true_gap > 0
        print((a,b), "负正惯性", counts, "F", index,
              "真实 Schur 隙 >", true_gap.lower().str(12), flush=True)
        # 电荷共轭同时反号给精确等谱，涵盖余下十二点。
        table[a,b] = table[(-a)%5,(-b)%5] = index
        gaps[a,b] = gaps[(-a)%5,(-b)%5] = true_gap
    assert len(table) == 25
    width = arb(1)/10**6
    assert all(gap > 3*2*sum(slopes)*width for gap in gaps.values())
    print("相位格（行 a，列 b，均按 0,1,2,3,4 排列）", flush=True)
    for a in range(5):
        print([table[a,b] for b in range(5)], flush=True)

    nonzero = plus3 = singlet = five = spin_parity = 0
    for (a,b), f in table.items():
        f2 = table[2*a%5, 2*b%5]
        f3 = table[3*a%5, 3*b%5]
        assert f2 == f3
        weighted = 6*f-15*f2+6*f3
        assert (weighted == 0) == (f == 0 and f2 == 0)
        delta = f3-3*f2+3*f
        nonzero += f != 0
        plus3 += f == 3
        singlet += delta == 0
        five += f2 == 4*f and f3 == 9*f
        spin_parity += delta%2 == 0
    assert (nonzero, plus3, singlet, five, spin_parity) == (8,2,9,9,21)
    print("非零、正三、T4 单态相容、五表示二次律相容、自旋奇偶相容",
          nonzero, plus3, singlet, five, spin_parity, flush=True)
    print("逐点三种荷同时保持的双角半宽", width.str(10), flush=True)


if __name__ == "__main__":
    verify()
