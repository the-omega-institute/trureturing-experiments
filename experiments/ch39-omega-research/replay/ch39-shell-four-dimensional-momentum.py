"""在周期四维二点格上计算同站密度作用的四个非零动量自能。"""

from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb

prior = run_path(str(Path(__file__).with_name("ch39-shell-joint-holdouts.py")))
model = prior["model"]
moment = arb(".9")
endpoint = arb(".01")


def free_blocks(scale, zero, far):
    a, _ = model["density_kernel"](scale, zero, far)
    size = a.nrows()
    propagators = []
    for k in range(6):
        shifted = acb_mat(a)
        for i in range(size):
            shifted[i, i] += 4*k
        propagators.append(shifted.inv())
    # 格点 r 与动量 q 表为四位向量。对称性将256项的 Fourier 合并为5类。
    weights = [[sum((-1)**((p & ((1 << r)-1)).bit_count()) for p in range(16) if p.bit_count() == j)
                for j in range(5)] for r in range(5)]
    g, c = [], []
    for row in weights:
        g.append(sum((w*h for w, h in zip(row, propagators[:5])), acb_mat(size, size))/16)
        c.append(sum((w*h for w, h in zip(row, propagators[1:])), acb_mat(size, size))/16)
    mass = 16*sum(g[0][i, i].real*c[0][i, i].real for i in range(size))
    assert arb(".8") < mass < moment
    assert model["density_spectrum"](arb(0), scale, zero, far)[0] > 1
    return a, propagators, g, c


def momentum_bounds(scale, zero, far):
    a, propagators, g, c = free_blocks(scale, zero, far)
    size = a.nrows()
    source = acb_mat([[propagators[0][i, 0]] for i in range(size)])
    adj = source.conjugate().transpose()
    norm = (adj*source)[0, 0].real
    energy = (adj*a*source)[0, 0].real/norm
    assert energy < 4
    response = []
    for gr, cr in zip(g, c):
        insertion = acb_mat([[abs(cr[i, j])**2*gr[i, j] for j in range(size)] for i in range(size)])
        coefficient = (adj*insertion*source)[0, 0]/norm
        assert coefficient.imag.contains(0)
        response.append(coefficient.real)
    return [2*sum(response[r.bit_count()] for r in range(16) if (r & ((1 << k)-1)).bit_count()%2)
            for k in range(1, 5)]


def remainder_bound():
    # 给定 T，对 S 的正二次型取矩，再对其条件均值取 T 的高斯矩。
    h = arb(1)/4
    n1 = 2*moment
    n2 = 3*(1+h)*moment**2
    z3 = (1+3*h+2*h**2)*moment**3
    n3 = 4*z3
    j1, j2 = arb(".2"), arb(".08")
    remainder = (j1*n2+j2*n1+endpoint*j2*n2+
                 (1+endpoint*j1+endpoint**2*j2)*n3+z3)/(1-endpoint*n1)
    assert remainder < arb("7.8")
    return remainder


def verify():
    remainder = remainder_bound()
    results = [momentum_bounds(scale, zero, far) for scale, grids in zip((37257, 78597), prior["options"])
               for far, zero in product(grids, range(35, 44))]
    for k, values in enumerate(zip(*results), 1):
        floor = min(v.lower() for v in values)
        ceiling = max(v.upper() for v in values)
        cutoff = floor/(remainder*(8+4*k))
        print("动量平方、二阶响应系数范围、保证正号的耦合上限下界", 4*k,
              floor.str(8), ceiling.str(8), cutoff.str(8), flush=True)
        assert cutoff > arb("5.9e-8")
        assert floor-remainder*(8+4*k)*arb("24e-9") > arb("3.3e-6")


if __name__ == "__main__":
    verify()
