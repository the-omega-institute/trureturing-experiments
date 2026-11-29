"""九个轻站接触固定裸质量表时，原谱空窗的逐点可达覆盖数。"""
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb

local = run_path(str(Path(__file__).with_name("ch39-local-color-gap-source.py")))
native, six = local["native"], local["six"]
ticks = (10272314, 10272296, 10272275, 10272254, 10272230,
         10272204, 10272176, 10272146, 10272112, 10272074,
         10272033, 10271986, 10271933, 10271873, 10271804,
         10271723, 10271628, 10271514, 10271132, 10269322)
bounds = [16+Fraction(j,20)*(160000-16) for j in range(1,21)]


def compression(matrix, x):
    shifted = acb_mat(matrix)
    for i in range(shifted.nrows()):
        shifted[i,i] -= x
    inverse = shifted.inv()
    return acb_mat([[inverse[i,j] for j in range(9)] for i in range(9)])


def verify_table():
    at = Fraction(16)
    count = 0
    for end,tick in zip(bounds,ticks):
        step = Fraction(tick,10**6)
        n = (end-at)//step
        if end == 160000 and at+n*step < end:
            n += 1
        count += n
        at += n*step
    assert count == 15575 and at >= 160000
    print("有理裸质量表的项数与末段可达右端",count,at)


def verify():
    native["refresh_geometry"]()
    small = six["grids"](37257,(632,804))
    large = six["grids"](78597,(632,724,804))
    levels = {(g,h):six["spectrum"](g[0],h,g[1]) for g,h in product(small+large,(35,36))}
    means = {g:(sum(v.log() for v in levels[g,35][:9])/9).exp() for g in small+large}
    matrices = {g:local["normalized"](g[0],36,g[1]) for g in small+large}
    ends = [(a,means[b]/means[a]) for a,b in product(small,large)]
    worst = min((c*levels[g,36][8]).upper() for g,c in ends)
    assert worst*15574 < 160000-16
    print("阻止 15574 个裸值覆盖的一个小壳第九层上界",worst.str(12))
    for g,c in ends+[(b,arb(1)) for b in large]:
        h = c*matrices[g]
        green0 = compression(h,0)
        for end,tick in zip(bounds,ticks):
            w = arb(end.numerator)/end.denominator
            step = arb(tick)/10**6
            test = -compression(h,w)-green0*(step/(w-step))
            # 双精度只选九站接触向量；是否达到目标宽度由实际复区间二次型检验。
            _, vectors = np.linalg.eigh(np.array(test.tolist(),dtype=complex))
            witness = acb_mat([[acb(float(z.real),float(z.imag))] for z in vectors[:,-1]])
            certified = (witness.conjugate().transpose()*test*witness)[0,0]
            assert certified.real > 0 and certified.imag.contains(0)
    verify_table()
    print("小壳标定、大壳网格、各端验证的分段数",len(ends),len(large),len(ticks))


if __name__ == "__main__":
    verify()
