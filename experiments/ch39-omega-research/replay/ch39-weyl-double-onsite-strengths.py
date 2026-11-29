"""一支站点汤川幅度为另一支两倍时，以原 724 钟方向确定弱本征基。"""

import csv
from functools import cache
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, arb_poly, ctx


replay = Path(__file__).resolve().parent
paired = run_path(str(replay/"ch39-weyl-all-onsite-strengths.py"))
eye, adj = paired["eye"], paired["adj"]
kron = paired["core"]["kron"]


@cache
def bivariate(index, ix, iy):
    x,y = arb(ix)/10000000,arb(iy)/10000000
    left = paired["unitary"](index,x,y)
    free = adj(paired["unitary"](None,x,y))
    change = kron(eye(2),acb_mat([[1,1],[1,-1]])/arb(2).sqrt())
    # 两份自旋中的两次 Hadamard 行变换使四阶行列式的因子为 +1。
    a = change*(eye(4)+free*left)
    b = change*(left+free)
    result = [[arb(0) for _ in range(3)] for _ in range(3)]
    phase = 1+left.det().conjugate()
    for bits in product((0,1),repeat=4):
        mat = acb_mat([[(b if bit else a)[i,j] for j in range(4)] for i,bit in enumerate(bits)])
        result[bits[0]+bits[2]][bits[1]+bits[3]] += (phase*mat.det()).real
    return result


def ratio_polynomial(coefficients, ratio):
    t = (ratio**2-1)/(ratio**2+1)
    d = arb_poly([0,1])
    polynomial = sum(coefficients[i][j]*d**i*(d-t)**j*(1-t*d)**(2-j)
                     for i,j in product(range(3),repeat=2))
    return [polynomial[k] for k in range(5)]


def verify():
    ctx.prec = 256
    with (replay/"ch39-weyl-double-onsite-strengths.csv").open() as source:
        rows = list(csv.DictReader(source))
    scale = 2**24
    last = -scale
    for row in rows:
        n = int(row["zero"])
        lo,hi = int(row["dlo"]),int(row["dhi"])
        assert lo==last and hi>lo and 35<=n<=58
        last = hi
        points = [tuple(int(row[side+"_"+k]) for k in ("x","y")) for side in ("negative","positive")]
        for sign,xy in zip((-1,1),points):
            coeff = ratio_polynomial(bivariate(n,*xy),arb(2))
            paired["positive_polynomial"]([sign*x for x in coeff],arb(lo)/scale,arb(hi)/scale)
        paired["path"](n,*points)
    assert last==scale
    print("两幅度比为 2 的全部共同正尺度由",len(rows),"段覆盖，使用零点",
          sorted({int(r["zero"]) for r in rows}))


if __name__=="__main__":
    verify()
