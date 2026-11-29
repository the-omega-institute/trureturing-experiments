"""用同一实动量平面的反号证书覆盖全部正的等幅站点桥强度。"""

import csv
from functools import cache
from itertools import product
from math import comb
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx


replay = Path(__file__).resolve().parent
core = run_path(str(replay/"ch39-weyl-full-clock-endpoint.py"))
transport = cache(core["transport"])
eye, adj, sub = core["eye"], core["adj"], core["submatrix"]
spin = core["kron"](acb_mat([[0,-1j],[1j,0]]),eye(2))


def hamilton(index, x, y):
    h, coefficients = transport(index)
    for coord,mat in zip((x,y,-x,-y,arb(0)),coefficients):
        term = (acb(0,2*arb.pi())*coord).exp()*mat
        h = h+term+adj(term)
    return h


def offdiagonal(mat):
    return sub(mat,0,0)+sub(mat,0,4)*spin


def unitary(index, x, y):
    h = hamilton(index,x,y)
    sign,_ = core["matrix_sign"](h,[],arb(11).sqrt(),13)
    return offdiagonal(sign)


@cache
def polynomial(index, ix, iy):
    x,y = arb(ix)/10000000, arb(iy)/10000000
    left = unitary(index,x,y)
    right = adj(unitary(None,x,y))
    leading = eye(4)+right*left
    linear = left+right
    phase = 1+left.det().conjugate()
    coefficients = [arb(0) for _ in range(5)]
    for selection in product((0,1),repeat=4):
        block = acb_mat([[(linear if bit else leading)[i,j] for j in range(4)]
                         for i,bit in enumerate(selection)])
        coefficients[sum(selection)] += (phase*block.det()).real
    assert all(x.is_finite() for x in coefficients)
    return coefficients


def positive_polynomial(coefficients, left, right, depth=0):
    # 换元 d=mid+u 后对 u 的幂逐项取包围，正性不足时只细分当前区间。
    mid, radius = (left+right)/2,(right-left)/2
    shifted = [sum(coefficients[j]*comb(j,k)*mid**(j-k) for j in range(k,5))
               for k in range(5)]
    if shifted[0] > sum(abs(v)*radius**k for k,v in enumerate(shifted[1:],1)):
        return
    assert depth < 30
    positive_polynomial(coefficients,left,mid,depth+1)
    positive_polynomial(coefficients,mid,right,depth+1)


def path(index, start, target, left=0, right=1, depth=0):
    center = arb(left+right)/2
    t = center+arb(0,arb(right-left)/2)
    x,y = [(arb(a)+t*(b-a))/10000000 for a,b in zip(start,target)]
    if offdiagonal(hamilton(index,x,y)).det().real > 0:
        return
    assert depth < 25
    path(index,start,target,left,center,depth+1)
    path(index,start,target,center,right,depth+1)


def verify():
    ctx.prec=256
    with (replay/"ch39-weyl-all-onsite-strengths.csv").open() as source:
        rows=list(csv.DictReader(source))
    last=-1048576
    for row in rows:
        n = int(row["zero"])
        lo,hi = int(row["dlo"]),int(row["dhi"])
        assert lo==last and hi>lo and 35<=n<=58
        last=hi
        start=tuple(int(row["negative_"+k]) for k in ("x","y"))
        end=tuple(int(row["positive_"+k]) for k in ("x","y"))
        a,b=arb(lo)/1048576,arb(hi)/1048576
        positive_polynomial([-v for v in polynomial(n,*start)],a,b)
        positive_polynomial(polynomial(n,*end),a,b)
        path(n,start,end)
    assert last==1048576
    print("全部正等幅站点桥由",len(rows),"个连续区间覆盖，使用零点",
          sorted({int(row["zero"]) for row in rows}))


if __name__=="__main__":
    verify()
