"""十三格第10995枚实际和平滑两侧，认证重叠费米子与凝聚希格斯的最低动量。"""
from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb, ctx

source = run_path(str(Path(__file__).with_name("ch39-selected-overlap-dirac-singular-gap.py")))
eye, adj = source["eye"],source["adj"]
identity = eye(8)


def small_norm(matrix, cap):
    # 八维算子范数不超过八倍最大矩阵元绝对值。
    return all(abs(z)<cap/8 for row in matrix.tolist() for z in row)


def certified_blocks(h):
    # 候选近似对角化转回其精确双精度二进数，再在真矩阵上验算两个残差。
    arr = np.array([[complex(z) for z in row] for row in h.tolist()])
    eig,vec = np.linalg.eigh(arr)
    q = acb_mat(vec.tolist())
    d = acb_mat(8,8)
    for i,t in enumerate(eig):
        d[i,i]=float(t)
        assert arb(".01") < abs(d[i,i].real) < 10
    tol=arb("1e-11")
    assert small_norm(adj(q)*q-identity,tol)
    assert small_norm(h*q-q*d,tol)
    signed=acb_mat([[q[i,j] if eig[j]>0 else -q[i,j] for j in range(8)] for i in range(8)])
    approx=signed*adj(q)
    sub=source["kernel"]["submatrix"]
    return 2*(eye(4)+sub(approx,0,0)),2*(eye(4)-sub(approx,4,4))


def verify():
    ctx.prec=192
    heights=(acb.zeta_zero(10995).imag,source["homotopy"]["smooth"](10995))
    for height,model,k0,threshold in zip(heights,("实际","平滑"),
            ((3,3,10,10),(3,4,10,9)),("0.1336","0.14838")):
        assert source["ground"]["evaluate"](height)[0]==k0
        terms=source["noncommuting_terms"](height)
        win=source["bracket"](source["at_fiber"](k0,terms))
        assert win[1]<arb(threshold)
        rest_floor=arb(threshold)
        # 两手征奇异值平方块的范数包围误差小于 8e-8。
        safe=(rest_floor*rest_floor+arb("8e-8")).sqrt()
        count=0
        for k in product(range(13),repeat=4):
            if k>tuple(-j%13 for j in k):
                continue
            count+=1
            if k==k0:
                continue
            h=terms[0]
            for row,j in zip(terms[1],(*k,-sum(k)%13)):
                hop=row[j]
                h=h+hop+adj(hop)
            assert all(source["positive"](m,safe) for m in certified_blocks(h))
        assert count==14281
        print(model,"最优动量代表、全局最小奇异值区间、其余动量奇异值下界",
              k0,win[0].str(15),win[1].str(15),rest_floor.str(7),flush=True)


if __name__=="__main__":
    verify()
