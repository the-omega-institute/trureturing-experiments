"""九个原算术振幅共同平滑，三种模十三特征的所有正二次响应。"""
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb

waves = run_path(str(Path(__file__).with_name("ch39-prime-cubic-coordinate-waves.py")))
primal = (
    (2357759,49659945,44559162,-3295124,-3559558,-2746352,-1989833,45151248,8978447),
    (4139804,720356,4860127,1298764,1138060,4057408,1912393,1798659,-515445),
    (34,471896,471896,0,0,0,0,-1242,-471877))
dual = (-4800260,-12637848,-49,12527086,-3427,-15682185,-20,-15587402,13100549,11423430,14237743)


def positive(A):
    for n in (1,2,3):
        det = acb_mat([[A[i,j] for j in range(n)] for i in range(n)]).det()
        assert det.real>0 and det.imag.contains(0)


def source(v):
    M = acb_mat(3,3)
    for i in range(3):
        M[i,i] = v[i]+2
    for a,(i,j) in enumerate(((1,0),(2,0),(2,1))):
        M[i,j] = acb(v[3+2*a],v[4+2*a])
        M[j,i] = M[i,j].conjugate()
    positive(M)
    return M/10**8


def verify():
    inv,joint = waves["inv"],waves["joint"]
    model = inv["pair"]["charged"]["equal"]["shell"]()[0]
    groups = [[] for _ in range(3)]
    tags = {pow(2,k,13):k%3 for k in range(12)}
    for axis in inv["band_table"](model):
        for band in axis:
            for n,(gap,_) in band.items():
                groups[tags[n%13]].append(gap)
    matrices = [source(row) for row in primal]
    y = [v-180 for v in dual]
    neg_dual = [acb_mat(3,3) for _ in groups]
    errors = []
    ratios = joint["gw"]["returns"]["expected_ratios"]
    for h,weight in zip(joint["heights"],y,strict=True):
        rate = arb(ratios[h][1],arb(".000001"))**2 if h in ratios else arb(1)
        T = acb.zeta_zero(h).imag
        result = arb(0)
        for k,gaps in enumerate(groups):
            cov = acb_mat([[1 if i==j else waves["window_overlap"](a-b)*acb(0,T*(a-b)).exp()
                            for j,b in enumerate(gaps)] for i,a in enumerate(gaps)])
            response = matrices[k]*cov
            result += sum(response[i,i].real for i in range(3))
            neg_dual[k] -= cov*(weight*rate)
        errors.append(abs(rate*result-1).upper())
    for M in neg_dual:
        # 浮点本征基仅用作预条件，区间行界核验严格正定。
        _,basis = np.linalg.eigh(np.array(M.tolist(),complex))
        Q = acb_mat(basis.tolist())
        assert abs(Q.det())>arb(".99")
        B = Q.conjugate().transpose()*M*Q
        for i in range(3):
            assert B[i,i].real>sum(abs(B[i,j]) for j in range(3) if j!=i)
    low,high = arb(sum(y))/sum(map(abs,y)),max(errors)
    assert arb(".02574")<low<high<arb(".02579")
    print("跨能级亦允许的全部正二次响应，十一处最优最坏误差的下、上界",low.str(9),high.str(9))


if __name__ == "__main__":
    verify()
