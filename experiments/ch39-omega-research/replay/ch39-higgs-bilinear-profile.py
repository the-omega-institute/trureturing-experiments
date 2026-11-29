"""十九站手征费米配分函数的同站 Higgs 二阶响应，检验任意共同复空间轮廓。"""
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb, arb_mat, ctx


def adjoint(matrix):
    return matrix.conjugate().transpose()


def response_matrices(laplacian, sites, yukawa):
    size = len(sites)
    block = acb_mat([[laplacian[i,j]+(yukawa if i==j else 0) for j in range(19)] for i in sites])
    squares, left = (block*adjoint(block)).eig(right=True)
    assert all(e.real>0 and e.imag.contains(0) for e in squares)
    assert all(not x.overlaps(z) for i,x in enumerate(squares) for z in squares[:i])
    sigma = [e.real.sqrt() for e in squares]
    for a in range(size):
        norm = sum(abs(left[i,a])**2 for i in range(size)).sqrt()
        for i in range(size):
            left[i,a] /= norm

    product = adjoint(block)*left
    right = acb_mat([[product[i,a]/sigma[a] for a in range(size)] for i in sites])
    identity = acb_mat([[int(i==j) for j in range(size)] for i in range(size)])
    kernel = identity-right*adjoint(right)
    pairs = [(a,b) for a in range(size) for b in range(size)]
    # 坐标依次为 Re p、Im p。p 的共轭进入顶角的另一个手征块。
    indices = [(i,c) for c in (acb(1),acb(0,1)) for i in range(size)]
    transitions = [[(c*left[i,a].conjugate()*right[i,b]-
                     c.conjugate()*right[i,a].conjugate()*left[i,b])/2 for a,b in pairs]
                   for i,c in indices]

    def moment(power):
        weights = [(2/(sigma[a]+sigma[b])**power).sqrt() for a,b in pairs]
        nonzero = acb_mat([[z*w for z,w in zip(row,weights,strict=True)] for row in transitions])
        mixed = acb_mat([[c*left[i,a].conjugate()/sigma[a]**(arb(power)/2)
                          for a in range(size)] for i,c in indices])
        nonzero, mixed = nonzero*adjoint(nonzero), mixed*adjoint(mixed)
        return [[(nonzero[i,j]+kernel[row,col]*mixed[i,j]).real
                 for j,(col,_) in enumerate(indices)] for i,(row,_) in enumerate(indices)]

    return moment(1),moment(3)


def positive(matrix):
    # 浮点数只生成候选 L。区间验证 A-LLᵀ 严格对角占优且对角为正。
    dim = len(matrix)
    mid = np.array([[float(x.mid()) for x in row] for row in matrix])
    margin = min(mid.diagonal())*2.0**-28
    lower = np.linalg.cholesky(mid-margin*np.eye(dim))
    witness = arb_mat([[arb(float(x)) for x in row] for row in lower])
    remainder = arb_mat(matrix)-witness*witness.transpose()
    for i in range(dim):
        assert remainder[i,i]>sum(abs(remainder[i,j]) for j in range(dim) if i!=j)


def tensor_entry(a, b, i, j, k, l):
    return a[i][k]*b[j][l]+a[j][l]*b[i][k]+a[i][l]*b[j][k]+a[j][k]*b[i][l]


def check_profile(top, charm, size, gain_upper, inertia_lower, inertia_upper):
    at,mt = top
    ac,mc = charm
    for sign,bound in ((1,arb(".681")),(-1,arb(gain_upper))):
        positive([[sign*(at[i][j]-bound*ac[i][j]) for j in range(size)] for i in range(size)])
    basis = [(i,j) for i in range(size) for j in range(i+1)]
    # 两个对称张量矩阵各生成一次，再验相对比值的两端。
    def compression(a,b):
        return [[tensor_entry(a,b,i,j,k,l) for k,l in basis] for i,j in basis]
    numerator, denominator = compression(ac,mt), compression(at,mc)
    for sign,bound in ((1,arb(inertia_lower)),(-1,arb(inertia_upper))):
        positive([[sign*(x-bound*y) for x,y in zip(row,ref,strict=True)]
                  for row,ref in zip(numerator,denominator,strict=True)])


def verify():
    root = Path(__file__).resolve().parent
    source = run_path(str(root/"ch39-three-ray-chiral-boundary.py"))
    physical = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
    ctx.prec = 240
    sites = [i for i in range(19) if i not in source["boundary_sites"]()]
    for number in (11429,11430,11431,11432,11433,2346312):
        laplacian = source["laplacian"](4,acb.zeta_zero(number).imag)
        charm,top = [response_matrices(laplacian,sites,arb(y)) for y in physical["CENTERS"][1:3]]
        check_profile(top,charm,len(sites),".855",".687",".949")
        check_profile(top,charm,2*len(sites),".963",".533",".950")
        print(number,"任意实轮廓与任意复轮廓均通过",flush=True)


if __name__=="__main__":
    verify()
