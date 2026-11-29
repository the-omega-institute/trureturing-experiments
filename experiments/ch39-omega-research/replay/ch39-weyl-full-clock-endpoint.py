"""用完整重叠核认证第 35 至 58 枚零点的原始钟角各自产生的二维零模片。"""

import csv

from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat, ctx

base = run_path(str(Path(__file__).with_name("ch39-weyl-two-zero-clocks.py")))
eye, adj, kron = (base[key] for key in ("eye", "adj", "kron"))


def norm(mat):
    bounds = [sum(abs(mat[i,j]) for j in range(mat.ncols())).upper() for i in range(mat.nrows())]
    assert all(x.is_finite() for x in bounds)
    return max(bounds)


def transport(index=39):
    x = acb_mat([[0, 1], [1, 0]])
    y = acb_mat([[0, -1j], [1j, 0]])
    z = acb_mat([[1, 0], [0, -1]])
    h = acb.zeta_zero(index).imag if index is not None else arb(0)
    cos_axis = (arb(8741547)/12563572).sqrt()
    sin_axis = (1-cos_axis*cos_axis).sqrt()
    def clock(chord, generator):
        angle = h*((1-arb(chord)/1734).acos()-(1-arb(244)/1734).acos())
        return angle.cos()*eye(2)+acb(0,1)*angle.sin()*generator

    u, v = clock(724,x), clock(804,cos_axis*x+sin_axis*y)
    words = (u, v, adj(u), adj(v), adj(u*v*adj(u)*adj(v)))
    chirality = acb_mat([[int(i == j)*(1 if i<4 else -1) for j in range(8)] for i in range(8)])
    coefficients = []
    for j, (row, word) in enumerate(zip(((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1),(0,0,0)),words)):
        up = ((-1 if j<4 else 4)/(2*arb(5).sqrt()))*eye(2)
        up += acb(0,1)*sum((k*p for k,p in zip(row,(x,y,z))), acb_mat(2,2))/2
        gamma = acb_mat(4,4)
        for k in range(2):
            for l in range(2):
                gamma[k,l+2] = up[k,l]
                gamma[l+2,k] = up[k,l].conjugate()
        coefficients.append(chirality*kron(gamma-eye(4),word)/2)
    return chirality*(5-arb(139)/40), coefficients


def submatrix(mat, start_i, start_j):
    return acb_mat([[mat[i+start_i,j+start_j] for j in range(4)] for i in range(4)])


def determinant_derivative(mat, derivative):
    return sum(acb_mat([[derivative[i,j] if i==row else mat[i,j] for j in range(4)]
                        for i in range(4)]).det() for row in range(4))


def matrix_sign(h, d, scale, newton_steps):
    size = h.nrows()
    ident = eye(size)
    h = h/scale
    d = [di/scale for di in d]
    for _ in range(newton_steps):
        inverse = h.inv()
        d = [(di-inverse*di*inverse)/2 for di in d]
        h = (h+inverse)/2
    v = h*h-ident
    dv = [di*h+h*di for di in d]
    degree = 52
    rho = norm(v).upper()
    assert rho < arb("0.2")
    power = ident
    deriv = [acb_mat(size,size), acb_mat(size,size)]
    total = ident
    dt = [acb_mat(size,size), acb_mat(size,size)]
    coeff = arb(1)
    for k in range(1,degree+1):
        deriv = [dp*v+power*di for dp,di in zip(deriv,dv)]
        power = power*v
        coeff = -coeff*(2*k-1)/(2*k)
        total = total+coeff*power
        dt = [value+coeff*dp for value,dp in zip(dt,deriv)]
    # 所有二项系数绝对值至多一，尾部及其 Frechet 导数用算子范数控制。
    tail = rho**(degree+1)/(1-rho)
    dtail = rho**degree*((degree+1)-degree*rho)/(1-rho)**2
    def enclose(mat,error):
        err = arb(0,error.upper())
        return acb_mat([[entry+acb(err,err) for entry in row] for row in mat.tolist()])
    sign = enclose(h*total, norm(h)*tail)
    ds = [enclose(di*total+h*partial,norm(di)*tail+norm(h)*dtail*norm(dw))
          for di,partial,dw in zip(d,dt,dv)]
    return sign, ds


def evaluate(point, matrices, axes=(0,1), newton_steps=0, return_blocks=False, lower_derivatives=False, spectral_projection=False):
    h, coeff = matrices
    d = [acb_mat(8,8), acb_mat(8,8)]
    angles = [*point,-sum(point)]
    frequency = acb(0,2*arb.pi())
    for j,(k,A) in enumerate(zip(angles,coeff)):
        term = (frequency*k).exp()*A
        h = h+term+adj(term)
        for i,axis in enumerate(axes):
            d[i] += (int(axis==j)-int(j==4))*frequency*(term-adj(term))
    original = h
    sign, ds = matrix_sign(h, d, arb(11).sqrt(), newton_steps)
    assert abs(sum(sign[j,j] for j in range(8))) < 1
    if spectral_projection:
        return (eye(8)+sign)/2, [v/2 for v in ds]
    lower = (eye(4)+submatrix(sign,4,4))/2
    assert abs(lower.det()) > 0
    if not newton_steps:
        assert norm(eye(4)-lower) < 1
    block = submatrix(sign,0,4)
    if lower_derivatives:
        return lower, block, [submatrix(v,4,4)/2 for v in ds], [submatrix(v,0,4) for v in ds]
    if return_blocks:
        return original, lower, block, [submatrix(v,0,4) for v in ds]
    value = block.det()
    derivatives = [determinant_derivative(block,submatrix(v,0,4)) for v in ds]
    jac = arb_mat([[x.real for x in derivatives],[x.imag for x in derivatives]])
    return arb_mat([[value.real],[value.imag]]), jac


def verify():
    ctx.prec = 224
    matrices = transport()
    point = list(map(arb, ("-0.03722484261646772","0.03185547674803957",
                           "0.03560214221234717","-0.033478177152160116")))
    radius = arb("1e-9")
    rate, correction = certify(point, radius, matrices, (0,1), 0)
    assert rate < arb("0.000084") and correction < arb("4.5e-14")
    print("第39枚零点的完整钟端点：收缩率上界", rate.upper().str(10),
          "中心校正上界", correction.upper().str(10))

    ctx.prec = 256
    with Path(__file__).with_name("ch39-weyl-full-clock-endpoints.csv").open() as data:
        rows = list(csv.DictReader(data))
    assert [int(row["zero"]) for row in rows] == list(range(35,59))
    rates, shifts = [], []
    for row in rows:
        index = int(row["zero"])
        axes = tuple(int(row[k]) for k in ("axis1","axis2"))
        assert 0 <= axes[0] < axes[1] <= 3
        point = [arb(row[f"k{i}"]) for i in range(1,5)]
        # 至少一个固定坐标和其反演像在环面上不同。
        assert any(not (2*point[j]).contains_integer() for j in range(4) if j not in axes)
        rate, shift = certify(point, arb("1e-22"), transport(index), axes, 5)
        rates.append(rate)
        shifts.append(shift)
    assert max(rates) < arb("0.0053") and max(shifts) < arb("1e-40")
    print("24 枚零点各有一处横截证书及反演像；最大收缩率和最大中心校正上界",
          max(rates).str(8), max(shifts).str(8))


def certify(point, radius, matrices, axes, newton_steps):
    value, jac = evaluate(point, matrices, axes, newton_steps)
    inverse = arb_mat([[x.mid() for x in row] for row in jac.inv().tolist()])
    box = [x+arb(0,radius.upper()) if i in axes else x for i,x in enumerate(point)]
    _, ij = evaluate(box, matrices, axes, newton_steps)
    rate = norm(arb_mat([[1,0],[0,1]])-inverse*ij)
    correction = norm(inverse*value)
    assert rate < 1 and correction+radius*rate < radius
    return rate, correction


if __name__ == "__main__":
    verify()
