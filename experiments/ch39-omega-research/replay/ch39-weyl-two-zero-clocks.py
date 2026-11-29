"""两条壳钟作为五步齐次输运，在第 35 至 58 个零点检验六个缩放动量节点。"""

from flint import acb, acb_mat, arb, ctx


def eye(n):
    return acb_mat([[int(i == j) for j in range(n)] for i in range(n)])


def kron(a, b):
    return acb_mat([[a[i//b.nrows(), j//b.ncols()]*b[i%b.nrows(), j%b.ncols()]
                     for j in range(a.ncols()*b.ncols())] for i in range(a.nrows()*b.nrows())])


def adj(a):
    return a.conjugate().transpose()


def trace(a):
    return sum(a[i, i] for i in range(a.nrows()))


def principal(angle):
    turns = ((angle/arb.pi()+1)/2).floor().unique_fmpz()
    assert turns is not None
    result = angle-2*turns*arb.pi()
    assert abs(result) < arb.pi() and abs(result) > 0
    return result


def transverse(index, angles, axis_cos, axis_sin):
    height = acb.zeta_zero(index).imag
    p, q = (principal(height*d) for d in angles)
    sigma = (acb_mat([[0, 1], [1, 0]]), acb_mat([[0, -1j], [1j, 0]]), acb_mat([[1, 0], [0, -1]]))
    left = sigma[0]*p
    right = (sigma[0]*axis_cos+sigma[1]*axis_sin)*q
    gcross = 2*p*q*axis_sin*sigma[2]
    links = (left, right, -left, -right, acb_mat(2, 2))
    rows = [(arb(x)/2,arb(y)/2,arb(z)/2,(-1 if j<4 else 4)/(2*arb(5).sqrt()))
            for j,(x,y,z) in enumerate(((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1),(0,0,0)))]
    aa = p*p+q*q+2*p*q*axis_cos
    zz = p*p+q*q-2*p*q*axis_cos
    off = p*p-q*q
    half_gap = (off*off+4*p*p*q*q*axis_cos*axis_cos).sqrt()
    high = p*p+q*q+half_gap
    radius = (2*half_gap).sqrt()
    speed = radius/high.sqrt()
    assert 0 < high-2*half_gap and 0 < speed < 1
    # 最大本征值的向量，按对角主元选择消差较小的写法。
    ux, uz = (high-zz, off) if aa > zz else (off, high-aa)
    norm = (ux*ux+uz*uz).sqrt()
    ux, uz = radius*ux/norm, radius*uz/norm
    field = kron(sigma[0], left+right)+kron(sigma[2], left-right)
    cosine = (arb(5).sqrt()-1)/4
    tangent = (1-cosine*cosine).sqrt()/cosine
    magnitudes = []
    for sign in (-1,1):
        x, z = sign*ux, sign*uz
        leading = field+kron(x*sigma[0]+z*sigma[2],eye(2))
        project = eye(4)-leading*leading/(4*high)
        assert all(abs(v) < arb('1e-55') for v in (leading*project).entries())
        assert abs(trace(project)-2) < arb('1e-55')
        squares = acb_mat(4,4)
        for row, link in zip(rows,links):
            cliff = row[3]*eye(2)+sum((acb(0,1)*v*s for v,s in zip(row,sigma)),acb_mat(2,2))
            d = (row[0]*x+row[2]*z)*eye(2)+link
            squares += kron(cliff,d*d)
        for tan_q in (arb(0), tangent, -tangent):
            correction = kron(eye(2),gcross)*(2/arb(5).sqrt())-tan_q*squares/2
            block = project*correction*project
            scalar = trace(block)/2
            herm = (block+adj(block))/2-scalar.real*project
            mag2 = scalar.imag*scalar.imag+trace(herm*herm).real/2
            assert mag2.is_finite()
            magnitudes.append(mag2)
    exact_norm2 = (arb(16)/5)*p*p*q*q*axis_sin*axis_sin*(high-2*half_gap)/high
    for value in magnitudes:
        difference = value-exact_norm2
        assert difference.is_finite() and difference.contains(0) and abs(difference) < arb("1e-55")
    return radius, speed, magnitudes


def verify():
    ctx.prec=320
    angles = [(1-arb(d)/1734).acos()-(1-arb(244)/1734).acos() for d in (724,804)]
    cos2 = arb(8741547)/12563572
    all_norms = []
    for index in range(35,59):
        radius, speed, norms = transverse(index, angles, cos2.sqrt(), (1-cos2).sqrt())
        assert arb("0.43400") < radius < arb("5.66430")
        assert arb("0.95373") < speed < arb("0.99919")
        assert all(arb("0.00016080") < v < arb("8.13253") for v in norms)
        all_norms.extend(norms)
    print("24 个实际高度、每高度六个节点；横向修正平方范围",
          min(all_norms).str(15), max(all_norms).str(15))


if __name__ == "__main__":
    verify()
