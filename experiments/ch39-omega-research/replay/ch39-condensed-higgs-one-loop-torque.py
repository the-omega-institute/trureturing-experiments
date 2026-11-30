"""第39枚十三格单希格斯非零基态的法向 Hessian 行列式与集体坐标角导数。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

links = run_path(str(Path(__file__).with_name("ch39-five-link-gaussian-torque.py")))
N = 13
VOLUME = N**4


def verify():
    u,v,vc,w,wc = links["coefficients"](39)
    c = links["local"]["axis"]
    dv,dw = [[-a/(2*c) for a in row] for row in (vc,wc)]
    step = 2*arb.pi()/N
    trig = [(j*step).sin_cos() for j in range(N)]
    # u_z<0，所以 k0 模的最低色旋量是 σ_z 的 +1 本征线。
    assert u[3] < 0
    k0 = (1,0,N-1,0)
    negative = tuple((-j)%N for j in k0)
    total = 2*(step-u[0].acos()).cos()+2*v[0]+w[0]
    y,dy = total-4,dw[0]
    kappa = -8*step.sin()*u[3]
    assert y > 0 and kappa > 0
    def kinetic(k):
        if k == negative:
            # 此点的自由零向量是下色分量；删去它，剩余的标量为 κ。
            return kappa,arb(0),arb(1),arb(0)
        i,j,l,m = k
        sine,cosine = trig[(-sum(k))%N]
        a,b = trig[i][0]-trig[l][0],trig[j][0]-trig[m][0]
        scalar = 2*(total-u[0]*(trig[i][1]+trig[l][1])
                    -v[0]*(trig[j][1]+trig[m][1])-w[0]*cosine)
        ds = 2*dy*(1-cosine)
        vec = [2*(u[h]*a+v[h]*b+w[h]*sine) for h in (1,2,3)]
        deriv = [2*(dv[h]*b+dw[h]*sine) for h in (1,2,3)]
        det = scalar**2-sum(z*z for z in vec)
        dd = 2*(scalar*ds-sum(z*t for z,t in zip(vec,deriv)))
        assert det > 0
        return det,dd,scalar-vec[2],ds-deriv[2]

    def direct_check(pair, determinant, slope):
        blocks = []
        for conjugate,k in enumerate(pair):
            i,j,l,m = k
            sn,cs = trig[(-sum(k))%N]
            a,b = trig[i][0]-trig[l][0], trig[j][0]-trig[m][0]
            rows = []
            for scalar,vec in (
                (2*(total-u[0]*(trig[i][1]+trig[l][1])-v[0]*(trig[j][1]+trig[m][1])-w[0]*cs),
                 [2*(u[h]*a+v[h]*b+w[h]*sn) for h in (1,2,3)]),
                (2*dy*(1-cs), [2*(dv[h]*b+dw[h]*sn) for h in (1,2,3)]),
            ):
                if k == negative:
                    rows.append(acb_mat([[scalar+vec[2]]]))
                else:
                    off = acb(vec[0], -vec[1])
                    block = acb_mat([[scalar+vec[2],off],[off.conjugate(),scalar-vec[2]]])
                    rows.append(block.conjugate() if conjugate else block)
            blocks.append(rows)
        starts = [0,blocks[0][0].nrows()]
        dim = starts[1]+blocks[1][0].nrows()
        matrices = [acb_mat(dim,dim), acb_mat(dim,dim)]
        for start,row in zip(starts,blocks):
            for mat,block in zip(matrices,row):
                for i in range(block.nrows()):
                    for j in range(block.ncols()):
                        mat[start+i,start+j] = block[i,j]
        for mat,scale in zip(matrices,(y,dy)):
            for i in starts:
                for j in starts:
                    mat[i,j] += 2*scale
        normal, derivative = matrices
        assert abs(normal.det()-determinant) < arb("1e-35")
        assert abs((normal.inv()*derivative).trace()-slope/determinant) < arb("1e-35")

    pair_slopes = arb(0)
    groups = dimension = 0
    for q in product(range(N),repeat=4):
        opposite = tuple((-i)%N for i in q)
        if q >= opposite:
            continue
        pair = [tuple((i+j)%N for i,j in zip(k0,offset)) for offset in (q,opposite)]
        (d,a,g,b),(e,f,h,j) = map(kinetic,pair)
        update = g*e+h*d
        determinant = d*e+2*y*update
        ds = a*e+d*f+2*dy*update+2*y*(b*e+g*f+j*d+h*a)
        assert determinant > 0
        if negative in pair or q in ((0,0,0,1),(1,1,1,1)):
            direct_check(pair,determinant,ds)
        dimension += 6 if negative in pair else 8
        pair_slopes += ds/determinant
        groups += 1
    assert groups == (VOLUME-1)//2 and dimension+3 == 4*VOLUME-3
    normal = (pair_slopes+dy/(2*y))/VOLUME
    collective = -3*dy/(2*y*VOLUME)
    coefficient = normal+collective
    assert arb("-.003290507") < normal < arb("-.003290506")
    assert arb(".00000035722") < collective < arb(".00000035724")
    assert arb("-.003290150") < coefficient < arb("-.003290149")
    print("固定代表的法向行列式、基态 S³ 体积、含体积的一圈每胞角导数",
          *[a.str(16,more=True) for a in (normal,collective,coefficient)])
    classical = -2*y*dy
    gap = 8*((step-u[0].acos()).cos()-u[0])
    assert 8*y > gap > arb(".02382773")
    print("真实 Hessian 最小正本征值",gap.str(15))
    print("标量经典角导数、形式上一圈抵消温度",classical.str(14),(-classical/coefficient).str(14))


if __name__ == "__main__":
    verify()
