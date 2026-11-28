"""一处三钟臂的局部正质量、双相位盲线与两部门跨高度行列式律。"""
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

HERE = Path(__file__).resolve().parent
core = run_path(str(HERE/"ch39-clock-incidence-three-flavors.py"))
geo, adjoint, identity = core["geo"],core["adjoint"],core["identity"]
EDGES = list(core["clock_edges"].items())
ARMS = [k for k,((i,j),d) in enumerate(EDGES) if j==6][:3]


def gram(clocks):
    raw = {(i,j):z for i,j,_,z in geo["edges"]}
    d = acb_mat(12,9)
    for k,(edge,length) in enumerate(EDGES):
        i,j = edge
        d[k,i],d[k,j] = -1, raw[edge]*clocks[length]
    H = adjoint(d)*d
    P = identity(12)-d*H.inv()*adjoint(d)
    g = acb_mat([[d[i,6].conjugate()*P[i,j]*d[j,6] for j in ARMS] for i in ARMS])
    x=(clocks[724]*clocks[804].conjugate()).real
    cosines=[16/arb(259).sqrt(), -arb(13)/(2*arb(259).sqrt()), -arb(19)/(2*arb(259).sqrt())]
    exact=(1-x*x)/(128*prod(1-x*c for c in cosines))
    det=g.det()
    assert det.imag.contains(0) and det.real.overlaps(exact) and det.rad()<arb("1e-39")
    return g


def cholesky(m):
    lower = acb_mat(3,3)
    for i in range(3):
        for j in range(i+1):
            pivot=m[i,j]-sum(lower[i,k]*lower[j,k].conjugate() for k in range(j))
            if i==j:
                assert pivot.real>0 and pivot.imag.contains(0)
                lower[i,j]=pivot.real.sqrt()
            else:
                lower[i,j]=pivot/lower[j,j]
    assert all(z.contains(0) for z in m-lower*adjoint(lower))
    return lower


def eigenbasis(m):
    vals,vec = m.eig(right=True,algorithm="rump")
    order=sorted(range(3),key=lambda j:float(vals[j].real.mid()))
    assert all(z.imag.contains(0) and z.real>0 for z in vals)
    norm=[sum(abs(vec[i,j])**2 for i in range(3)).sqrt() for j in order]
    return [vals[j].real for j in order], acb_mat([[vec[i,j]/s for j,s in zip(order,norm)]
                                                  for i in range(3)])


def verify():
    ctx.prec=320
    assert [EDGES[k][0] for k in ARMS]==[(1,6),(3,6),(4,6)]
    a,b,counts = core["shell"]["walk_product"]([0,7,2,8,0])
    assert (a,b,counts[724],counts[804])==(1,0,2,-2)
    for sign in (-1,1):
        blind=gram({724: acb(sign),804: acb(1)})
        assert blind.det().contains(0) and blind[0,0].real*blind[2,2].real-abs(blind[0,2])**2>0
    def matrix_at(n):
        return gram(geo["phases"](acb.zeta_zero(n).imag))
    for n in (11366,11431,*range(2346268,2346315,2)):
        assert matrix_at(n).det().real>0
    V=run_path(str(HERE/"ch39-shell-clock-ckm-blocks.py"))["standard_matrix"]
    mix=acb_mat(V(*(arb(s).sin() for s in (".22704",".04275",".00377")),arb("1.139")))
    values = [list(map(arb,seq)) for seq in ((".00000615",".00311",".8616"),
                                              (".0000135",".000268",".01401"))]
    diag = [acb_mat([[v[i] if i==j else 0 for j in range(3)] for i in range(3)]) for v in values]
    targets = [diag[0],mix*diag[1]*adjoint(mix)]
    home=matrix_at(2346312)
    inverse=cholesky(home).inv()
    kernels=[adjoint(inverse)*m*inverse for m in targets]
    windows = [((".00000601",".00306",".8573"),(".00000629",".00316",".8659")),
               ((".0000133",".000265",".01392"),(".0000137",".000271",".01410"))]
    floors=[prod(map(arb,lo))/prod(map(arb,hi)) for lo,hi in windows]
    impossible=[[],[]]
    for n in (2346312,2346314,*range(2346316,2346339,2)):
        g=matrix_at(n)
        scale=g.det().real/home.det().real
        L=cholesky(g)
        models=[adjoint(L)*k*L for k in kernels]
        for i,(m,t) in enumerate(zip(models,targets)):
            assert (m.det()-t.det()*scale).contains(0)
            if scale<floors[i]:
                impossible[i].append(n)
        masses_up,up=eigenbasis(models[0])
        masses_down,down=eigenbasis(models[1])
        v=adjoint(up)*down
        angle=(abs(v[2,2])).acos()
        if n==2346312:
            assert all(z.overlaps(t) for observed,target in zip((masses_up,masses_down),values)
                       for z,t in zip(observed,target))
            assert all(abs(v[i,j]).overlaps(abs(mix[i,j])) for i in range(3) for j in range(3))
        if n in (2346312,2346314,2346338):
            print("实际编号、两部门质量乘积共同倍率、冻结后的顶底角",n,scale.str(13),angle.str(13))
    assert impossible == [list(range(2346328,2346339,2)),list(range(2346326,2346339,2))]
    print("任意固定局部正矩阵均排除的编号，上、下部门",impossible)


if __name__=="__main__":
    verify()
