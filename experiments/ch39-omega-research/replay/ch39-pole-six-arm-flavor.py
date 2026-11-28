"""六个原外站经极点合束，固定三通道对全相位三零模恰取一半范数。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

HERE = Path(__file__).with_name("ch39-clock-incidence-three-flavors.py")
core = run_path(str(HERE))
geo, adjoint, identity = core["geo"],core["adjoint"],core["identity"]
EDGES = list(core["clock_edges"].items())
RAW = {(i,j):phase for i,j,_,phase in geo["edges"]}


def zero(matrix):
    return all(z.contains(0) and z.rad()<arb("1e-37") for z in matrix)


def build():
    root2,root3=arb(2).sqrt(),arb(3).sqrt()
    omega=acb(-arb(1)/2,root3/2)
    rot=core["base"]["rotation"]()
    channels=acb_mat(12,6)
    for j,((i,_),length) in enumerate(EDGES):
        channels[j,i]=(1 if length==724 else -1)/root2
    assert zero(adjoint(channels)*channels-identity(6))
    assert all(core["shell"]["numerator"](i,14)==(1,0) and
               core["shell"]["edges"][i,14]==544 for i in range(6))

    # 724、804 列已经分别除去两钟相；每个字符只须在内站 6 写一条关联方程。
    env=[]
    for length in (724,804):
        row=acb_mat(1,6)
        for j,((i,h),d) in enumerate(EDGES):
            if h==6 and d==length:
                row[0,i]=RAW[i,h].conjugate()*channels[j,i]
        env.append(row)
    plus,minus = acb_mat(3,6),acb_mat(3,6)
    phases=[]
    for k in range(3):
        fourier=acb_mat(6,2)
        for j,seed in enumerate((0,1)):
            i=seed
            for p in range(3):
                fourier[i,j]=omega**(-k*p)/root3
                i=rot[i]
            assert i==seed
        aa,bb=(row*fourier for row in env)
        v=acb_mat([[-aa[0,1]],[aa[0,0]]])
        w=acb_mat([[-bb[0,1]],[bb[0,0]]])
        assert zero(adjoint(v)*v-adjoint(w)*w)
        contrast=v*adjoint(v)-w*adjoint(w)
        ell=contrast[0,1]
        assert abs(ell)>0 and zero(contrast*contrast-abs(ell)**2*identity(2))
        assert zero(adjoint(v)*contrast*w)
        assert zero(adjoint(v)*contrast*v+adjoint(w)*contrast*w)
        phase=ell/abs(ell)
        phases.append(phase)
        for table,sign in ((plus,1),(minus,-1)):
            output=acb_mat([[sign*phase.conjugate()/root2,1/root2]])*adjoint(fourier)
            for j in range(6):
                table[k,j]=output[0,j]
    assert zero(plus*adjoint(plus)-identity(3))
    assert zero(minus*adjoint(minus)-identity(3)) and zero(plus*adjoint(minus))
    assert zero(adjoint(plus)*plus+adjoint(minus)*minus-identity(6))
    print("三个傅里叶扇区的固定合束相位",[z.str(12) for z in phases])
    return plus*adjoint(channels),minus*adjoint(channels)


def verify():
    ctx.prec=256
    plus,minus=build()
    controls=[{724:acb(1),804:acb(1)},{724:acb(-1),804:acb(1)}]
    controls.extend(geo["phases"](acb.zeta_zero(n).imag) for n in (10993,11366,11431,2346312,2346338))
    for clocks in controls:
        d=acb_mat(12,9)
        for j,(edge,length) in enumerate(EDGES):
            i,h=edge
            d[j,i]=-1
            d[j,h]=RAW[edge]*clocks[length]
        p=identity(12)-d*(adjoint(d)*d).inv()*adjoint(d)
        for port in (plus,minus):
            assert zero(2*p*adjoint(port)*port*p-p)
            assert zero(2*port*p*adjoint(port)-identity(3))
        # 两个部门经过相同等距传递，取一个复的、与第一矩阵不对易的固定正质量作核查。
        up=acb_mat([[1,0,0],[0,2,0],[0,0,5]])
        down=acb_mat([[4,acb(0,1),1],[acb(0,-1),5,1],[1,1,6]])
        assert down.det().real>0 and not (up*down-down*up)[0,1].contains(0)
        mass=[2*p*adjoint(plus)*m*plus*p for m in (up,down)]
        assert zero(2*plus*(mass[0]*mass[1])*adjoint(plus)-up*down)
    print("共同钟相、反相和五个真实编号上，两端口各取恰好一半")


if __name__=="__main__":
    verify()
