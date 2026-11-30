"""十九站原 Berry 边和既定弱双重态高斯核在全角域、全非负质量上的取向。"""
from math import comb
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_poly, ctx

root = Path(__file__).resolve().parent
old = run_path(str(root/"ch39-native-determinant-axis-response.py"))
shell = old["shell"]
degree = 12


def angular_slices(number):
    t = acb.zeta_zero(number).imag
    def angle(chord):
        return (1-arb(chord)/1734).acos()
    phases = [(t*(angle(chord)-angle(244))).sin_cos() for chord in (724,804)]
    eye = acb_mat([[1,0],[0,1]])
    sigma_z = acb_mat([[1,0],[0,-1]])
    sigma_x = acb_mat([[0,1],[1,0]])
    su,cu=phases[0]
    sv,cv=phases[1]
    u=cu*eye+acb(0,su)*sigma_z
    base = acb_mat(38,38)
    for i,point in enumerate(shell["sites"]):
        s=sum(point)
        potential=20000*(s-35)*(s-49)**2-6-arb(2)*(s-35)/7
        for color in range(2):
            base[2*i+color,2*i+color]=potential
    edges=[]
    for i,j,chord,_ in shell["edges"]:
        spin=shell["unit"](i,j)*(-1 if chord==200 else 1)
        if chord==804:
            assert 6<=j<9
        edges.append((i,j,chord,spin))
        for color in range(2):
            base[2*i+color,2*i+color]+=1
            base[2*j+color,2*j+color]+=1
    values=[]
    for j in range(degree+1):
        c=2*arb(j)/degree-1
        transverse=(arb(j*(degree-j)).sqrt()*2)/degree
        v=cv*eye+acb(0,sv)*(c*sigma_z+transverse*sigma_x)
        kernel=acb_mat(base)
        for i,k,chord,spin in edges:
            link={724:u,804:v}.get(chord,eye)
            for row in range(2):
                for col in range(2):
                    entry=-spin*link[row,col]
                    kernel[2*i+row,2*k+col]=entry
                    kernel[2*k+col,2*i+row]=entry.conjugate()
        coeff=(-kernel).charpoly().coeffs()
        assert len(coeff)==39 and all(z.imag.contains(0) for z in coeff)
        values.append([z.real for z in coeff])
    return values


def bernstein(power, count):
    return [sum(power[i]*arb(comb(k,i))/comb(count,i) for i in range(k+1)) for k in range(count+1)]


def verify():
    ctx.prec=1536
    for number,sign in ((39,1),(87,-1),(88,1)):
        values=angular_slices(number)
        coeffs=[]
        for m in range(39):
            # 牛顿插值以节点 j 计算，转为 u=(1+c)/2 的单项式系数。
            p=old["interpolate"]([row[m] for row in values])
            co=[p[i]*degree**i for i in range(degree+1)]
            coeffs.append(co)
            assert all(x>0 for x in bernstein(co,degree))
            if m<=35:
                slope=[sign*(i+1)*co[i+1] for i in range(degree)]
                assert all(x>0 for x in bernstein(slope,degree-1)),(number,m)
            else:
                assert all(i.contains(0) for i in co[1:])
        angular=[arb_poly([row[i] for row in coeffs]) for i in range(degree+1)]
        curvature=[arb_poly([]) for _ in range(2*degree-1)]
        for i in range(degree+1):
            for j in range(degree+1):
                if i+j>=2:
                    curvature[i+j-2]+=angular[i]*angular[j]*(i*j-j*(j-1))
        for m in range(73):
            assert all(x>0 for x in bernstein([pol[m] for pol in curvature],2*degree-2)),(number,m,"曲率")
        for m in range(73,77):
            assert all(pol[m].contains(0) for pol in curvature)
        ratio=(values[-1][0]/values[0][0]).log()
        print("零点、全质量全角导数符号、零质量平行减反平行的有效作用",number,sign,ratio.str(16),flush=True)


if __name__=="__main__":
    verify()
