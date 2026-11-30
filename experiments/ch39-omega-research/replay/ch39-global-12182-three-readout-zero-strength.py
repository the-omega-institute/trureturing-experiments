"""把第 12182 枚三读数的全环面容差落实成全格零动量汤川通道的严格封闭。"""
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, acb_mat, arb, arb_mat, ctx

ROOT = Path(__file__).resolve().parent
global_inverse = run_path(str(ROOT/"ch39-global-12182-three-readout-inverse.py"))
density = run_path(str(ROOT/"ch39-two-readout-zero-density.py"))
shell = density["shell"]
norm = density["local"]["norm_max"]


def jacobian(x,y):
    phases={k:acb(0,t).exp() for k,t in zip((724,804),(x,y))}
    matrix=shell["matrix"](0,phases)
    inverse=matrix.inv()
    assert matrix.det().real>0 and inverse[0,0].real>0 and inverse[1,1].real>0
    out=arb_mat(3,2)
    for column,chord in enumerate((724,804)):
        dm=acb_mat(19,19)
        for i,j,d,_ in shell["edges"]:
            if chord==d:
                dm[i,j]=acb(0,1)*matrix[i,j]
                dm[j,i]=dm[i,j].conjugate()
        dm_inv=inverse*dm
        quadratic=dm_inv*inverse
        values=(dm_inv.trace(),*(quadratic[i,i]/inverse[i,i]**2 for i in (0,1)))
        for row,z in enumerate(values):
            assert z.imag.contains(0)
            out[row,column]=z.real
    return out


def selected(matrix,rows):
    return arb_mat([[matrix[i,j] for j in (0,1)] for i in rows])


def shrink(center,start_radius,subdivisions):
    eps=arb("1e-8")
    point=jacobian(*center)
    bounds=[]
    half=start_radius/subdivisions
    boxes=[]
    for i,j in product(range(subdivisions),repeat=2):
        small=[t+(2*k+1-subdivisions)*half+arb(0,half.upper()) for t,k in zip(center,(i,j))]
        boxes.append(jacobian(*small))
    for rows in combinations(range(3),2):
        inv=selected(point,rows).inv()
        pre=arb_mat([[inv[i,j].mid() for j in (0,1)] for i in (0,1)])
        assert not pre.det().contains(0)
        identity=arb_mat([[1,0],[0,1]])
        defect=max(norm(identity-pre*selected(whole,rows)) for whole in boxes)
        if defect<1:
            bound=(eps*norm(pre)/(1-defect)).upper()
            bounds.append((bound,rows))
    assert bounds
    best,rows=min(bounds,key=lambda x:float(x[0]))
    print("相位输入半径、各读数组合认证半径",start_radius.str(8),
          [(pair,v.str(10)) for v,pair in bounds],flush=True)
    return best,rows


def verify():
    global_inverse["verify"]()
    ctx.prec=288
    x=density["reference_angles"]()
    actual=[shell[k]*acb.zeta_zero(12182).imag for k in ("a","b")]
    for n,t in enumerate(actual):
        turns=(t/(2*arb.pi())).floor().unique_fmpz()
        assert (t-2*turns*arb.pi()-x[n]).contains(0)
    centers=[v.mid() for v in x]
    offset=max(abs(t-c).upper() for t,c in zip(x,centers))
    # 上游认证中心距真实角小于 π·10^-20。
    old=arb.pi()/32768+arb("1e-18")
    for subdivisions in (8,1):
        radius,rows=shrink(centers,old,subdivisions)
        old=(radius+offset).upper()
    assert old<arb("9.0301e-6")
    grid=density["grid"]
    modes=[(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4)
           if k<=tuple(-z%13 for z in k)]
    assert len(modes)==14281
    trig=[(2*arb.pi()*i/13).sin_cos() for i in range(13)]
    box=[t+arb(0,old) for t in centers]
    one=Fraction(1)
    label,h,hgap,margin,_=grid["certify"](one,one,*box,trig,modes)
    assert label!="zero" and h==(6,8,7,5)
    assert hgap>arb(".03818") and margin>arb(".85655")
    fiber=density["fiber"]
    src=fiber["geom"]["scan"]["source"]
    with patch.dict(src["ground"]["regge"]["native"],dict(zip(("a","b"),centers))):
        def proposed_floor(t,momenta):
            k,midpoint=fiber["geom"]["approximate_lowest"](t,momenta)
            _,upper=src["bracket"](src["at_fiber"](k,src["noncommuting_terms"](t)))
            # 尝试靠近次低纤维的门槛，最终严格性由所有其余纤维的正定性保证。
            return k,upper+(midpoint-upper)*arb("1.85")
        f,fgap,g=fiber["wilson"](arb(1),old,modes,proposed_floor,src,arb(16))
    assert f==(6,7,7,6) and f!=h and fgap>arb(".001088") and g>arb(".0476990")
    loss=16*old/(g-16*old)
    print("相位最终半径、希格斯动量及竞争间隔、凝聚裕度",old.str(13),h,hgap.str(10),margin.str(10))
    print("费米动量及竞争间隔、Wilson 核隙、奇异值移动上界、J",f,fgap.str(10),g.str(10),loss.str(10),0)


if __name__=="__main__":
    verify()
