"""第 12182 枚同双读数的两支能否由原逐荷两圈端点的一个逆耦合分开。"""
from itertools import product
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace

from flint import acb, arb, arb_mat, ctx

ROOT=Path(__file__).resolve().parent
def load(n):
    return run_path(str(ROOT/n))

charged=load("ch39-continuum-charged-running.py")
global_inverse=load("ch39-global-12182-three-readout-inverse.py")
stability=load("ch39-global-12182-three-readout-zero-strength.py")
density=stability["density"]


def contract(center):
    eps=arb("1e-8")
    norm=stability["norm"]
    r=arb.pi()/32768+arb("1e-18")
    for pieces in (8,1):
        point=stability["selected"](stability["jacobian"](*center),(0,1))
        pre=point.inv()
        pre=arb_mat([[pre[i,j].mid() for j in range(2)] for i in range(2)])
        worst=arb(0)
        for i in range(pieces):
            for j in range(pieces):
                sub=[c+(2*k+1-pieces)*r/pieces+arb(0,(r/pieces).upper())
                     for c,k in zip(center,(i,j))]
                jac=stability["selected"](stability["jacobian"](*sub),(0,1))
                defect=norm(arb_mat([[1,0],[0,1]])-pre*jac)
                worst=worst.max(defect)
        assert worst<1
        # 真等值点位于中心 1e-18 弧度内。
        r=(eps*norm(pre)/(1-worst)+arb("1e-18")).upper()
    return r


def mass_bounds(model,angles,r):
    phase={k:acb(0,t).exp() for k,t in zip((724,804),angles)}
    tables=[]
    deg=[sum(1 for i,j,k,_ in model["edges"] if v in (i,j) and k in (724,804))
         for v in range(19)]
    emax=arb(20001)
    off=max((emax*model["rho"]*model["theta"](k)).sqrt()/
            (emax*model["rho"]*model["theta"](k)).sqrt().sin() for k in (724,804))
    assert (emax*model["rho"]*model["theta"](804)).sqrt()<arb.pi()
    assert off<2 and max(deg)<=4
    for q in charged["charges"]:
        shifts=(max(deg)*off*abs(q)*r).upper()
        energies=charged["arc"]["light_levels"](model,phase,charge=q,scan=(0,16),
                                                 radius_text="1e-11",heavy_bound=emax)
        assert shifts<1 and min(energies)>shifts and max(energies)<16-shifts
        # DtN 的各弧边对能量单调不增，另有 -E I；Weyl 直接包围九个能级并保留重谱阈值。
        tables.append([(e+arb(0,shifts)).log()/2-arb(32).log() for e in energies])
    return tables


def verify():
    model,schur,_=charged["equal"]["shell"]()
    ctx.prec=288
    atlas=global_inverse["atlas"]
    actual=model["phases"](acb.zeta_zero(12182).imag)
    functions=atlas["fourier"](schur,actual,sites=(0,))
    centers=[]
    for x,y in (("3.613084445857","2.582712986373"),("3.033715464488","2.354546004008")):
        v=[arb(x)/arb.pi(),arb(y)/arb.pi()]
        for _ in range(3):
            f,j=atlas["evaluate"](functions,v)
            step=j.solve(arb_mat([[z] for z in f]))
            v=[(z-step[i,0]).mid() for i,z in enumerate(v)]
        centers.append(v)
    atlas["certify_root_boxes"](functions,centers,arb("1e-20"))
    tolerance=arb("1.01e-8")
    eps=arb("1e-8")
    p0=1/schur(actual).inv()[0,0].real
    assert eps.expm1()<tolerance and eps.exp()*eps/(p0-eps)<tolerance
    print("双读数容差覆盖",dict(atlas["cover"](functions,centers,arb(1)/32768,tolerance)),flush=True)
    assert charged["charges"]==(1,-4,6,2,-3)
    refs=charged["spectra"](model,35,radius_text="1e-11")
    readings=[]
    # 重用只依赖输入相位盒的全格谱认证。无需重建其匿名输入的 Fourier 表。
    frozen=load("ch39-three-readout-holdout16-decode.py")["Decoder"]
    modes=[(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4)
           if k<=tuple(-j%13 for j in k)]
    probe=SimpleNamespace(density=density,modes=modes,trig=[(2*arb.pi()*j/13).sin_cos() for j in range(13)])
    assert len(modes)==14281
    for index,center in enumerate(centers):
        angles=[u*arb.pi() for u in center]
        r=contract(angles)
        rows=[]
        for radius in (arb(0),r):
            tar=mass_bounds(model,angles,radius)
            values=charged["endpoint"]([a+b*12 for a,b in zip(refs,tar)],arb("-.25"),arb("24.21"))
            rows.append(values[0])
        box=[v+arb(0,r) for v in angles]
        label=frozen.classify_box(probe,box)
        assert label==("zero" if index==0 else "positive")
        print("整盒全格强度",label,flush=True)
        readings.append(rows)
        print("相位半径、中心与整盒第一逆耦合",r.str(10),*[v.str(15) for v in rows],flush=True)
    left,right=readings
    assert right[1]-left[1]>arb(".01410")
    assert left[1].upper()+eps<arb("4.90")<right[1].lower()-eps
    print("两支整盒读数间距下界",(right[1]-left[1]).lower().str(16))


if __name__=="__main__":
    verify()
