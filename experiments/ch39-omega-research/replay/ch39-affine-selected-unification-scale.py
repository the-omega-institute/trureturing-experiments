"""放开整体重质量单位后，从共同实一次伴随因子与九层窗选出一圈匹配尺度。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

source=run_path(str(Path(__file__).with_name("ch39-monotone-color-matter.py")))


def verify():
    ctx.prec=384
    couplings=[arb(".467453"),arb(".63811"),arb("1.0583")]
    beta=[arb(41)/10,-arb(19)/6,-arb(7)]
    l0=arb("26.87")
    g=[8*arb.pi()**2/a**2-b*l0 for a,b in zip(couplings,beta)]
    p0=(-(5*g[0]-3*g[1]-2*g[2])/117).exp()
    h0=(-6*(g[2]-g[1])/117).exp()
    required=44*h0.log()+23*p0.log()
    def equation(w):
        return (67*abs(1+5*w).log()+23*abs(1-5*w).log()
                +44*abs(1-w).log()-44*abs(1+4*w).log()-required)
    # 对数导数的分子为 w(9000w²-2130w-1590)。
    discriminant=arb(2130**2+4*9000*1590).sqrt()
    crit=[(2130-discriminant)/18000,arb(0),(2130+discriminant)/18000]
    assert crit[0]<-arb(1)/4 and arb(1)/5<crit[2]<1
    assert all(equation(w)<0 for w in crit)
    roots=[]
    for a,b in [("-.426","-.424"),("-.277","-.275"),("-.241","-.240"),("1.46","1.461")]:
        lo,hi=arb(a),arb(b)
        sign=equation(lo)>0
        assert (equation(hi)<0 if sign else equation(hi)>0)
        for _ in range(85):
            mid=(lo+hi)/2
            val=equation(mid)
            assert not val.contains(0)
            if (val>0)==sign:
                lo=mid
            else:
                hi=mid
        w=lo.union(hi)
        cu,ce,cd=abs(1+5*w),abs(1-5*w),abs((1-w)/(1+4*w))
        l=l0+arb(117)/44*(cu*ce/p0).log()
        assert ((cu*cd/h0).log()+arb(23)/117*(l-l0)).contains(0)
        roots.append((w,l,cu,ce,cd))
        print("一次系数、匹配尺度 GeV、U/E/D 倍率",w.str(12),(l.exp()*1000).str(12),
              [x.str(10) for x in (cu,ce,cd)])
    source["source"]["native"]["refresh_geometry"]()
    six=source["source"]["six"]
    scale,far=six["grids"](78597,(632,724,804))[0]
    reference=six["spectrum"](scale,35,far)
    m9=reference[8].sqrt()/32
    m10=reference[9].sqrt()/32
    for _,_,cu,ce,cd in roots[1:]:
        assert max(cu,ce,cd)*m9>1 or min(cu,ce,cd)*m10<1
    w,l,cu,ce,cd=roots[0]
    assert arb(".42917")<min(cu,ce,cd) and max(cu,ce,cd)<arb("6.6365")
    shift=arb(19)/(12*arb.pi())*(l-l0)
    assert (-l).exp()<arb(".03095")*min(cu,ce,cd)
    print("全相位统一逆耦合的绝对区间",
          (arb("10.5125")+shift).str(12),(arb("10.8304")+shift).str(12))


if __name__=="__main__":
    verify()
