"""同一九站 Schur 补上的色标量交换，以及伴随整数标签的最低次重子三重性。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

root=Path(__file__).resolve().parent
cover=run_path(str(root/"ch39-full-phase-color-cover.py"))


def charge(t):
    return (t**3-t)//6


def verify():
    tags=[-1,4,-2,3,-6,0,-3]
    assert [charge(t)%3 for t in tags]==[0,1,2,1,1,0,2]
    assert all((charge(t)-(t+1)//3)%3==0 for t in range(9))
    assert (charge(-2)+charge(-1)+charge(3))%3==0
    assert (-charge(-2)+2*charge(-1))%3==1
    cover["geometry"]["study"]["source"]["native"]["refresh_geometry"]()
    model=cover["model"]
    block=cover["block"]
    raw=model["matrix"](0,{})
    light=range(9)
    rest=range(9,19)
    weight=block(raw,light,rest)
    corr=weight*block(raw,rest,rest).inv()*weight.conjugate().transpose()
    # 当次已核验的唯一九层实根的向外取整包围。
    scale=arb("1.416717724e15","1e6")
    mass_ratio=arb("2.035293648","1e-9")
    unit_lo,unit_hi=arb("4.44204"),arb("4.44212")
    prefactor=1024/(scale*mass_ratio)**2
    constant=(block(raw,light,light)-corr)[0,0].real
    bottom=prefactor*unit_lo/(unit_hi*constant)
    amp=(32*arb.pi()*arb("6.582119569e-25")/(arb("2.4e34")*31557600)
         /(arb(".938272")*(1-(arb(".134977")/arb(".938272"))**2)**2)).sqrt()
    upper=amp/bottom
    print("单站交换系数全相位下界与顶角乘积乘强子因子的上界",bottom.str(12),upper.str(12))
    values=[]
    for h in range(35,100):
        phases=model["phases"](acb.zeta_zero(h).imag)
        s=block(model["matrix"](0,phases),light,light)-corr
        inv=s.inv()[0,0].real
        assert (inv*s.det().real-block(s,range(1,9),range(1,9)).det().real).contains(0)
        values.append(prefactor*inv)
    print("35–99枚在本端与标定相同时的交换系数范围",
          min(values).str(12),max(values).str(12))
    assert bottom>0 and upper<arb(".01")


if __name__=="__main__":
    verify()
