"""整张双钟环面上九层的正统一逆耦合及一个九阶行列式读出。"""
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, arb

cover=run_path(str(Path(__file__).with_name("ch39-full-phase-color-cover.py")))


def verify():
    cover["certify_reductions"]()
    n=512
    base,a,b=cover["centers"](n)
    scale=cover["P"]
    unit_lo,unit_hi=arb("4.44204"),arb("4.44212")
    above=((arb(".08")*arb.pi()/2).exp()*(unit_hi*scale)**9).upper().ceil().unique_fmpz()
    below=((-arb(".04")*arb.pi()/2).exp()*(unit_lo*scale)**9).lower().floor().unique_fmpz()
    count_up=count_down=0
    min_product=None
    max_product=0
    min_light=None
    max_light=0
    for row in a:
        low, high=cover["local_ranges"](cover["center_values"](base+row+b),n)
        assert np.min(low)>0
        products_low=np.prod(low.astype(object),axis=1)
        products_high=np.prod(high.astype(object),axis=1)
        count_up+=int(np.sum(products_low>int(above)))
        count_down+=int(np.sum(products_high<int(below)))
        small=int(np.min(products_low))
        large=int(np.max(products_high))
        min_product=small if min_product is None else min(min_product,small)
        max_product=max(max_product,large)
        floor=int(np.min(low))
        min_light=floor if min_light is None else min(min_light,floor)
        max_light=max(max_light,int(np.max(high)))
    low_prod=arb(min_product)/scale**9
    high_prod=arb(max_product)/scale**9
    lower_mass=(arb(min_light)/scale*unit_lo/unit_hi).sqrt()/32
    upper_mass=(arb(max_light)/scale*unit_hi/unit_lo).sqrt()/32
    assert lower_mass*arb(".42916")>(-arb("26.87")).exp()
    assert upper_mass*arb("6.637")<1 and (160000*unit_lo/unit_hi).sqrt()*arb(".42916")/32>1
    low_exposure=(117*(arb(1024)/unit_hi).log()+12*(9*unit_lo.log()-high_prod.log()))/2
    high_exposure=(117*(arb(1024)/unit_lo).log()+12*(9*unit_hi.log()-low_prod.log()))/2
    weak=8*arb.pi()**2/arb(".63811")**2+arb(19)/6*arb("26.87")
    coupling=[(weak-arb(2)/3*exposure)/(2*arb.pi()) for exposure in (high_exposure,low_exposure)]
    error=arb(108)/(6*arb.pi())*(1+arb(24)/(160000-18)).log()
    print("双钟全相位最轻与第九层最重的质量除以匹配尺度",lower_mass.str(12),upper_mass.str(12))
    print("统一逆耦合全相位区间与九阶行列式误差",
          [v.str(13) for v in coupling],error.str(13))
    assert coupling[0]>arb("10.5125") and coupling[1]<arb("10.8304") and error<arb(".000860")
    assert count_up>=90838 and count_down>=4780
    model=cover["model"]
    raw=model["matrix"](0,{})
    block=cover["block"]
    light=range(9)
    rest=range(9,19)
    weight=block(raw,light,rest)
    correction=weight*block(raw,rest,rest).inv()*weight.conjugate().transpose()
    def determinant(phases):
        return (block(model["matrix"](0,phases),light,light)-correction).det().real
    ref=determinant(model["phases"](acb.zeta_zero(35).imag))
    print("统一逆耦合升逾0.08、降逾0.04的整胞个数及总胞数",count_up,count_down,n*n)
    shifts=[]
    for h in range(36,100):
        value=determinant(model["phases"](acb.zeta_zero(h).imag))
        shifts.append(2/arb.pi()*(value/ref).log())
    print("36–99 枚的九阶预测变化范围",min(shifts).str(12),max(shifts).str(12),
          36+min(range(len(shifts)),key=lambda i:shifts[i].mid()),
          36+max(range(len(shifts)),key=lambda i:shifts[i].mid()))


if __name__=="__main__":
    verify()
