"""完整 SU(5) 复标量的伴随质量平方曲率与绝对规范统一。"""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

from flint import arb

source=run_path(str(Path(__file__).with_name("ch39-gravity-across-zero-heights.py")))
six=source["six"]


def verify():
    monitor=(5,-3,-2)
    representations=[(F(1,30),F(1,2),F(1,3)),(F(4,15),0,F(1,6)),(F(1,5),0,0),
                     (F(1,15),0,F(1,6)),(F(1,10),F(1,6),0)]
    assert [sum(a*b for a,b in zip(monitor,row)) for row in representations]==[-2,1,1,0,0]
    beta=[arb(41)/10,-arb(19)/6,-arb(7)]
    couplings=[arb(".467453"),arb(".63811"),arb("1.0583")]
    log_match=arb("26.87")
    src=[8*arb.pi()**2/g**2 for g in couplings]
    base=[a-b*log_match for a,b in zip(src,beta)]
    gap=-sum(a*b for a,b in zip(monitor,base))
    cutoff=(sum(a*b for a,b in zip(monitor,src))/44).exp()*1000
    factor=(gap/117).exp()
    cu=factor.sqrt()
    cd=(-6*(base[2]-base[1])/117).exp()/cu
    assert cu>1 and cd>1
    print("投影所缺加权对数、逆耦合统一误差下界、临界能标 GeV",gap.str(12),
          (gap/(20*arb.pi())).str(12),cutoff.str(12))
    print("十维块正曲率倍率、U/E与D的质量倍率",factor.str(12),cu.str(12),cd.str(12))
    positions,refs,targets=source["geometry"]()
    grids=six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804))
    active=0
    for b in range(4,12):
        scale,far=grids[b]
        data=six["spectrum"](scale,35,far)
        unit=(sum(z.log() for z in data[:9])/9).exp()
        masses=[(unit/x).sqrt()/32 for x in positions]
        def exposure(row):
            ordered=sorted((masses[i] for i in row),key=lambda m:m.mid())
            assert ordered[0]>(-log_match).exp() and ordered[8]*max(cu,cd)<1 and ordered[9]>1
            return -sum(m.log() for m in ordered[:9])
        fixed=[exposure(r) for r in refs]
        for rows in targets.values():
            live=sum(exposure(r) for r in rows)
            for g in (0,1,2,3,b):
                e=live+fixed[g]
                masses_exposure=(e,e-117*cu.log(),e-117*cu.log(),e-117*cd.log(),e)
                inv=[]
                for j in range(3):
                    cost=sum(arb(F(r[j]).numerator)/F(r[j]).denominator*x
                             for r,x in zip(representations,masses_exposure))
                    inv.append((base[j]-cost)/(2*arb.pi()))
                assert min(inv)>arb("10.55")
                assert all((x-inv[0]).contains(0) and abs(x-inv[0])<arb("1e-80") for x in inv)
                active+=1
    assert active==320


if __name__=="__main__":
    verify()
