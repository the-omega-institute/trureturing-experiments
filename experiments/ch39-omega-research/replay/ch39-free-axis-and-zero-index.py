"""五链与原单希格斯零温同时变分编号、角度；整个7830份真实/平滑输入。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

root = Path(__file__).resolve().parent
fixed = run_path(str(root/"ch39-gauge-higgs-zero-temperature-7830.py"))


def classify(name, heights, expected, temp):
    native = fixed["native"]["shell"]
    a,b = native["a"],native["b"]
    step=2*arb.pi()/13
    energies=[]
    momenta=[]
    for t in heights:
        ia,ib=[(rate*t/step+arb(1)/2).floor().unique_fmpz() for rate in (a,b)]
        assert ia is not None and ib is not None
        da,db=a*t-step*ia,b*t-step*ib
        assert abs(da)<step/2 and abs(db)<step/2
        assert (a*t).sin()**2*(b*t).sin()**2 > 0
        peak=1+2*(da.cos()+db.cos())
        assert peak>4
        energies.append(1-(peak-4)**2)
        momenta.append((int(ia)%13,int(ib)%13))
    ordered=sorted(range(len(heights)),key=lambda i:float(energies[i].mid()))
    i,j=ordered[:2]
    assert (i+1,j+1)==expected
    assert energies[i]<energies[j] and all(energies[j]<energies[k] for k in ordered[2:])
    gap=energies[j]-energies[i]
    entropy=temp*(4+2*(11/(arb.pi()*temp)).log())+6*temp**2/121
    assert gap>entropy and energies[j]<1
    print(name,"可交换时前两名、每胞作用、第一名两钟的最近格动量、不同编号下界差、保号温度",
          i+1,j+1,energies[i].str(14),energies[j].str(14),momenta[i],
          gap.str(14),temp.str(6))
    # 固定在胜出编号时，G(s)>=8s u v：变分希格斯能量也至少为平行值。
    u,v=[(rate*heights[i]).sin()**2 for rate in (a,b)]
    constraint=entropy/(8*u*v)
    assert constraint < arb(".005")
    print("该正温度区间上，任一全局最优轴的平方正弦上界",constraint.str(13))


def verify():
    ctx.prec=192
    actual=fixed["native"]["prior"]["certified_heights"](8000)
    ctl=run_path(str(root/"ch39-smooth-midpoints-global-shell.py"))
    ctx.prec=192
    smooth=[ctl["first_midpoint"]()]+[ctl["control"]["smooth"](n) for n in range(2,7831)]
    classify("实际",actual,(7529,6342),arb(5)/10**9)
    classify("平滑",smooth,(297,1079),arb(1)/10**7)


if __name__=="__main__":
    verify()
