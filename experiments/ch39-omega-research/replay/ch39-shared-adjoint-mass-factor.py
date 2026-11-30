"""两种 SU(5) 表示共用伴随质量因子时，在同一九层窗的最低多项式次数。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

source=run_path(str(Path(__file__).with_name("ch39-gravity-across-zero-heights.py")))
six=source["six"]


def root_interval(p,h,lo,hi):
    def polynomial(x):
        return -4*x**3+(48-36*h)*x*x+(6*p-18*h)*x+4*h*p
    assert 48-36*h<0 and 6*p-18*h<0
    assert polynomial(lo)>0 and polynomial(hi)<0
    for _ in range(100):
        mid=(lo+hi)/2
        value=polynomial(mid)
        if value>0:
            lo=mid
        elif value<0:
            hi=mid
        else:
            raise ArithmeticError("根符号精度不足")
    return lo.union(hi)


def verify():
    ctx.prec=384
    couplings=[arb(".467453"),arb(".63811"),arb("1.0583")]
    beta=[arb(41)/10,-arb(19)/6,-arb(7)]
    g=[8*arb.pi()**2/a**2-b*arb("26.87") for a,b in zip(couplings,beta)]
    p=(-(5*g[0]-3*g[1]-2*g[2])/117).exp()
    h=(-6*(g[2]-g[1])/117).exp()
    r=root_interval(p**2,h**2,arb(".6"),arb(".7"))
    a=(r-p*p/r)/20
    b=(r+p*p/r-2)/50
    assert b-a*a<arb("-.00927")
    u=root_interval(p,h,arb(".4"),arb(".5"))
    e=p/u
    lin=(u-e)/10
    quad=(u+e-2)/50
    minimum=1-lin**2/(4*quad)
    assert minimum>arb(".19352") and quad>0
    def mass(t):
        return 1+lin*(t+1)+quad*(t+1)**2
    d=mass(-2)/mass(3)
    multipliers=[mass(4),mass(-6),d]
    assert (u*d-h).contains(0) and (mass(4)*mass(-6)-p).contains(0)
    print("线性复因子必需的虚部平方、共同二次因子的实轴下界",(b-a*a).str(12),minimum.str(12))
    print("共同因子的两系数、U/E/D质量倍率",lin.str(12),quad.str(12),
          [v.str(12) for v in multipliers])
    positions,refs,targets=source["geometry"]()
    grids=six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804))
    max_light=arb(0)
    min_heavy=None
    for scale,far in grids[4:]:
        data=six["spectrum"](scale,35,far)
        unit=(sum(z.log() for z in data[:9])/9).exp()
        masses=[(unit/x).sqrt()/32 for x in positions]
        for row in [*refs,*(r for group in targets.values() for r in group)]:
            ordered=sorted((masses[i] for i in row),key=lambda x:x.mid())
            assert ordered[0]*min(multipliers) > (-arb("26.87")).exp()
            max_light=max(max_light,ordered[8]*max(multipliers))
            tenth=ordered[9]*min(multipliers)
            min_heavy=tenth if min_heavy is None else min(min_heavy,tenth)
    print("最大第九层与最小第十层质量除以匹配尺度",max_light.str(12),min_heavy.str(12))
    assert max_light<1 and min_heavy>1
    upper = p.sqrt()+2
    tested_low = min(multipliers)
    tested_high = max(multipliers)
    assert arb(5)/4 < p and tested_low < arb(1)/2 < upper < tested_high
    assert tested_low < h/upper and 2*h < tested_high
    print("无需预设开启数的 U/E 倍率上界、D 倍率的包围",
          upper.str(12),(h/upper).str(12),(2*h).str(12))


if __name__=="__main__":
    verify()
