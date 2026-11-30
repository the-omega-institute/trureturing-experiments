"""有限十六能级均匀钟在高度8000以内重现原连续窗的全盒背景首名。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

prior = run_path(str(Path(__file__).with_name("ch39-beat-window-unbounded-background-prior.py")))


def verify():
    ctx.prec=192
    a,b=[prior["fixed"]["native"]["shell"][i] for i in ("a","b")]
    shape=prior["fixed"]["SHAPE"]
    scale=(b-a)/12
    m=16
    def amplitude(z):
        return sum((((2*j+1-m)*z)/m).cos() for j in range(m))/m
    threshold = -12*amplitude(100*scale).log()
    zmax=8000*scale
    assert arb.pi()<zmax<m*arb.pi()
    high=1/(m*min((arb.pi()/m).sin(),(zmax/m).sin()))
    assert high < amplitude(100*scale)
    count=int(arb(100).zeta_nzeros().unique_fmpz())
    actual=[z.imag for z in acb.zeta_zeros(1,count)]
    ctl=prior["smooth"]
    alt=[ctl["first_midpoint"]()]+[ctl["control"]["smooth"](n) for n in range(2,count+2)]
    assert alt[-2]<100<alt[-1] and len(actual)==29
    scalar=prior["scalar_error"]()
    for rows,winner in ((actual,4),(alt[:-1],5)):
        params=[]
        for t in rows:
            x,y=(a*t).sin()**2,(b*t).sin()**2
            params.append((8*shape*x*y*(1+2*(x+y)-4*shape*x*y),-12*amplitude(scale*t).log()))
        chosen, bias=params[winner-1]
        gap=arb(10**6)
        for T in (10000,50000):
            gap=gap.min(T*(threshold-bias)/13**4-chosen)
            for j,(g,p) in enumerate(params,1):
                if j!=winner:
                    gap=gap.min(g-chosen+T*(p-bias)/13**4)
        assert gap-scalar>arb(".006") and bias>0 and chosen>0
        print("高度不超过8000的首名、全温区余量、对应有限钟回归概率",
              winner,(gap-scalar).str(12),(-bias).exp().str(12))


if __name__=="__main__":
    verify()
