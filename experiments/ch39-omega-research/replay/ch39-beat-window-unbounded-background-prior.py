"""拍频窗作为整盒背景权重时，在全部正编号中认证实际与平滑首名。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

root = Path(__file__).resolve().parent
fixed = run_path(str(root/"ch39-gauge-higgs-zero-temperature-7830.py"))
smooth = run_path(str(root/"ch39-smooth-midpoints-global-shell.py"))
volume = 13**4
low, high = 10000,50000
height_bound = 100


def scalar_error():
    z = arb.pi().sqrt()/(4*arb(low).sqrt())
    rho = 10*z
    assert rho<1
    return 2*arb.pi()*low*z**4*(80+270*rho/(1-rho))


def verify_table(name,heights,a,b,s,scalar):
    assert all(t<height_bound for t in heights) and all(x<y for x,y in zip(heights,heights[1:]))
    def penalty(t):
        w = ((b-a)*t/12).sinc()
        assert w>0
        return -12*w.log()
    threshold = penalty(arb(height_bound))
    x0=(b-a)*height_bound/12
    assert 0<x0<arb.pi() and x0.sinc()>1/arb.pi()
    pairs=[]
    for t in heights:
        x,y=(a*t).sin()**2,(b*t).sin()**2
        pairs.append((8*s*x*y*(1+2*(x+y)-4*s*x*y),penalty(t)))
    for divisor,winner in ((volume,4 if name=="实际" else 5),(1,1)):
        g,l=pairs[winner-1]
        gap=arb(10**9)
        for temp in (low,high):
            tail=temp*(threshold-l)/divisor-g
            gap=gap.min(tail)
            for n,(gg,ll) in enumerate(pairs,1):
                if n!=winner:
                    gap=gap.min(gg-g+temp*(ll-l)/divisor)
        advantage=gap-scalar
        assert advantage>(arb(".015") if divisor==volume and name=="实际" else
                          arb(".007") if divisor==volume else 1)
        print(name,"全盒窗次数、近端候选数、首名、联合每胞优势下界",
              volume//divisor,len(pairs),winner,advantage.lower().str(12))


def verify():
    ctx.prec=192
    a,b=[fixed["native"]["shell"][i] for i in ("a","b")]
    s=fixed["SHAPE"]
    actual_count=int(arb(height_bound).zeta_nzeros().unique_fmpz())
    actual=acb.zeta_zeros(1,actual_count)
    assert all(z.real==arb(1)/2 and z.imag>0 for z in actual)
    controls=[smooth["first_midpoint"]()]
    while controls[-1]<height_bound:
        controls.append(smooth["control"]["smooth"](len(controls)+1))
    assert controls[-1]>height_bound
    error=scalar_error()
    assert error<arb(".00225")
    print("两钟拍频半宽、高度分界、标量超额上界",(b-a).str(14),height_bound,error.upper().str(14))
    verify_table("实际",[z.imag for z in actual],a,b,s,error)
    verify_table("平滑",controls[:-1],a,b,s,error)


if __name__=="__main__":
    verify()
