"""从同一光滑计数中点只作一次固定割线修正，检验有限整数相位对交点的作用。"""
from pathlib import Path
from runpy import run_path

from flint import acb,arb

here = Path(__file__).parent
control = run_path(str(here/"ch39-smooth-count-gauge-control.py"))
hardy = run_path(str(here/"ch39-prime-hardy-gram-gauge.py"))["hardy"]
charged,decade = control["charged"],control["decade"]


def leading(t):
    theta = acb(arb(1)/4,t/2).lgamma().imag-t*arb.pi().log()/2
    count = int((t/(2*arb.pi())).sqrt().floor().unique_fmpz())
    return 2*sum((theta-t*arb(n).log()).cos()/arb(n).sqrt() for n in range(1,count+1))


def corrected(h,fn):
    midpoint = control["smooth"](h)
    delta = (arb.gram_point(h-1)-arb.gram_point(h-2))/16
    slope = (fn(midpoint+delta)-fn(midpoint-delta))/(2*delta)
    assert not slope.contains(0)
    return midpoint-fn(midpoint)/slope


def verify():
    model = charged["equal"]["shell"]()[0]
    seeds = (
        {36:("-.4157263548","28.457230764"),8359:("-.4298104544","28.621080107"),
         9931:("-.4168696188","28.468367959")},
        {36:("-.4310607581","28.637637587"),8359:("-.4262008293","28.577935449"),
         9931:("-.4181431183","28.482924838")})
    for name,fn,table in zip(("有限主和","含解析余项的 Hardy 函数"),(leading,hardy),seeds):
        estimates = {h:corrected(h,fn) for h in (35,*table)}
        logs = {h:charged["phase_spectra"](model,model["phases"](t),radius_text="1e-12")
                for h,t in estimates.items()}
        for h,seed in table.items():
            mass = [a+12*b for a,b in zip(logs[35],logs[h])]
            w,ell = decade["branches"]["root_box"](mass,*seed,117,refine=True)
            outer = (arb(seed[0])+arb(0,arb("2e-6")),arb(seed[1])+arb(0,arb("1e-4")))
            _,inside = decade["classify"](mass,outer)
            assert inside and arb("-.45")<w<arb("-.40")
            print(h,name,"一次修正的高度误差",(estimates[h]-acb.zeta_zero(h).imag).str(8),
                  "唯一匹配能标 GeV",(1000*ell.exp()).str(10),flush=True)


if __name__ == "__main__":
    verify()
