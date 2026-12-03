"""Enclose angular minima and both geometric clock errors at actual integer budgets."""
import json
from math import isqrt
from pathlib import Path
from runpy import run_path
from flint import arb,acb,ctx

HERE=Path(__file__).resolve().parent
CLOCK=run_path(str(HERE/'ch39-single-prime-exact-crossing.py'))['CLOCK']


def enclose(n,winding,temp_den,x,sgn,blocklength=1):
    ctx.prec,ctx.threads=172,1
    gamma=acb.zeta_zero(n).imag
    pi,lam=arb.pi(),arb(1)/20_000_000
    dirs=(acb(1),acb(-arb(1)/2,arb(3).sqrt()/2),acb(-arb(1)/2,-arb(3).sqrt()/2))
    weights={p:isqrt(blocklength**2*x//p) for p in range(2,x+1) if not any(p%q==0 for q in range(2,isqrt(p)+1))}
    atoms=[(w*m,z*o) for p,w in weights.items() for z in (acb(0,arb(p).log()*gamma).exp(),) for m,o in zip((7,6,6),dirs)]
    T=arb(29)/temp_den
    def slope(t,upper):
        d=arb(t)/10**17
        h=sgn*d*pi
        e=acb(2*h.sin()**2,-(2*h).sin())/(T*lam)
        v=acb(0,-sgn)*acb(0,2*h).exp()
        amp=[m*(-(z*e).real).exp() for m,z in atoms]
        C=arb('18.2125936297' if upper else '18.2125915802')
        return C*d+2*pi*lam*sum(w*(v*z).real for w,(_,z) in zip(amp,atoms))/sum(amp)
    bounds=[]
    for upper in (True,False):
        a,b=223_000_000,224_100_000
        if not slope(a,upper)<0<slope(b,upper):raise ArithmeticError('first box not bracketed')
        while b-a>1:
            v=(a+b)//2
            s=slope(v,upper)
            if s<0:a=v
            elif s>0:b=v
            else:raise ArithmeticError('inconclusive interval sign')
        bounds.append(a if upper else b)
    v,q=CLOCK['clocks']()
    angle=sgn*arb(bounds[0]).union(arb(bounds[1]))/10**17
    wall=abs(q*(winding-angle)-CLOCK['integer']((q*winding+arb(1)/2).floor()))
    detune=abs((winding-angle)/gamma-v)
    if not (wall<arb(1)/1024 and detune<arb(2)**-48):raise ArithmeticError('clock tolerances')
    return dict(ordinal=n,winding=winding,temp_denominator=temp_den,budget=x,weights=weights,sign=sgn,
                angle_ticks=bounds,ticks_per_turn=10**17,wall_distance=wall.str(18),rate_error=detune.str(18))


if __name__=='__main__':
    print(json.dumps([enclose(*row) for row in ((1875332677,5969684,15,2,1),(3800928547,11653670,21,20,1),(11896671922,34422216,15,2,-1))],indent=2))
