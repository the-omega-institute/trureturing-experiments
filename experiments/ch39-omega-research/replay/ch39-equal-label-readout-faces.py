"""Verify the gauge-flow and clock brackets on the complete rational-force windows."""
import argparse,json
from pathlib import Path
from runpy import run_path
from flint import acb,arb,ctx

HERE=Path(__file__).resolve().parent


def verify(sources=HERE):
    flow=run_path(str(sources/'ch39-fixed-mass-split-wilson-crossings.py'))
    ctypes=run_path(str(HERE/'ch39-common-clock-height-two-billion.py'))
    from contextlib import redirect_stdout
    from sys import stderr
    with redirect_stdout(stderr):
        make=flow['setup']()
    ctx.prec,ctx.threads=160,1
    clock_v,ratio=ctypes['clocks']()
    result=[]
    for record,k in zip(json.loads((HERE/'ch39-equal-label-phase-cells.json').read_bytes()),(14186947,15607834)):
        l,r=record['ticks'];n=record['ordinal']
        nturn=arb(l).union(arb(r))/10**5
        d=-nturn/10**9
        g=acb.zeta_zero(n).imag
        rate=abs((k-d)/g-clock_v)
        first=abs(ratio*(k-d)-ctypes['integer']((ratio*k+arb(1)/2).floor()))
        if not (rate<arb(2)**-48 and first<arb(1)/1024):raise ArithmeticError('clock enclosure')
        signs=[]
        lo,mid,hi=map(arb,('26.6240','26.6246','26.6252'))
        for y in ('0.8573','0.8659'):
            ode=make(nturn,'top')
            ode.initial_top=2*arb(y).log()
            with redirect_stdout(stderr):
                x,c,z=ode.evolve((lo,mid,hi))
            _,_,v=ode.tube(lo,hi-lo,x)
            tail=arb(0,ode.tail)
            dp,dr=(v[i]+tail for i in (3,4))
            if not (x[3]>0>z[3] and dp<0):raise ArithmeticError('crossing time')
            signs.append(-c[4]+c[3]*dr/dp)
        if not signs[0]<0<signs[1]:raise ArithmeticError('top endpoints')
        result.append(dict(ordinal=n,first_clock=first.str(18),rate_error=rate.str(18),top_faces=[[s.lower().str(18),s.upper().str(18)] for s in signs]))
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sources',type=Path,default=HERE)
    print(json.dumps(verify(p.parse_args().sources),indent=2))
