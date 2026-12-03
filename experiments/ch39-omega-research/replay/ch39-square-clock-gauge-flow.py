"""Integrate the two-loop gauge residual on the full angular enclosures of two clock hits."""
import argparse,json
from pathlib import Path
from contextlib import redirect_stdout
from runpy import run_path
import sys
from flint import arb,ctx

HERE=Path(__file__).resolve().parent


def certify(part,sources=HERE):
    model=run_path(str(sources/'ch39-fixed-mass-split-wilson-crossings.py'))
    records=json.loads((HERE/'ch39-square-clock-witness.json').read_bytes())
    with redirect_stdout(sys.stderr):
        make=model['setup']()
    ctx.prec,ctx.threads=160,1
    start,step=arb('0.8573'),arb('0.0086')/30
    y=(start+(part-1)*step).union(start+part*step)
    low,mid,hi=map(arb,('26.6240','26.6246','26.6252'))
    result=[]
    for record in records[:2]:
        a,b=record['angle_ticks']
        theta=arb(a).union(arb(b))/10**8
        flow=make(theta,'top')
        flow.initial_top=2*y.log()
        with redirect_stdout(sys.stderr):
            first,center,last=flow.evolve((low,mid,hi))
        if not first[3]>0>last[3]:raise ValueError('clock time interval')
        _,_,speed=flow.tube(low,hi-low,first)
        tail=arb(0,flow.tail)
        dp,dr=(speed[i]+tail for i in (3,4))
        if not dp<0:raise ValueError('nonunique crossing time')
        r=-center[4]+center[3]*dr/dp
        result.append(dict(ordinal=record['ordinal'],residual_lo=r.lower().str(17),residual_hi=r.upper().str(17)))
    return dict(part=part,observations=result)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('part',type=int,choices=range(1,31))
    p.add_argument('--sources',type=Path,default=HERE)
    a=p.parse_args()
    print(json.dumps(certify(a.part,a.sources)))
