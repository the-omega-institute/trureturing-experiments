"""Certify actual angular vacua and exact gauge crossings with fixed finite integer labels."""
import argparse,json,sys
from contextlib import redirect_stdout
from pathlib import Path
from runpy import run_path
from flint import arb,ctx

HERE=Path(__file__).resolve().parent


def certify(sources=HERE):
    clock=run_path(str(HERE/'ch39-square-clock-witness.py'))
    model=run_path(str(sources/'ch39-fixed-mass-split-wilson-crossings.py'))
    with redirect_stdout(sys.stderr):
        make=model['setup']()
    result=[]
    params=[(4_677_296_508,14_186_947,21,3,-1,1),(5_172_506_638,15_607_834,21,5,-1,1),
            (2_006_067_121,6_362_655,21,19,-1,3),(2_671_734_878,8_345_023,21,25,1,4)]
    for args in params:
        row=clock['enclose'](*args)
        row['blocklength']=args[-1]
        a,b=row['angle_ticks']
        angle=arb(a).union(arb(b))/10**8
        faces=[]
        low,mid,hi=map(arb,('26.6240','26.6246','26.6252'))
        for y in ('0.8573','0.8659'):
            flow=make(angle,'top')
            flow.initial_top=2*arb(y).log()
            with redirect_stdout(sys.stderr):
                left,center,right=flow.evolve((low,mid,hi))
            if not left[3]>0>right[3]:raise ArithmeticError('time bracket')
            _,_,speed=flow.tube(low,hi-low,left)
            tail=arb(0,flow.tail)
            dp,dr=(speed[j]+tail for j in (3,4))
            if not dp<0:raise ArithmeticError('unique P root')
            r=-center[4]+center[3]*dr/dp
            faces.append(r)
        if not faces[0]<0<faces[1]:raise ArithmeticError('top faces do not bracket')
        row['d12_at_d13_zero']=[r.str(18) for r in faces]
        result.append(row)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sources',type=Path,default=HERE)
    print(json.dumps(certify(p.parse_args().sources),indent=2))
