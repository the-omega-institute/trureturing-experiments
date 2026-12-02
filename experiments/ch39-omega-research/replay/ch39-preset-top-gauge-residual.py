"""Enclose a fixed-weight stable-angle target for each slice of the full top-input band."""
import argparse,json
from contextlib import redirect_stdout
from pathlib import Path
from runpy import run_path
from sys import stderr

from flint import acb,arb,ctx

HERE=Path(__file__).resolve().parent
def trial(part,sources):
    with redirect_stdout(stderr):
        mod=run_path(str(sources/'ch39-fixed-mass-split-wilson-crossings.py'))
        require,make=mod['require'],mod['setup']()
        ctx.prec,ctx.threads=160,1
        top=arb("0.8573")
        step=arb("0.0086")/30
        interval=(top+step*(part-1)).union(top+step*part)
        low,center,high=map(arb,("26.6240","26.6246","26.6252"))
        def d12(angle):
            flow=make(angle,"top")
            flow.initial_top=2*interval.log()
            start,middle,stop=flow.evolve((low,center,high))
            require(start[3]>0>stop[3],"root time edges")
            _,_,speed=flow.tube(low,high-low,start)
            err=arb(0,flow.tail)
            dp,dr=(speed[i]+err for i in (3,4))
            require(dp<0,"root is simple")
            return -middle[4]+middle[3]*dr/dp
        # The secant is only a proposal; the entire final box is newly enclosed.
        a,b=arb("2.230"),arb("2.241")
        fa,fb=d12(a),d12(b)
        require(fa>0>fb,"strict angle bracket")
        est=(float(a)-float(fa.mid())*float(b-a)/(float(fb.mid())-float(fa.mid())))
        tick=round(est*10**7)
        narrow=(arb(tick-40)/10**7).union(arb(tick+40)/10**7)
        residual=d12(narrow)
        require(arb("2.230")<narrow<arb("2.241"),"trial box outside crossing")
    shell=run_path(str(HERE/'ch39-critical-prime-share.py'))
    ctx.prec=160
    def slope(nanoturns,z,topcurv):
        d=nanoturns/10**9
        params=shell['parameters'](d)
        h=shell['linear_data'](z,params)
        weights=[m*v.exp() for m,v in zip(shell['MULT'],h[:3])]
        material=arb("18.2125926051")+arb("0.0000010246") if topcurv else arb("18.2125926048")-arb("0.0000010246")
        return material*d/(2*arb.pi()/20_000_000*(arb.pi()*d).cos())-sum(w*v for w,v in zip(weights,h[3:]))/sum(weights)
    def z(ticks):
        return acb(0,-1)*acb(0,arb(ticks)/10**10).exp()
    lo,hi=0,4_000_000_000
    nanocenter=arb(tick)/10**7
    for _ in range(32):
        mid=(lo+hi)//2
        s=(slope(nanocenter,z(mid),True)+slope(nanocenter,z(mid),False))/2
        if s.mid()<0:lo=mid
        else:hi=mid
    z0=z(hi);eps=arb(0,arb("1e-9"));phase=z0+acb(eps,eps)
    left=slope(arb(tick-40)/10**7,phase,True)
    right=slope(arb(tick+40)/10**7,phase,False)
    require(left<0<right,"phase fails to force interior minimum")
    return dict(part=part,angle_ticks=[tick-40,tick+40],ticks_per_nanoturn=10**7,
                phase_ticks=hi,phase_ticks_per_radian=10**10,phase_box_radius="1e-9",
                gauge_residual_upper=abs(residual).upper().str(16),
                stricter_than_1e5=bool(abs(residual)<arb("1e-5")),
                inner_upper=left.upper().str(14),outer_lower=right.lower().str(14))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("part",type=int,choices=range(1,31));p.add_argument("--sources",type=Path,default=HERE)
    args=p.parse_args();print(json.dumps(trial(args.part,args.sources)))
