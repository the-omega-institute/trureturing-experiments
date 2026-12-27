from pathlib import Path
from os import environ
import sys
from runpy import run_path
REPLAY = Path(environ["OMEGA_CLOCK_MODEL"]).resolve()
def cache_run(path): return run_path(str(path))
def model(): return cache_run(REPLAY / "ch39-joint-flavor-time-prefix.py")
from threshold import moments,arb,acb,ctx


def inputs(precision):
    ctx.prec,ctx.cap,ctx.threads=precision,3,1
    M,targets=moments(2)
    n0,n1,n2=M[::-1]
    e,ref,poles,slopes=exp['shared']['flavor_data']()
    h0=acb.zeta_zero(8359).imag
    def eval_at(b):
        a=(b*n1-n2)/(b*n0-n1)
        v=(b*n0-n1)/(b-a)
        u=(n1-a*n0)/(b-a)
        D=lambda x:(1+x)*(1+4*x)
        score=v*D(a)*exp['gradient'](a,poles,slopes)+u*D(b)*exp['gradient'](b,poles,slopes)
        c=[w*(1-z)*(4-z)/((1+z*a)**2*(1+z*b)) for z,w in zip(poles,slopes)]
        return score,sum(c),a,v*D(a),u*D(b)
    return eval_at,h0


if __name__=='__main__':
    model()
    exp=cache_run(REPLAY/'ch39-physical-shared-scale.py')
    ev,h0=inputs(256)
    for b in [1e4,1e5,1e6,1e7,1e8,1e9]:
        b=arb(b)
        print('b',b.str(4),'score upper; sign cert',*[v.str(9) for v in ev(b)[:2]])
    lo,hi=arb(1e4),arb(1e12)
    for _ in range(140):
        b=(lo+hi)/2
        if ev(b)[0]>0: hi=b
        else:
            assert ev(b)[0]<0
            lo=b
    b=lo.union(hi)
    score,coef,a,w0,w1=ev(b)
    A=h0*b.sqrt()
    contact=A/a.sqrt()
    print('root b',b.str(22),'A',A.str(22),'coef',coef.str(18),'a',a.str(20),'contact height',contact.str(17))
    print('weights',w0.str(18),w1.str(18),'index near contact',contact.zeta_nzeros())
