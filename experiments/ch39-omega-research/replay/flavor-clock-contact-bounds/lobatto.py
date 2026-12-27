from pathlib import Path
import sys
import radau
from radau import cache_run,model,REPLAY,arb,ctx,moments,acb
from math import prod


def evaluate(b,N,poles,slopes):
    n0,n1,n2,n3=N
    a=(b*n2-n3)/(b*n1-n2)
    wa=(b*n1-n2)/(a*(b-a));wb=(n2-a*n1)/(b*(b-a))
    w0=n0-wa-wb
    D=lambda x:prod(1+k*k*x for k in (1,2,3))
    ca=wa*D(a);cb=wb*D(b)
    gradient=ca*ex['gradient'](a,poles,slopes)+cb*ex['gradient'](b,poles,slopes)
    residue=sum(s*prod(k*k-z for k in (1,2,3))/((1+z*a)**2*(1+z*b)) for z,s in zip(poles,slopes))
    return gradient,residue,a,(w0,ca,cb)


if __name__=='__main__':
    model();ex=cache_run(REPLAY/'ch39-physical-shared-scale.py')
    ctx.prec,ctx.cap=256,3
    _,_,po,sl=ex['shared']['flavor_data']()
    N=moments(3)[0][::-1]
    for b in [1e5,1e6,1e7,1e8,1e9]:
        print('upper candidate and residue',b,*[v.str(9) for v in evaluate(arb(b),N,po,sl)[:2]])
    lo,hi=arb(74000),arb(1e10)
    for _ in range(140):
        m=(lo+hi)/2
        value=evaluate(m,N,po,sl)[0]
        if value>0:hi=m
        else:
            assert value<0
            lo=m
    b=lo.union(hi)
    g,c,a,w=evaluate(b,N,po,sl)
    assert g.contains(0) and c>0 and min(w)>0
    A=acb.zeta_zero(8359).imag*b.sqrt();h=A/a.sqrt()
    print('b',b.str(18),'A',A.str(18),'contact',h.str(17),'index',h.zeta_nzeros().unique_fmpz())
    print('endpoint masses at infinity,contact,first',*[v.str(15) for v in w])
