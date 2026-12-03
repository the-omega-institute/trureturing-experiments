"""Classify every integer scale and cutoff at the earliest fixed two-clock crossing."""
import argparse,json
from math import isqrt
from pathlib import Path
from runpy import run_path
from flint import acb,arb,ctx

LARGE=run_path(str(Path(__file__).with_name('ch39-square-budget-all-cutoffs.py')))
check=LARGE['check']


def scan_temperature(denom):
    n=11_896_671_922
    gamma=acb.zeta_zero(n).imag
    pi,lam=arb.pi(),arb(1)/20_000_000
    T=arb(29)/denom
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    dirs=(1,omega,omega.conjugate())
    curv=arb('18.2125915802').union(arb('18.2125936297'))
    geom=[]
    for sign in (1,-1):
        for t in (2230,2241):
            d=arb(sign*t)/10**12
            h=d*pi
            geom.append((acb(2*h.sin()**2,-(2*h).sin())/(T*lam),acb(0,-1)*acb(0,2*h).exp(),
                         curv*abs(d)/(2*pi*lam),sign))
    limit=30_000
    sieve=bytearray([1])*(limit+1)
    for p in range(2,isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p]=bytes((limit-p*p)//p+1)
    sums=[arb(0),arb(0)]
    small={}
    minimum=[arb(100) for _ in range(3)]
    for p in range(2,limit+1):
        if not sieve[p]:continue
        z=acb(0,gamma*arb(p).log()).exp()
        row=[]
        for e,v,m,sgn in geom:
            w=[k*(-(o*e*z).real).exp() for k,o in zip((7,6,6),dirs)]
            row.append(sum(wt*(m+sgn*(o*v*z).real) for wt,o in zip(w,dirs))/19)
        if p<=11:small[p]=row
        for i,idx in enumerate((0,2)):
            sums[i]+=row[idx]
            f2=small[2][idx]
            if p>=3:
                # If w_2/w_3 <= 1.31, every prefix is outward.
                minimum[0]=min(minimum[0],(sums[i]+min(arb(0),arb('0.31')*f2)).lower())
                bound=sums[i]+min(arb(0),f2/2)
                which=1 if p<7 else 2
                minimum[which]=min(minimum[which],bound.lower())
    check(minimum[0]>0 and minimum[2]+2*min(minimum[1],arb(0))>0,'prefix cone')
    catalog={}
    for X in range(2,12):
        cases=[]
        for M in range(1,16):
            weights={p:isqrt((M*M*X)//p) for p in small if p<=X}
            force=[sum(w*small[p][j] for p,w in weights.items()) for j in range(4)]
            states=[]
            for left,right in ((force[0],force[1]),(force[2],force[3])):
                if left<0<right:states.append('inside')
                elif left>0:states.append('closer')
                elif right<0:states.append('farther')
                else:raise ArithmeticError(('unresolved interval',X,M))
            if 'inside' in states:cases.append([M,*states])
        if cases:catalog[X]=cases
    return dict(temperature_denominator=denom,cone_margins=[v.str(17) for v in minimum],
                small_cutoff_hits=catalog)


def certify():
    ctx.prec,ctx.threads=160,1
    envelope=LARGE['certify'](84)
    check(envelope['cutoff']==30_000 and envelope['ordinal']==11_896_671_922,'large-cutoff overlap')
    return dict(large_budget=envelope,temperatures=[scan_temperature(q) for q in (15,21)])


if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
