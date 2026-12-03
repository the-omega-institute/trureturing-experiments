"""Certify all large square budgets at one actual zero using its first three prime harmonics."""
import argparse,json
from math import isqrt
from pathlib import Path
from runpy import run_path
from flint import acb,arb,ctx

BASE=run_path(str(Path(__file__).with_name('ch39-square-budget-first-box.py')))
check=BASE['check']
K=10_000_000


def tail():
    x,h,H=arb(K),arb('0.15'),arb(9)*10**11
    a=1+h; pi=arb.pi()
    mass=9+(H+2).log()/2
    line=2*(96+3*(H+2).log())
    e=x.log()**2/(8*pi*x.sqrt())
    ea=a.sqrt()*(a*x).log()**2/(8*pi*x.sqrt())
    r=(a**(arb(3)/2)+1)*4*mass/(3*h*x.sqrt())
    v=(a**(arb(5)/4)+1)*line/(h*x**(arb(3)/4))
    c=(r+v+(a*a+1)/(h*1000**2)+h+ea+3*e)/(1-e)
    check(c<arb('0.338'),'analytic logarithmic prime bound')
    return arb('0.338')


def prime_cover(n):
    gamma=acb.zeta_zero(n).imag
    check(1000<gamma<arb(3)*10**11,'actual height')
    c=tail()
    sieve=bytearray([1])*(K+1)
    for p in range(2,isqrt(K)+1):
        if sieve[p]:
            sieve[p*p::p]=bytes((K-p*p)//p+1)
    sums=[acb(0) for _ in range(3)]
    logs=[acb(0) for _ in range(3)]
    theta=arb(0)
    max_excess=[0]*3
    count=0
    next_block=0
    for p in range(2,K+1):
        if not sieve[p]:
            continue
        # Within a block, each new prime contributes at most one in modulus.
        if count==next_block:
            length=1 if count<1000 else min(4096,count//20)
            for j,s in enumerate(sums):
                excess=(1000*(abs(s)-c*count+(1-c)*length)).upper().ceil()
                max_excess[j]=max(max_excess[j],int(excess.fmpz()))
            next_block+=length
        logp=arb(p).log()
        term=acb(0,gamma*logp).exp()
        for j,z in enumerate((term,term*term,term**3)):
            sums[j]+=z
            logs[j]+=z*logp
        theta+=logp
        count+=1
    check(count==664579,'whole prime sieve')
    L=arb(K).log()
    check(all(abs(s-q/L)<c*(count-theta/L) for s,q in zip(sums,logs)),'Abel anchor')
    return max_excess


def first_box(n,excess,cutoff):
    c=tail()
    x=arb(cutoff);pi=arb.pi();d=arb('2.230e-9')
    r=x.log()/(arb(2).sqrt()*x.sqrt()*(1-x.log()**2/(8*pi*x.sqrt())))
    m=[min(arb(1),c+arb(b)*r/1000) for b in excess]
    # The three directions have multiplicities (7,6,6). Harmonics 1 and 2
    # have multiplier 1/19 and harmonic 3 has multiplier 1.
    lam=arb(1)/20_000_000
    q=arb('18.2125915802')*d/(2*pi*lam)
    data=[]
    for denom in (15,21):
        a=2*(pi*d).sin()/(arb(29)*lam/denom)
        eu=m[0]/19
        eu2=(1+m[1]/19)/2
        eu3=(3*eu+m[2])/4
        eu4=(3+4*m[1]/19+arb(1)/19)/8
        # Taylor remainder for u exp(a u) after the quadratic term.
        num=eu+a*eu2+a**2*eu3/2+a**3*a.exp()*eu4/6
        den=(-a*eu).exp()
        clearance=q-num/den-pi*d
        data.append(dict(temp_denominator=denom,outward_clearance=clearance.str(18)))
    return dict(ordinal=n,cutoff=cutoff,excess_milliprimes=excess,moment_bounds=[x.str(15) for x in m],endpoints=data)


def certify(index):
    ctx.prec,ctx.threads=160,1
    ns,_=BASE['ordinals']()
    n=ns[index-1]
    excess=prime_cover(n)
    for x in (30000,100000,300000,1000000,3000000,10000000):
        result=first_box(n,excess,x)
        if all(arb(row['outward_clearance'])>0 for row in result['endpoints']):
            return result
    raise ArithmeticError(('large-budget proof gap',index,excess))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('index',type=int,choices=range(1,85))
    print(json.dumps(certify(p.parse_args().index)))
