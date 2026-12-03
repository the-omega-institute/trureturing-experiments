"""Certify spontaneous selection of an equal-prime prefix among all monotone finite priors."""
from pathlib import Path
from hashlib import sha256
from math import isqrt
from runpy import run_path
import json
from flint import acb,arb,ctx

HERE=Path(__file__).resolve().parent
ENERGY=run_path(str(HERE/'ch39-label-budget-energy.py'))
K=10_000_000


def check(test,message):
    if not test:raise ArithmeticError(message)


def tail():
    h=arb('0.14');a=1+h;y=arb(K);H=arb(2)*10**9
    pi=arb.pi()
    mass=9+(H+2).log()/2
    I=2*(96+3*(H+2).log())
    e=y.log()**2/(8*pi*y.sqrt())
    ea=a.sqrt()*(a*y).log()**2/(8*pi*y.sqrt())
    return ((a**(arb(3)/2)+1)*4*mass/(3*h*y.sqrt())+(a**(arb(5)/4)+1)*I/(h*y**(arb(3)/4))
            +(a*a+1)/(h*1000**2)+h+ea+3*e)/(1-e)


def certify_one(n,chosen):
    ctx.prec,ctx.threads=160,1
    E,_=ENERGY['energy'](n,{p:1 for p in chosen})
    moment=arb('0.315')
    floor=-(2*arb.pi()*moment/(20_000_000*19))**2/(2*arb('1.3457'))
    check(tail()<moment and floor>E,'uniform energy for small prime means')
    g=acb.zeta_zero(n).imag
    check(1000<g<2_000_000_000,'height range')
    sieve=bytearray([1])*(K+1)
    for p in range(2,isqrt(K)+1):
        if sieve[p]:sieve[p*p::p]=bytes((K-p*p)//p+1)
    theta=arb(0);raw=acb(0);logged=acb(0);count=0;next_block=0
    small=[];compared=[];gaps=[(floor-E).lower()]
    trace=sha256()
    for p in range(2,K+1):
        if not sieve[p]:continue
        if count==next_block:
            length=min(4096,max(1,count//32))
            # Determine whether the next block as a whole sits in the small disk.
            # If the test fails, examine the next prefix exactly and start a new block.
            safe=bool(abs(raw)+length<moment*(count+length))
            if not safe:length=1
            next_block=count+length
            trace.update(f'{count} {length} {int(safe)}\n'.encode())
        logp=arb(p).log();z=acb(0,g*logp).exp()
        theta+=logp;raw+=z;logged+=logp*z
        count+=1
        if p<=3000:small.append(p)
        if not safe and not abs(raw)<moment*count:
            check(p<=3000,'direct-energy prefix unexpectedly long')
            if len(small)==len(chosen):
                check(small==chosen,'target prefix')
            else:
                competitor,_=ENERGY['energy'](n,dict.fromkeys(small,1))
                check(competitor>E,('lower competing prefix',n,p,competitor,E))
                gaps.append((competitor-E).lower())
                compared.append(dict(last_prime=p,gap_lower=(competitor-E).lower().str(18)))
    check(count==664579,'sieve count')
    L=arb(K).log()
    anchor=moment*(count-theta/L)-abs(raw-logged/L)
    check(anchor>0,'Abel anchor')
    gap=min(gaps)
    tau=(arb(29)/21)/20_000_000**2
    leak=(-arb('1e-20')/tau).expm1()/(-gap/tau).expm1()
    return dict(ordinal=n,unique_prefix=chosen,energy=[E.lower().str(18),E.upper().str(18)],
                other_prefix_energy_gap_lower=gap.str(18),outside_winner_mixture_upper_at_1e20=leak.upper().str(18),energy_lower_for_small_means=floor.lower().str(18),
                finite_block_digest=trace.hexdigest(),prime_count=count,Abel_anchor_slack=anchor.str(18),
                direct_comparisons=compared)


def certify():
    return [certify_one(4677296508,[2,3]),certify_one(5172506638,[2,3,5])]


if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
