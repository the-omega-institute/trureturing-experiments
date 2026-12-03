"""Census finite budgets pk^2 <= X against both signs of the first gauge box."""
import argparse
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

from flint import acb, arb, ctx


def check(test, message):
    if not test:
        raise ArithmeticError(message)


def ordinals():
    source=Path(__file__).with_name('ch39-common-clock-zero-certificate.json').read_bytes()
    rows=json.loads(source)['segments']
    low=sorted({case[1] for segment in rows for case in segment['cases']})
    check(len(low)==83 and 11896671922 not in low,'original ordinal list')
    return low+[11896671922],sha256(source).hexdigest()


def classify(n, temp_denominator, limit):
    ctx.prec, ctx.threads = 160,1
    pi,lam=arb.pi(),arb(1)/20_000_000
    gamma=acb.zeta_zero(n).imag
    temp=arb(29)/temp_denominator
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    dirs=(1,omega,omega.conjugate())
    curv=arb('18.2125915802').union(arb('18.2125936297'))
    angles=[arb(s)*t/10**12 for s in (1,-1) for t in (2230,2241)]
    geometry=[]
    for d in angles:
        h=pi*d
        energy=acb(2*h.sin()**2,-(2*h).sin())/(temp*lam)
        velocity=acb(0,-1)*acb(0,2*h).exp()
        geometry.append((d,energy,velocity))
    sieve=bytearray([1])*(limit+1)
    for p in range(2,isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p]=bytes((limit-p*p)//p+1)
    events={}
    data={}
    for p in range(2,limit+1):
        if not sieve[p]:
            continue
        z=acb(0,gamma*arb(p).log()).exp()
        forces=[]
        for d,energy,velocity in geometry:
            weights=[m*(-(e*energy*z).real).exp() for m,e in zip((7,6,6),dirs)]
            # The same unknown F'(d) is shared across all labels. Multiplication
            # by the (positive) unnormalized partition sum leaves the sign intact.
            forces.append(sum(w*(curv*d+2*pi*lam*(e*velocity*z).real)
                              for w,e in zip(weights,dirs)))
        data[p]=forces
        for k in range(1,isqrt(limit//p)+1):
            x=p*k*k
            check(x not in events,'squarefree-kernel collision')
            events[x]=p
    keys=sorted(events)
    force=[arb(0) for _ in angles]
    runs={'positive':[],'negative':[],'uncertain_positive':[],'uncertain_negative':[]}
    def record(name,start,stop):
        if runs[name] and runs[name][-1][1]+1==start:
            runs[name][-1][1]=stop
        else:
            runs[name].append([start,stop])
    for i,start in enumerate(keys):
        stop=keys[i+1]-1 if i+1<len(keys) else limit
        force=[f+v for f,v in zip(force,data[events[start]])]
        for name,a,b in [('positive',force[0],force[1]),('negative',force[3],force[2])]:
            if a<0<b:
                record(name,start,stop)
            elif not (a>0 or b<0):
                record('uncertain_'+name,start,stop)
    return dict(ordinal=n,temp_denominator=temp_denominator,cutoff=[2,limit],atoms=len(keys),runs=runs)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('index',type=int,choices=range(1,85))
    parser.add_argument('temp_denom',type=int,choices=(15,21))
    parser.add_argument('--limit',type=int,default=30_000)
    args=parser.parse_args()
    check(args.limit>=2,'empty prime family')
    values,digest=ordinals()
    print(json.dumps(dict(case_index=args.index,input_sha256=digest,
                          **classify(values[args.index-1],args.temp_denom,args.limit))))
