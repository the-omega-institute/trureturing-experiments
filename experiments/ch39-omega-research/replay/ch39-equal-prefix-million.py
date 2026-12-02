"""All prime-count prefixes through one million, on the 83 near-wall zero candidates."""
import argparse,json
from hashlib import sha256
from math import isqrt
from pathlib import Path
from runpy import run_path
from flint import acb,arb,ctx

HERE=Path(__file__).resolve().parent
SOURCE=run_path(str(HERE/'ch39-high-zero-prime-gibbs.py'))
BASE=SOURCE['BASE']


def prime_logs(cutoff):
    sieve=bytearray(b'\1')*(cutoff+1)
    sieve[:2]=b'\0\0'
    for p in range(2,isqrt(cutoff)+1):
        if sieve[p]:
            sieve[p*p::p]=bytes((cutoff-p*p)//p+1)
    return [(p,arb(p).log()) for p in range(2,cutoff+1) if sieve[p]]


def scan(part):
    ctx.prec,ctx.threads=160,1
    raw=SOURCE['EVIDENCE'].read_bytes()
    BASE['require'](sha256(raw).hexdigest()==SOURCE['EXPECTED_SHA'],'wrong input')
    cases=[c for row in json.loads(raw)['segments'] for c in row['cases']]
    start,end=(part-1)*len(cases)//30,part*len(cases)//30
    logs=prime_logs(1_000_000)
    cutoff=arb(1)/8
    pi=arb.pi();omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    settings={}
    for ix,(lo,hi) in enumerate(BASE['WINDOWS']):
        d=(arb(lo)/10**15).union(arb(hi)/10**15)
        h=pi*d
        T=arb(29)/(21 if ix in (0,3) else 15)
        C=(arb('18.2125926048')-arb('0.0000010246'))*abs(d)*20_000_000/(2*pi*h.cos())
        arm=acb(2*h.sin()**2,-(2*h).sin())*20_000_000/T
        D=acb(0,-1 if lo>0 else 1)*acb(0,2*h).exp()/h.cos()
        BASE['require'](C-cutoff/h.cos()>arb(1)/200,'coherence shortcut not positive')
        settings[ix]=(C,arm,D)
    records=[]
    for k,n,j,windows in cases[start:end]:
        gamma=acb.zeta_zero(n).imag
        total=acb(0)
        skipped=direct=0
        smallest=arb(2)
        closest=None
        for count,(p,logp) in enumerate(logs,1):
            total+=acb(0,gamma*logp).exp()
            if abs(total)<count*cutoff:
                skipped+=1
                continue
            direct+=1
            z=total/count
            for ix,_ in windows:
                C,arm,D=settings[ix]
                terms=[(m*(-(o*arm*z).real).exp(),-(o*D*z).real)
                       for m,o in ((7,1),(6,omega),(6,omega.conjugate()))]
                slope=C-sum(w*s for w,s in terms)/sum(w for w,s in terms)
                BASE['require'](slope>0,f"unresolved prefix: ordinal {n}, p={p}, window {ix}")
                if slope.lower()<smallest:
                    smallest=slope.lower();closest=(p,ix)
        records.append({'n':n,'k':k,'small_coherence_prefixes':skipped,'direct_prefixes':direct,
                        'smallest_direct_lower_bound':smallest.str(22),'closest':closest})
    return {'part':part,'indices':[start,end],'number_of_primes':len(logs),'records':records}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('part',type=int,choices=range(1,31))
    print(json.dumps(scan(p.parse_args().part),separators=(',',':')))
