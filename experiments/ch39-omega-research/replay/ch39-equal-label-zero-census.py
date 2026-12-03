"""Exhaust the first gauge box up to height two billion with two or three equal prime labels."""
import argparse,json
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from flint import arb,acb,ctx

HERE=Path(__file__).resolve().parent
CLOCK=run_path(str(HERE/'ch39-common-clock-height-two-billion.py'))
HEIGHT=2_000_000_000
PARTS=120


def geometry():
    pi=arb.pi()
    lam=arb(1)/20_000_000
    T=arb(29)/21
    curv=arb('18.2125915802').union(arb('18.2125936297'))
    rotation=acb(-arb(1)/2,arb(3).sqrt()/2)
    result={}
    for sign in (1,-1):
        ends=[]
        for edge in ('2.230e-9','2.241e-9'):
            d=arb(edge)
            h=sign*pi*d
            e=acb(2*h.sin()**2,-(2*h).sin())/(T*lam)
            v=acb(0,-sign)*acb(0,2*h).exp()
            ends.append(([(o*e,o*v,m) for o,m in ((1,7),(rotation,6),(rotation.conjugate(),6))],
                         curv*d/(2*pi*lam)))
        result[sign]=ends
    return result


def possible(gamma,parameters,logs):
    z=[acb(0,gamma*l).exp() for l in logs]
    ends=[[],[]]
    for i,(geom,matter) in enumerate(parameters):
        force=arb(0)
        for j,ph in enumerate(z,1):
            force+=sum(m*(-(e*ph).real).exp()*(matter+(v*ph).real) for e,v,m in geom)
            if j>=2:ends[i].append(force)
    return {size:(bool(ends[0][size-2]<0<ends[1][size-2])) for size in (2,3)
            if not (ends[0][size-2]>0 or ends[1][size-2]<0)}


def scan(part):
    ctx.prec,ctx.threads=160,1
    qint=CLOCK['integer']
    v,q=CLOCK['clocks']()
    beta,tol=arb(2)**-48,arb(1)/1024
    a,b=arb('2.230e-9'),arb('2.241e-9')
    if not (b/(v-beta)<1 and qint(arb(1).zeta_nzeros())==0 and beta<v):raise ArithmeticError('initial winding')
    last=qint(((v+beta)*HEIGHT+b).floor())
    lower,upper=1+(part-1)*last//PARTS,part*last//PARTS
    par=geometry()
    logs=[arb(p).log() for p in (2,3,5)]
    trace=sha256();rows=[];counts=[0,0,0,0]
    for k in CLOCK['windings'](lower,upper,q,tol,b):
        counts[0]+=1
        j=qint((q*k+arb(1)/2).floor())
        for sign in (1,-1):
            dd=sign*a.union(b)
            if abs(q*(k-dd)-j)>tol:continue
            counts[1]+=1
            loose=(k-dd)/(v-beta).union(v+beta)
            if loose.lower()>HEIGHT:continue
            clip=loose.lower().union(min(loose.upper(),arb(HEIGHT)))
            if not possible(clip,par[sign],logs):continue
            counts[2]+=1
            eps=arb(2)**-60
            n0=qint((clip.lower()-eps).zeta_nzeros())
            n1=qint((clip.upper()+eps).zeta_nzeros())
            trace.update(f'{k} {sign} {n0} {n1}\n'.encode())
            for n in range(n0+1,n1+1):
                counts[3]+=1
                g=acb.zeta_zero(n).imag
                if g>HEIGHT or abs((k-dd)/g-v)>beta:continue
                for size,inside in possible(g,par[sign],logs).items():
                    rows.append(dict(ordinal=n,winding=k,sign=sign,prime_count=size,strict_inside=inside,
                                     whole_clock_box=bool(abs((k-dd)/g-v)<beta and abs(q*(k-dd)-j)<tol and g<=HEIGHT)))
    return dict(part=part,first_winding=lower,last_winding=upper,counts=counts,count_digest=trace.hexdigest(),survivors=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('part',type=int,choices=range(1,PARTS+1))
    print(json.dumps(scan(p.parse_args().part)))
