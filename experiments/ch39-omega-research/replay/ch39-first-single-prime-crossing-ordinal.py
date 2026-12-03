"""Exhaust the two-clock/prime-two candidates in a fixed gauge-accessible angular cell."""
import argparse,json
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from flint import acb,arb,ctx

HERE=Path(__file__).resolve().parent
SEARCH=run_path(str(HERE/"ch39-single-prime-exact-crossing.py"))
CLOCK=SEARCH["CLOCK"]
BASE=SEARCH["BASE"]
require=CLOCK["require"]
HEIGHT=22_122_000_000
DEPTH=23
PARTS=30


def force_limits(d,z):
    h=BASE["linear_data"](z,BASE["parameters"](d))
    weights=[m*v.exp() for m,v in zip(BASE["MULT"],h[:3])]
    shell=sum(w*v for w,v in zip(weights,h[3:]))/sum(weights)
    factor=d/(2*arb.pi()/20_000_000*(arb.pi()*d).cos())
    return arb("18.2125915802")*factor-shell,arb("18.2125936297")*factor-shell


def arcs():
    a,b=map(arb,SEARCH["EDGES"])
    grid=2**DEPTH
    keep=[]
    def visit(left,right):
        phi=(arb(left)/grid).union(arb(right)/grid)
        z=acb(0,2*arb.pi()*phi).exp()
        low_at_left,high_at_left=force_limits(a,z)
        low_at_right,high_at_right=force_limits(b,z)
        if low_at_left>0 or high_at_right<0:return
        if right-left==1 or high_at_left<0<low_at_right:
            if keep and keep[-1][1]==left:keep[-1][1]=right
            else:keep.append([left,right])
            return
        middle=(left+right)//2
        visit(left,middle);visit(middle,right)
    visit(0,grid)
    require(bool(keep),"empty outer phase set")
    return keep


def certify(part):
    ctx.prec,ctx.threads=160,1
    a,b=map(arb,SEARCH["EDGES"]);v,q=CLOCK["clocks"]()
    cap,tau,wave=arb(2)**-48,arb(1)/1024,arb(2).log()/(2*arb.pi())
    require(0<v-cap<v+cap and b/(v-cap)<1 and CLOCK["integer"](arb(1).zeta_nzeros())==0,"zero or negative winding")
    bound=CLOCK["integer"](((v+cap)*HEIGHT+b).floor())
    first=1+(part-1)*bound//PARTS;last=part*bound//PARTS
    keep=arcs();boundaries={sign:[(arb(l)/2**DEPTH,arb(r)/2**DEPTH) if sign==1 else (1-arb(r)/2**DEPTH,1-arb(l)/2**DEPTH) for l,r in keep] for sign in (-1,1)}
    candidate_count=clock_count=interval_count=0
    potential=[];trace=sha256()
    for k in CLOCK["windings"](first,last,q,tau,b):
        candidate_count+=1
        j=CLOCK["integer"]((q*k+arb(1)/2).floor())
        for sign in (-1,1):
            dlo,dhi=(a,b) if sign==1 else (-b,-a)
            if abs(q*(k-dlo.union(dhi))-j)>tau:continue
            clock_count+=1
            lo=((k-dhi)/(v+cap)).lower()
            hi=((k-dlo)/(v-cap)).upper()
            if lo>HEIGHT:continue
            hi=min(hi,arb(HEIGHT))
            first_turn=CLOCK["integer"]((wave*lo).floor());last_turn=CLOCK["integer"]((wave*hi).floor())
            for turn in range(first_turn,last_turn+1):
                for l,r in boundaries[sign]:
                    lower=max(lo,((turn+l)/wave).lower())
                    upper=min(hi,((turn+r)/wave).upper())
                    if lower>upper:continue
                    interval_count+=1
                    margin=arb(2)**-64
                    n0=CLOCK["integer"]((lower-margin).lower().zeta_nzeros())
                    n1=CLOCK["integer"]((upper+margin).upper().zeta_nzeros())
                    trace.update(f"{k} {sign} {turn} {n0} {n1}\n".encode())
                    for n in range(n0+1,n1+1):
                        gamma,z=SEARCH["phase"](n,sign)
                        if gamma>HEIGHT or abs((k-dlo.union(dhi))/gamma-v)>cap:continue
                        if force_limits(a,z)[0]>0 or force_limits(b,z)[1]<0:continue
                        witness=SEARCH["witness"](n,k,sign)
                        potential.append(dict(ordinal=n,winding=k,sign=sign,uniform_witness=witness is not None))
    return dict(part=part,first_winding=first,last_winding=last,max_winding=bound,
                outer_arcs=keep,denominator=2**DEPTH,modular_candidates=candidate_count,
                signed_clock_cases=clock_count,phase_height_intersections=interval_count,
                count_trace_sha256=trace.hexdigest(),survivors=potential)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("part",type=int,choices=range(1,PARTS+1))
    print(json.dumps(certify(p.parse_args().part),separators=(",",":")))
