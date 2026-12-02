"""Search for a high actual zero giving a flat-wall angular minimum with only prime 2."""
import argparse
import json
import math
from pathlib import Path
from runpy import run_path

from flint import arb, acb, ctx

HERE=Path(__file__).resolve().parent
MODEL=run_path(str(HERE/"ch39-critical-prime-share.py"))
CLOCK=MODEL["BASE"]
require=CLOCK["require"]


def discovery(part):
    # Approximate ranking is used only to propose points. Each positive witness is re-certified.
    v,q=CLOCK["clocks"]()
    wave=float(arb(2).log()/(2*arb.pi()))
    speed,ratio=float(v),float(q)
    cap=2**-48
    h0,h1=4_000_000_000,200_000_000_000
    a=math.ceil(speed*(h0+(h1-h0)*(part-1)/30))
    b=math.floor(speed*(h0+(h1-h0)*part/30))
    records=[]
    for k in CLOCK["windings"](a,b,q,arb(1)/1024,arb(7)/10**9):
        wall=abs(ratio*k-round(ratio*k))
        if wall>=0.00097:
            continue
        t0=k/speed
        cycles=wave*t0
        m=round(cycles-.25)
        for numerator,anchor in ((1,m+.25),(3,round(cycles-.75)+.75)):
            t=anchor/wave
            if abs(t-t0) < 0.96*cap*t0/speed:
                records.append((wall,k,int(anchor-numerator/4),numerator))
    return sorted(records)


def witness(n,k,sign):
    ctx.prec=192
    gamma=acb.zeta_zero(n).imag
    low,high=(arb(i)/CLOCK["D"] for i in CLOCK["WINDOWS"][2])
    z=acb(0,gamma*arb(2).log()).exp()
    # Conjugate the phase for a negative d to use the positive radial angle.
    folded=z if sign==1 else z.conjugate()
    bounds=[]
    for j,d in enumerate((low,high)):
        par=MODEL["parameters"](d)
        vals=MODEL["linear_data"](folded,par)
        weights=[m*val.exp() for m,val in zip(MODEL["MULT"],vals[:3])]
        curv=(arb("18.2125926051")+arb("0.0000010246")) if j==0 else (arb("18.2125926048")-arb("0.0000010246"))
        normalized=curv*d/(2*arb.pi()/20_000_000*(arb.pi()*d).cos())
        bounds.append(normalized-sum(w*x for w,x in zip(weights,vals[3:]))/sum(weights))
    angle=sign*low.union(high)
    v,q=CLOCK["clocks"]()
    detuning=(k-angle)/gamma-v
    anchor=CLOCK["integer"]((q*k+arb(1)/2).floor())
    wall=abs(q*(k-angle)-anchor)
    if not (bounds[0]<0<bounds[1] and abs(detuning)<arb(2)**-48 and wall<arb(1)/1024):
        return None
    require(arb("18.2125926048")-arb("0.0000010246")-4*arb.pi()**2/20_000_000-3*arb.pi()**2/(arb(29)/15)>arb("2.89"),
            "near-arc curvature")
    return dict(ordinal=n,winding=k,prime=2,temperature="29/15",sign=sign,height=gamma.str(26),
                first_clock_distance=wall.str(19),detuning=detuning.str(19),
                upper_inner_radial_slope=bounds[0].upper().str(18),lower_outer_radial_slope=bounds[1].lower().str(18))


def search(part,limit):
    ctx.prec,ctx.threads=128,1
    ranked=discovery(part)
    for i,(_,k,m,frac) in enumerate(ranked[:limit],1):
        ctx.prec=96
        t=(arb(m)+arb(frac)/4)*(2*arb.pi())/arb(2).log()
        rad=arb("0.00050")/arb(2).log()
        a,b=(t-rad).lower(),(t+rad).upper()
        n0=CLOCK["integer"](a.zeta_nzeros())
        n1=CLOCK["integer"](b.zeta_nzeros())
        for n in range(n0+1,n1+1):
            hit=witness(n,k,1 if frac==3 else -1)
            if hit is not None:
                return dict(part=part,ranked_candidates=len(ranked),tried=i,witness=hit)
    return dict(part=part,ranked_candidates=len(ranked),tried=min(len(ranked),limit),witness=None)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group(required=True)
    group.add_argument("--part",type=int,choices=range(1,31))
    group.add_argument("--witness",type=int,nargs=3,metavar=("ORDINAL","WINDING","SIGN"))
    p.add_argument("--limit",type=int,default=120)
    args=p.parse_args()
    if args.witness:
        n,k,sign=args.witness
        require(sign in (-1,1),"sign")
        value=witness(n,k,sign)
        require(value is not None,"invalid proposed witness")
    else:
        value=search(args.part,args.limit)
    print(json.dumps(value,separators=(",",":")))
