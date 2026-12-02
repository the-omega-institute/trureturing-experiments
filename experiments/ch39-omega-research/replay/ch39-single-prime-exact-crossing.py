"""Find actual prime-two zero phases with a stable angle in the certified top-input cell."""
import argparse
from cmath import exp
import json
import math
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE/"ch39-critical-prime-share.py"))
CLOCK,require = BASE["BASE"],BASE["BASE"]["require"]
EDGES = ("2.23530e-9","2.23550e-9")


def proposal():
    d = 2.2354e-9
    h = math.pi*d
    lam = 5e-8
    arm = -2j*exp(1j*h)*math.sin(h)/((29/15)*lam)
    velocity = -1j*exp(2j*h)
    def slope(shift):
        z = -1j*exp(1j*shift)
        rotations = (1,exp(2j*math.pi/3),exp(-2j*math.pi/3))
        weights = [m*math.exp(-(r*arm*z).real) for r,m in zip(rotations,(7,6,6))]
        return 18.212592605*d/(2*math.pi*lam)+sum(w*(r*velocity*z).real for r,w in zip(rotations,weights))/sum(weights)
    low,high=0.,0.5
    for _ in range(50):
        m=(low+high)/2
        if slope(m)<0: low=m
        else: high=m
    return round((low+high)/2*10**10)


def phase(n,sign):
    gamma = acb.zeta_zero(n).imag
    return gamma,acb(0,sign*gamma*arb(2).log()).exp()


def endpoints(z):
    slopes=[]
    for j,d in enumerate(map(arb,EDGES)):
        par = BASE["parameters"](d)
        H = BASE["linear_data"](z,par)
        weights = [m*h.exp() for m,h in zip(BASE["MULT"],H[:3])]
        curv = (arb("18.2125926051")+arb("0.0000010246")) if j==0 else (arb("18.2125926048")-arb("0.0000010246"))
        force = curv*d/(2*arb.pi()/20_000_000*(arb.pi()*d).cos())
        slopes.append(force-sum(w*v for w,v in zip(weights,H[3:]))/sum(weights))
    return slopes


def coherent():
    ctx.prec=160
    shift=arb(proposal())/10**10
    z=acb(0,-1)*acb(0,shift).exp()
    eps=arb(0,arb(1)/10**8)
    left,right=endpoints(z+acb(eps,eps))
    require(left<0<right,"phase neighborhood failed")
    return dict(shift_ticks=proposal(),shift_denominator=10**10,phase_coordinate_radius="1e-8",inside_upper=left.upper().str(16),outside_lower=right.lower().str(16))


def witness(n,k,sign):
    ctx.prec=192
    require(sign in (-1,1),"angle sign")
    gamma,z = phase(n,sign)
    l,r=endpoints(z)
    a,b=map(arb,EDGES)
    angle=sign*a.union(b)
    v,q=CLOCK["clocks"]()
    wall=abs(q*(k-angle)-CLOCK["integer"]((q*k+arb(1)/2).floor()))
    detune=(k-angle)/gamma-v
    if l<0<r and wall<arb(1)/1024 and abs(detune)<arb(2)**-48:
        return dict(ordinal=n,winding=k,sign=sign,prime=2,height=gamma.str(24),
                    inner_upper=l.upper().str(15),outer_lower=r.lower().str(15),
                    first_clock_distance=wall.str(15),detuning=detune.str(15))
    return None


def search(part,limit):
    ctx.prec,ctx.threads=128,1
    v,q=CLOCK["clocks"]()
    speed,ratio=float(v),float(q)
    wave=math.log(2)/(2*math.pi);shift=proposal()/10**10/(2*math.pi)
    h0,h1=4_000_000_000,200_000_000_000
    a=math.ceil(speed*(h0+(h1-h0)*(part-1)/30))
    b=math.floor(speed*(h0+(h1-h0)*part/30))
    records=[]
    for k in CLOCK["windings"](a,b,q,arb(1)/1024,arb(7)/10**9):
        wall=abs(ratio*k-round(ratio*k))
        if wall>=0.00097:continue
        center=k/speed
        for sign in (-1,1):
            for side in (-1,1):
                anchor=sign*(-.25+side*shift)
                m=round(wave*center-anchor)
                t=(m+anchor)/wave
                if abs(t-center)<0.96*2**-48*center/speed:
                    records.append((wall,k,sign,side,m))
    records.sort()
    ctx.prec=96
    exact_shift=arb(proposal())/10**10
    radius=arb("0.00010")/arb(2).log()
    for j,(_,k,sign,side,m) in enumerate(records[:limit],1):
        t=(2*arb.pi()*(m-arb(sign)/4)+sign*side*exact_shift)/arb(2).log()
        lo=CLOCK["integer"]((t-radius).lower().zeta_nzeros())
        hi=CLOCK["integer"]((t+radius).upper().zeta_nzeros())
        for n in range(lo+1,hi+1):
            w=witness(n,k,sign)
            if w:return dict(part=part,ranked=len(records),tried=j,witness=w)
    return dict(part=part,ranked=len(records),tried=min(limit,len(records)),witness=None)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group(required=True)
    group.add_argument("--part",type=int,choices=range(1,31))
    group.add_argument("--witness",type=int,nargs=3)
    group.add_argument("--coherent",action="store_true")
    p.add_argument("--limit",type=int,default=260)
    args=p.parse_args()
    if args.witness:
        res=witness(*args.witness);require(res is not None,"invalid witness")
    else:res=coherent() if args.coherent else search(args.part,args.limit)
    print(json.dumps(res,separators=(",",":")))
