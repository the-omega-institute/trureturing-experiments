"""Search one height strip for a prime-two minimum near a prescribed angular target."""
import argparse,json,math
from pathlib import Path
from runpy import run_path
from flint import acb,arb,ctx

HERE=Path(__file__).resolve().parent
BASE=run_path(str(HERE/"ch39-critical-prime-share.py"))
CLOCK,require=BASE["BASE"],BASE["BASE"]["require"]


def verify(n,k,sign,low_tick,high_tick):
    ctx.prec=192
    require(sign in (-1,1),"signed angle")
    gamma=acb.zeta_zero(n).imag
    z=acb(0,sign*gamma*arb(2).log()).exp()
    a,b=(arb(t)/10**16 for t in (low_tick,high_tick))
    signs=[]
    for d,curv in ((a,arb("18.2125936297")),(b,arb("18.2125915802"))):
        par=BASE["parameters"](d)
        row=BASE["linear_data"](z,par)
        weights=[m*e.exp() for m,e in zip(BASE["MULT"],row[:3])]
        signs.append(curv*d/(2*arb.pi()/20_000_000*(arb.pi()*d).cos())-sum(w*r for w,r in zip(weights,row[3:]))/sum(weights))
    v,q=CLOCK["clocks"]()
    full=sign*a.union(b)
    detune=(k-full)/gamma-v
    wall=abs(q*(k-full)-CLOCK["integer"]((q*k+arb(1)/2).floor()))
    if signs[0]<0<signs[1] and wall<arb(1)/1024 and abs(detune)<arb(2)**-48:
        return dict(ordinal=n,winding=k,sign=sign,first_clock_distance=wall.str(16),detuning=detune.str(16),radial_inner_upper=signs[0].upper().str(16),radial_outer_lower=signs[1].lower().str(16))
    return None


def search(cell,strip,limit):
    ctx.prec,ctx.threads=128,1
    v,q=CLOCK["clocks"]()
    speed,ratio=float(v),float(q)
    ang=cell["phase_ticks"]/10**10
    wave=math.log(2)/(2*math.pi)
    height_low=4_000_000_000+strip*2_000_000_000
    height_high=height_low+2_000_000_000
    a,b=math.ceil(speed*height_low),math.floor(speed*height_high)
    records=[]
    for k in CLOCK["windings"](a,b,q,arb(1)/1024,arb(7)/10**9):
        wall=abs(ratio*k-round(ratio*k))
        if wall>=0.00097:continue
        center=k/speed
        for sign in (-1,1):
            for side in (-1,1):
                anchor=sign*(-.25+side*ang/(2*math.pi))
                m=round(wave*center-anchor)
                if abs((m+anchor)/wave-center)<.96*2**-48*center/speed:
                    records.append((wall,k,sign,side,m))
    records.sort()
    width=arb("0.000009")/arb(2).log()
    shift=arb(cell["phase_ticks"])/10**10
    for j,(_,k,sign,side,m) in enumerate(records[:limit],1):
        ctx.prec=96
        center=(2*arb.pi()*(m-arb(sign)/4)+sign*side*shift)/arb(2).log()
        nl=CLOCK["integer"]((center-width).lower().zeta_nzeros())
        nr=CLOCK["integer"]((center+width).upper().zeta_nzeros())
        for n in range(nl+1,nr+1):
            result=verify(n,k,sign,*cell["angle_ticks"])
            if result:return dict(cell=cell["part"],strip=strip,checked=j,witness=result)
    return dict(cell=cell["part"],strip=strip,checked=min(len(records),limit),witness=None)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("cell",type=Path);p.add_argument("strip",type=int);p.add_argument("--limit",type=int,default=240)
    args=p.parse_args();print(json.dumps(search(json.loads(args.cell.read_bytes()),args.strip,args.limit)))
