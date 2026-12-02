"""Certify the ordinal, sign and required share of 67 at the least prime cutoff."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE / "ch39-prime-hull-through-sixty-one.py"))
BASE = PRIOR["BASE"]
HIGH = PRIOR["SMALL"]["HIGH"]
CRITICAL = 4_931_142_254
MULT = (7, 6, 6)


def cut_vertices(phases, cap):
    index = next(i for i,v in enumerate(phases) if v[1]==67)
    left,tip,right = phases[index-1][2],phases[index][2],phases[(index+1)%len(phases)][2]
    if cap==1:
        return [(left,right,tip)]
    lcap = left + cap*(tip-left)
    rcap = right + cap*(tip-right)
    return [(left,right,rcap),(left,rcap,lcap)]


def parameters(d):
    pi = arb.pi()
    sign = 1 if d>0 else -1
    temperature = arb(29)/(21 if abs(d)>arb(4)/10**9 else 15)
    h = pi*d
    lam = arb(1)/20_000_000
    arm = acb(2*h.sin()**2,-(2*h).sin())/(temperature*lam)
    derivative = acb(0,-sign)*acb(0,2*h).exp()/h.cos()
    curvature = arb("18.2125926048")-arb("0.0000010246")
    matter = curvature*abs(d)/(2*pi*lam*h.cos())
    variance_ceiling = (curvature-4*pi**2*lam)*temperature/(4*pi**2)
    return arm, derivative, matter, variance_ceiling


def linear_data(z, par):
    arm,derivative,_,_ = par
    omega = acb(-arb(1)/2,arb(3).sqrt()/2)
    rotations = (1,omega,omega.conjugate())
    return tuple(-(o*arm*z).real for o in rotations)+tuple(-(o*derivative*z).real for o in rotations)


def enclose(corners):
    return [a.union(b).union(c) for a,b,c in zip(*corners,strict=True)]


def positive(corners, hull, matter):
    weights = [m*h.exp() for m,h in zip(MULT,hull[:3],strict=True)]
    if sum(w*(matter-D) for w,D in zip(weights,hull[3:],strict=True))>0:
        return True
    # Taylor-expand from an arbitrary point of the triangle toward its vertices.
    # Barycentric summation cancels the linear term, leaving a uniform 2nd-order error.
    scores=[sum(m*row[i].exp()*(matter-row[i+3]) for i,m in enumerate(MULT)) for row in corners]
    error=arb(0)
    for i,w in enumerate(weights):
        hwidth = hull[i].upper()-hull[i].lower()
        dwidth = hull[i+3].upper()-hull[i+3].lower()
        error += w.upper()*(abs(matter-hull[i+3]).upper()*hwidth**2/2+hwidth*dwidth)
    return all(score>error for score in scores)


def convex(hull, ceiling):
    weights = [m*h.exp() for m,h in zip(MULT,hull[:3],strict=True)]
    means = [weight.mid() for weight in weights]
    center = (sum(w*val.mid() for w,val in zip(means,hull[3:],strict=True))/sum(means)).mid()
    return sum(w*(ceiling-(val-center)**2) for w,val in zip(weights,hull[3:],strict=True))>0


def whole_window(triangles, window):
    lo,hi = (arb(v)/BASE["D"] for v in BASE["WINDOWS"][window])
    full = parameters(lo.union(hi))
    inner = parameters(hi if hi<0 else lo)
    stack=[]
    for t in triangles:
        stack.append(([linear_data(z,full) + linear_data(z,inner) for z in t],0))
    leaves=depth_max=convex_leaves=0
    while stack:
        corners,depth = stack.pop()
        data = enclose(corners)
        if positive([r[:6] for r in corners],data[:6],full[2]):
            accepted=True
        else:
            accepted=positive([r[6:] for r in corners],data[6:],inner[2]) and convex(data[:6],full[3])
            convex_leaves+=int(accepted)
        if accepted:
            leaves+=1
            depth_max=max(depth_max,depth)
            continue
        if depth>=40:
            raise ArithmeticError(f"unresolved derivative at window {window}, depth {depth}")
        a,b,c=corners
        midpoint = PRIOR["SMALL"]["midpoint"]
        ab,bc,ca=midpoint(a,b),midpoint(b,c),midpoint(c,a)
        stack.extend((t,depth+1) for t in [(a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)])
    return [leaves,depth_max,convex_leaves]


def scan(part):
    ctx.prec,ctx.threads=192,1
    raw=HIGH["EVIDENCE"].read_bytes()
    BASE["require"](sha256(raw).hexdigest()==HIGH["EXPECTED_SHA"],"changed zero certificate")
    cases=[c for segment in json.loads(raw)["segments"] for c in segment["cases"]]
    start,end=(part-1)*len(cases)//30,part*len(cases)//30
    rows=[]
    for k,n,j,windows in cases[start:end]:
        gamma=acb.zeta_zero(n).imag
        phases=[]
        for p in (*PRIOR["PRIMES"],67):
            turns=gamma*arb(p).log()/(2*arb.pi())
            angle=turns-BASE["integer"](turns.floor())
            phases.append((angle,p,acb(0,2*arb.pi()*angle).exp()))
        phases.sort(key=lambda v:v[0].mid())
        BASE["require"](all(a[0]<b[0] for a,b in zip(phases,phases[1:])), "uncertain order")
        for ix,_ in windows:
            if n==CRITICAL and ix in (2,3):
                cap=arb(9998)/10000
                label="9998/10000"
            else:
                cap=arb(1)
                label="1"
            try:
                counts=whole_window(cut_vertices(phases,cap),ix)
            except ArithmeticError as err:
                raise ArithmeticError(f"unresolved ordinal {n}, winding {k}, window {ix}") from err
            rows.append([n,k,ix,label,*counts])
    return {"part":part,"indices":[start,end],"rows":rows}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part",type=int,choices=range(1,31))
    print(json.dumps(scan(parser.parse_args().part),separators=(",",":")))
