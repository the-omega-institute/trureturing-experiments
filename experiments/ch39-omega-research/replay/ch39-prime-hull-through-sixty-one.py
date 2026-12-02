"""Isolate the short-line angular slope for the convex hull of all prime phases with p <= 61."""
import argparse,json
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb,arb,ctx

HERE=Path(__file__).resolve().parent
PRIMES=(2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61)
SMALL=run_path(str(HERE/"ch39-high-zero-simplex-slope.py"))
BASE=SMALL["BASE"]


def certify_triangle(corners,matter,ordinal,window):
    queue=[(corners,0)]
    leaves=depth_max=0
    while queue:
        vertices,depth=queue.pop()
        hull=[a.union(b).union(c) for a,b,c in zip(*vertices,strict=True)]
        score=sum(mult*hull[i].exp()*(matter-hull[i+3]) for i,mult in enumerate((7,6,6)))
        if score > 0:
            leaves+=1
            depth_max=max(depth_max,depth)
            continue
        if depth==32:
            raise ArithmeticError(f"unresolved slope: ordinal {ordinal}, window {window}, depth {depth}")
        a,b,c=vertices
        ab=SMALL["midpoint"](a,b)
        bc=SMALL["midpoint"](b,c)
        ca=SMALL["midpoint"](c,a)
        queue.extend((tri,depth+1) for tri in ((a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)))
    return leaves,depth_max


def scan(part):
    ctx.prec,ctx.threads=192,1
    raw=SMALL["HIGH"]["EVIDENCE"].read_bytes()
    BASE["require"](sha256(raw).hexdigest()==SMALL["HIGH"]["EXPECTED_SHA"],"input certificate differs")
    cases=[c for r in json.loads(raw)["segments"] for c in r["cases"]]
    start,end=(part-1)*len(cases)//30,part*len(cases)//30
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    rows=[]
    for k,n,_,windows in cases[start:end]:
        g=acb.zeta_zero(n).imag
        angles=[]
        for p in PRIMES:
            turns=g*arb(p).log()/(2*arb.pi())
            angle=turns-BASE["integer"](turns.floor())
            angles.append((angle,acb(0,2*arb.pi()*angle).exp()))
        angles.sort(key=lambda pair:pair[0].mid())
        BASE["require"](all(a[0]<b[0] for a,b in zip(angles,angles[1:])),"ambiguous phase order")
        for ix,_ in windows:
            lo,hi=(arb(a)/BASE["D"] for a in BASE["WINDOWS"][ix])
            d=lo.union(hi);h=arb.pi()*d
            temp=arb(29)/(21 if ix in (0,3) else 15)
            matter=(arb("18.2125926048")-arb("0.0000010246"))*abs(d)*20_000_000/(2*arb.pi()*h.cos())
            arm=acb(2*h.sin()**2,-(2*h).sin())*20_000_000/temp
            derivative=acb(0,-1 if lo>0 else 1)*acb(0,2*h).exp()/h.cos()
            rotations=(1,omega,omega.conjugate())
            vertices=[tuple(-(o*arm*z).real for o in rotations)+tuple(-(o*derivative*z).real for o in rotations)
                      for angle,z in angles]
            center=tuple(sum(v[i] for v in vertices)/len(vertices) for i in range(6))
            total=maximum=0
            for left,right in zip(vertices,vertices[1:]+vertices[:1],strict=True):
                leaves,depth=certify_triangle((center,left,right),matter,n,ix)
                total+=leaves; maximum=max(maximum,depth)
            rows.append([k,n,ix,total,maximum])
    return {"part":part,"case_indices":[start,end],"windows":len(rows),"rows":rows}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part",type=int,choices=range(1,31))
    print(json.dumps(scan(parser.parse_args().part),separators=(",",":")))
