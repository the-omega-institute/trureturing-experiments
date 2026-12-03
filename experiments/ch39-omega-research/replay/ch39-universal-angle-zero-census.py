"""Census every clock-admissible zero before height two billion over the full universal ground-angle band."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import acb,arb,ctx

HERE=Path(__file__).resolve().parent
CLOCK=run_path(str(HERE/"ch39-common-clock-height-two-billion.py"))
PARTS=60


def census(part):
    ctx.prec,ctx.threads=160,1
    limit=CLOCK["HEIGHT"]
    integer=CLOCK["integer"]
    params=json.loads((HERE/"ch39-universal-prime-angle-radial-gap.json").read_bytes())
    radius=arb(params["bound_ticks"])/params["ticks_per_turn"]
    cap,tol=arb(2)**-48,arb(1)/1024
    v,q=CLOCK["clocks"]()
    last=integer(((v+cap)*limit+radius).floor())
    if not (radius/(v-cap)<1 and integer(arb(1).zeta_nzeros())==0 and q*radius+tol<arb(1)/2):
        raise ArithmeticError("clock interval near origin")
    first_k=1+(part-1)*last//PARTS
    last_k=part*last//PARTS
    digest=sha256()
    rows=[]
    counts=[0,0]
    d=arb(0,radius)
    for k in CLOCK["windings"](first_k,last_k,q,tol,radius):
        j=integer((q*k+arb(1)/2).floor())
        wall=abs(q*(k-d)-j)
        if wall>tol:
            continue
        counts[0]+=1
        lo,hi=(k-radius)/(v+cap),(k+radius)/(v-cap)
        guard=arb(2)**-72
        low=(lo-guard).lower()
        high=(min(hi,arb(limit))+guard).upper()
        if low>limit:
            continue
        n0,n1=(integer(g.zeta_nzeros()) for g in (low,high))
        digest.update(f"{k} {n0} {n1}\n".encode())
        for n in range(n0+1,n1+1):
            g=acb.zeta_zero(n).imag
            if g>limit:
                continue
            if not g<=limit:
                raise ArithmeticError("height frontier")
            detune=abs((k-d)/g-v)
            if detune>cap:
                continue
            counts[1]+=1
            rows.append(dict(ordinal=n,winding=k,whole_ground_arc=bool(wall<tol and detune<cap)))
    return dict(part=part,first_winding=first_k,last_winding=last_k,retained=counts,
                digest=digest.hexdigest(),rows=rows)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("part",type=int,choices=range(1,PARTS+1))
    print(json.dumps(census(cli.parse_args().part)))
