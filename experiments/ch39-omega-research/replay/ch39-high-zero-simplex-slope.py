"""Certify the radial Wilson-angle slope for every mixture of prime clocks 2, 3, and 5."""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from runpy import run_path

from flint import acb,arb,ctx

HIGH=run_path(str(Path(__file__).with_name("ch39-high-zero-prime-gibbs.py")))
BASE=HIGH["BASE"]


def midpoint(a,b):
    return tuple((x+y)/2 for x,y in zip(a,b,strict=True))


def cover(vertices,matter):
    # Each vertex carries all three eigenvalue exponents and their normalized derivatives.
    target=arb(1)/1_000_000
    stack=[(vertices,0)]
    leaves=max_depth=0
    while stack:
        corners,depth=stack.pop()
        hull=[x.union(y).union(z) for x,y,z in zip(*corners,strict=True)]
        score=sum(m*hull[i].exp()*(matter-hull[i+3]-target) for i,m in enumerate((7,6,6)))
        if score > 0:
            leaves+=1
            max_depth=max(max_depth,depth)
            continue
        if depth==24:
            raise ArithmeticError(f"unresolved simplex at depth {depth}")
        a,b,c=corners
        ab,bc,ca=midpoint(a,b),midpoint(b,c),midpoint(c,a)
        stack.extend((t,depth+1) for t in [(a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)])
    return leaves,max_depth


def test_case(case):
    ctx.prec,ctx.threads=192,1
    k,n,j,windows=case
    g=acb.zeta_zero(n).imag
    phases=[acb(0,g*arb(p).log()).exp() for p in (2,3,5)]
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    rotations=(1,omega,omega.conjugate())
    rows=[]
    for ix,_ in windows:
        lo,hi=(arb(i)/BASE["D"] for i in BASE["WINDOWS"][ix])
        d=lo.union(hi)
        sig=1 if lo>0 else -1
        h=arb.pi()*d
        temp=arb(29)/(21 if ix in (0,3) else 15)
        matter=(arb("18.2125926048")-arb("0.0000010246"))*abs(d)*20_000_000/(2*arb.pi()*h.cos())
        arm=acb(2*h.sin()**2,-(2*h).sin())*20_000_000/temp
        prime_derivative=-sig*acb(0,1)*acb(0,2*h).exp()/h.cos()
        vertices=[]
        for z in phases:
            vertices.append(tuple(-(o*arm*z).real for o in rotations)
                           +tuple(-(o*prime_derivative*z).real for o in rotations))
        try:
            leaves,depth=cover(vertices,matter)
        except ArithmeticError as err:
            raise ArithmeticError(f"ordinal {n}, window {ix}") from err
        rows.append([k,n,ix,leaves,depth])
    return rows


def certify():
    from hashlib import sha256
    raw=HIGH["EVIDENCE"].read_bytes()
    BASE["require"](sha256(raw).hexdigest()==HIGH["EXPECTED_SHA"],"changed input")
    cases=[c for row in json.loads(raw)["segments"] for c in row["cases"]]
    with ProcessPoolExecutor(max_workers=6) as pool:
        rows=[r for block in pool.map(test_case,cases) for r in block]
    return {"covered_windows":len(rows),"leaves":sum(row[3] for row in rows),
            "maximum_depth":max(row[4] for row in rows),"most_subdivisions":max(rows,key=lambda row:row[3]),
            "strict_rational_slope_floor":"1/1000000"}


if __name__=="__main__":
    print(json.dumps(certify(),indent=2))
