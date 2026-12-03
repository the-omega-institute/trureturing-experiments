"""Isolate actual zeta-zero aliases of five raw shell readings in disjoint height strips."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from flint import acb,arb,ctx
import json

HERE=Path(__file__).resolve().parent
prior=run_path(str(HERE/"ch39-raw-moment-zero-id.py"))
clock=prior["search"]
native=prior["native"]
integer=clock["integer"]
limit_start=1_100_000_000
width=250_000_000
limit_end=300_000_000_000
parts=(limit_end-limit_start+width-1)//width


def scan_range(part,source,left,right):
    assert 0 < left < right
    ctx.prec,ctx.threads=160,1
    target=arb(2)/100000
    radius=arb(1)/20000
    record=json.loads(source.read_bytes())["actual_zeros"]["2852211511"]["arithmetic"]
    lo,hi=(arb(str(m))*arb(2)**e for m,e in record["height_dyadics"])
    H=lo.union(hi)
    pi2=2*arb.pi()
    theta=lambda n:(1-arb(n)/1734).acos()
    a=(theta(724)-theta(244))/pi2
    b=(theta(724)-theta(804))/pi2
    u=clock["circular"](a*H)
    d=clock["circular"](b*H)
    U,D=acb(0,pi2*u).exp(),acb(0,pi2*d).exp()
    C=native["coefficients"](arb(0),arb(0))
    rows=[(c[0]*U,c[1]*U*D.conjugate(),c[2]*D) for c in C.values()]
    def distance(hh):
        du=clock["circular"](a*hh-u)
        dd=clock["circular"](b*hh-d)
        z1,z2,z3=[acb(0,pi2*x).exp()-1 for x in (du,du-dd,dd)]
        delta=[2*abs((v*z1+w*z2+y*z3).real) for v,w,y in rows]
        result=delta[0]
        for val in delta[1:]:result=result.max(val)
        return result
    P,Q=clock["P"],clock["Q"]
    ratio=b/a
    first=integer((a*left-u-radius).lower().floor())
    last=integer((a*right-u+radius).upper().ceil())
    assert last-first<Q
    krange=arb(first).union(arb(last))
    middle=Q*(d-ratio*u)+(P-Q*ratio)*krange
    span=Q*(1+abs(ratio))*radius
    small=integer((middle-span).lower().floor())
    large=integer((middle+span).upper().ceil())
    inv=pow(P,-1,Q)
    intervals=[]
    grid=2**52
    for residue in range(small,large+1):
        k=first+(residue*inv-first)%Q
        if k>last:continue
        j=(P*k-residue)//Q
        assert P*k-Q*j==residue
        lower=max(((k+u-radius)/a).lower(),((j+d+radius)/b).lower(),arb(left))
        upper=min(((k+u+radius)/a).upper(),((j+d-radius)/b).upper(),arb(right))
        if upper<lower:continue
        x=integer((lower*grid).floor())-1;y=integer((upper*grid).ceil())+1
        if distance((arb(x)/grid).union(arb(y)/grid))>target:continue
        intervals.append((x,y))
    intervals.sort()
    assert all(l[1]<r[0] for l,r in zip(intervals,intervals[1:]))
    evidence=sha256()
    hits=[]
    for x,y in intervals:
        n1=integer((arb(x)/grid).zeta_nzeros());n2=integer((arb(y)/grid).zeta_nzeros())
        evidence.update(f"{x} {y} {n1} {n2}\n".encode())
        for n in range(n1+1,n2+1):
            lo,hi=x,y
            while hi-lo>1:
                mid=(lo+hi)//2
                if integer((arb(mid)/grid).zeta_nzeros())<n:lo=mid
                else:hi=mid
            gamma=(arb(lo)/grid).union(arb(hi)/grid)
            if gamma<left or gamma>right:continue
            assert left<gamma<right
            dist=distance(gamma)
            if dist>target:continue
            assert dist<target
            hits.append(dict(ordinal=n,dyadic_height=[lo,hi,-52],raw_distance=dist.str(18),
                             difference_nanoturns=(clock["circular"](b*gamma)*10**9).str(18),
                             prime_two_turns=clock["circular"](arb(2).log()*gamma/pi2).str(18)))
    return dict(part=part,height=[left,right],counted_height_windows=len(intervals),trace=evidence.hexdigest(),hits=hits)


def scan(part,source):
    assert 0<=part<parts
    left=limit_start+part*width
    return scan_range(part,source,left,min(limit_end,left+width))


def reference_replay(source):
    ref=scan_range(0,source,1001884150,1001884151)
    assert [item["ordinal"] for item in ref["hits"]]==[2852211511]
    first_high=scan_range(1,source,3_000_000_000,3_000_000_001)
    return dict(reference_window=ref,window_above_first_modular_wrap=first_high,
                coverage_planned=[limit_start,limit_end],total_strips=parts)


if __name__=="__main__":
    parser=ArgumentParser();selector=parser.add_mutually_exclusive_group(required=True);selector.add_argument("--part",type=int);selector.add_argument("--reference-replay",action="store_true")
    parser.add_argument("--source",type=Path,default=HERE/"ch39-outer-actual-zero-exact-gauge.json")
    args=parser.parse_args();print(json.dumps(reference_replay(args.source) if args.reference_replay else scan(args.part,args.source),indent=2))
