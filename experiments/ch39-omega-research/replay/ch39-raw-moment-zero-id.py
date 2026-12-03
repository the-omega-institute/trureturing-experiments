"""Isolate the nearest actual zero in the five raw cubic moment coordinates."""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path
from runpy import run_path
from hashlib import sha256
import json
from flint import acb,arb,ctx

HERE=Path(__file__).resolve().parent
native=run_path(str(HERE/"ch39-shell-clock-transfer-map.py"))
search=run_path(str(HERE/"ch39-actual-zero-clock-neighbor.py"))
ball=lambda n: arb(n.numerator)/n.denominator
TICKS=search["TICKS"]
R=Fraction(6,100000)
PHASE_RADIUS=Fraction(1,20000)


def certificate(source,workers):
    ctx.prec=128
    record=json.loads(source.read_bytes())["actual_zeros"]["2852211511"]["arithmetic"]
    h0,h1=[arb(str(m))*arb(2)**e for m,e in record["height_dyadics"]]
    href=h0.union(h1)
    angle=lambda j:(1-arb(j)/1734).acos()
    a=(angle(724)-angle(244))/(2*arb.pi())
    b=(angle(724)-angle(804))/(2*arb.pi())
    u=a*href-search["integer"]((a*href).floor())
    d=search["circular"](b*href)
    turn=2*arb.pi()
    phase=lambda x: acb(0,turn*x).exp()
    U,D=phase(u),phase(d)
    C=native["coefficients"](arb(0),arb(0))
    coeff=[(c[0]*U,c[1]*U*D.conjugate(),c[2]*D) for c in C.values()]
    def readings(du,dd):
        zu,zv,zd=phase(du)-1,phase(du-dd)-1,phase(dd)-1
        return [2*(p*zu+q*zv+r*zd).real for p,q,r in coeff]
    radius=ball(R)
    def excludes(dp,dq):
        return any(abs(f)>radius for f in readings(dp,dq))
    def cover(l,h,j,k):
        if -PHASE_RADIUS<=l and h<=PHASE_RADIUS and -PHASE_RADIUS<=j and k<=PHASE_RADIUS:return 1
        p=ball(l).union(ball(h));q=ball(j).union(ball(k))
        if excludes(p,q):return 1
        # Split exactly at the desired inside/outside boundary near the retained rectangle.
        x=(h+l)/2;y=(k+j)/2
        assert max(h-l,k-j)>Fraction(1,2**40),(l,h,j,k)
        if h-l>=k-j:return cover(l,x,j,k)+cover(x,h,j,k)
        return cover(l,h,j,y)+cover(l,h,y,k)
    half=Fraction(1,2)
    leaves=cover(-half,half,-half,half)
    ranges=search["enumerate_ranges"](a,b,u,d,ball(PHASE_RADIUS))
    keep=[]
    for lo,hi in ranges:
        H=(arb(lo)/TICKS).union(arb(hi)/TICKS)
        du=search["circular"](a*H-u)
        dd=search["circular"](b*H-d)
        if not excludes(du,dd):keep.append((lo,hi))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        counts=list(pool.map(search_count,keep,chunksize=10))
    hits=[]
    digest=sha256()
    for (lo,hi),(n0,n1) in zip(keep,counts):
        digest.update(f"{lo} {hi} {n0} {n1}\n".encode())
        for n in range(n0+1,n1+1):
            x,y=lo,hi
            while y-x>1:
                z=(x+y)//2
                if search["integer"]((arb(z)/TICKS).zeta_nzeros())<n:x=z
                else:y=z
            H=(arb(x)/TICKS).union(arb(y)/TICKS)
            moments=readings(search["circular"](a*H-u),search["circular"](b*H-d))
            norm=abs(moments[0])
            for v in moments[1:]:norm=norm.max(abs(v))
            hits.append((norm,n,[x,y]))
    hits.sort(key=lambda row:float(row[0].mid()))
    assert hits[0][1]==2852211511 and hits[1][0]<radius
    assert all(hits[1][0]<v[0] for v in hits[2:])
    rad=hits[1][0]/2
    return dict(ordinal=2852211511,height_upper=search["HEIGHT"],native_five_sites=list(C),
                torus_cover_leaves=leaves,raw_search_radius=str(R),retained_phase_radius=str(PHASE_RADIUS),
                winding_intervals=len(ranges),counted_intervals=len(keep),count_digest=digest.hexdigest(),
                nearest_raw_moment_neighbor=hits[1][1],critical_error_lower=rad.lower().str(16),
                critical_error_upper=rad.upper().str(16),tick_denominator=TICKS,
                zero_intervals=[dict(ordinal=n,height_ticks=ticks,raw_distance=v.str(12)) for v,n,ticks in hits])

def search_count(interval):
    return search["count_range"](interval)

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--source",type=Path,default=HERE/"ch39-outer-actual-zero-exact-gauge.json")
    p.add_argument("--workers",type=int,default=4)
    arg=p.parse_args();print(json.dumps(certificate(arg.source,arg.workers),indent=2))
