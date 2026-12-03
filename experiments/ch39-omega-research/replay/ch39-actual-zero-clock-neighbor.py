"""Find the closest other actual zero to the reference in the finite-height two-clock window."""
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
from flint import arb, ctx

P, Q = -13177425, 97536874
HEIGHT, MAX_WINDING, ORDINAL = 1100000000, 72147929, 2852211511
TICKS = 2**40


def integer(x):
    n = x.unique_fmpz()
    assert n is not None
    return int(n)


def circular(x):
    return x - integer((x + arb(1)/2).floor())


def count_range(interval):
    ctx.prec = 128
    lower, upper = interval
    left = integer((arb(lower)/TICKS).zeta_nzeros())
    right = integer((arb(upper)/TICKS).zeta_nzeros())
    return left, right


def enumerate_ranges(a, b, u, d, radius):
    r = b/a
    center = Q*(d-r*u)
    width = Q*(1+abs(r))*radius + MAX_WINDING*abs(Q*r-P)
    low = integer((center-width).lower().floor())
    high = integer((center+width).upper().ceil())
    inverse = pow(P,-1,Q)
    intervals = set()
    for m in range(low,high+1):
        k = (m*inverse) % Q
        if k == Q-1:
            k = -1
        if not -1 <= k <= MAX_WINDING:
            continue
        # m = pk - ql. Each admissible winding has a unique second lift for this m.
        l = (P*k-m)//Q
        assert P*k-Q*l == m
        corners = [((k+u-radius)/a,(k+u+radius)/a),
                   ((l+d+radius)/b,(l+d-radius)/b)]  # b is negative.
        lower = max(x.lower() for x,_ in corners)
        upper = min(x.upper() for _,x in corners)
        if lower>upper or upper<0 or lower>HEIGHT:
            continue
        lo = integer((max(arb(0),lower)*TICKS).floor())-1
        hi = integer((min(arb(HEIGHT),upper)*TICKS).ceil())+1
        assert 0<lo<hi<HEIGHT*TICKS
        intervals.add((lo,hi))
    result = sorted(intervals)
    assert all(first[1]<second[0] for first,second in zip(result,result[1:]))
    return result


def real_height_limit(a,b):
    r = b/a
    k, l = 54887063, -7415351
    small, next_error = k*r-l, Q*r-P
    assert k*P-Q*l == -1 and small<0<next_error and abs(next_error)<abs(small)
    width = abs(small)/(1+abs(r))
    s = k+small/(1+abs(r))
    assert arb(1)/2<s<a*HEIGHT<Q-1
    return dict(winding_pair=[k,l],height_separation=(s/a).str(20),
                critical_per_clock_error_nanoturns=(width*10**9/2).str(18))


def certificate(source, workers):
    ctx.prec = 128
    record = json.loads(source.read_bytes())["actual_zeros"][str(ORDINAL)]["arithmetic"]
    assert record["strip_counts"] == [ORDINAL-1,ORDINAL]
    dyadics = [arb(str(m))*arb(2)**e for m,e in record["height_dyadics"]]
    h = dyadics[0].union(dyadics[1])
    theta = lambda j: (1-arb(j)/1734).acos()
    a = (theta(724)-theta(244))/(2*arb.pi())
    b = (theta(724)-theta(804))/(2*arb.pi())
    assert a>0 and b<0 and a*HEIGHT+1<MAX_WINDING<Q-2
    u = a*h-integer((a*h).floor())
    d = circular(b*h)
    rad = arb(2)/100000
    ranges = enumerate_ranges(a,b,u,d,rad)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        bounds = list(pool.map(count_range,ranges,chunksize=12))
    hits = []
    digest = sha256()
    for (lo,hi),(nleft,nright) in zip(ranges,bounds):
        digest.update(f"{lo} {hi} {nleft} {nright}\n".encode())
        for n in range(nleft+1,nright+1):
            x,y = lo,hi
            while y-x>1:
                m=(x+y)//2
                if integer((arb(m)/TICKS).zeta_nzeros())<n:
                    x=m
                else:
                    y=m
            height=(arb(x)/TICKS).union(arb(y)/TICKS)
            gaps = (abs(circular(a*height-u)), abs(circular(b*height-d)))
            dist = gaps[0].max(gaps[1])
            hits.append((n,dist,[x,y],gaps))
    tab = sorted(hits,key=lambda z:float(z[1].mid()))
    assert len(tab)>1 and tab[0][0]==ORDINAL
    closest = tab[1]
    assert closest[1]<rad and all(closest[1]<x[1] for x in tab[2:])
    return dict(reference=ORDINAL,maximum_height=HEIGHT,search_radius_turns="1/50000",
                candidate_height_intervals=len(ranges),range_count_sha256=digest.hexdigest(),
                continuous_height_comparison=real_height_limit(a,b),
                enclosing_tick_denominator=TICKS,
                candidates=[dict(ordinal=n,height_ticks=end,
                                 clock_distances_turns=[x.str(14) for x in gaps],
                                 max_clock_distance_turns=dist.str(14)) for n,dist,end,gaps in tab],
                nearest_other_ordinal=closest[0],critical_per_clock_error_nanoturns=(closest[1]*10**9/2).str(16))


if __name__ == "__main__":
    import argparse
    cli = argparse.ArgumentParser()
    cli.add_argument("--source",type=Path,default=Path(__file__).with_name("ch39-outer-actual-zero-exact-gauge.json"))
    cli.add_argument("--workers",type=int,default=4)
    args=cli.parse_args()
    print(json.dumps(certificate(args.source,args.workers),indent=2))
