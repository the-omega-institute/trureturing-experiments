"""Independent directed arithmetic for the marked trace bound."""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt

from canonical import root_ceiling, root_floor

SCALE = 10**12
RADII = tuple(1+Q(n,1000) for n in (4,8,14,24,40))
ALPHAS = tuple(Q(n,80) for n in (1,2,4,8))
M0 = Q(1429,500)


def root(x):
    assert 0 <= x <= 1
    n = isqrt((x*SCALE*SCALE)//1)
    value = Q(n,SCALE)
    assert value**2 <= x < Q(n+1,SCALE)**2
    return value


def marked_floor(lo,hi,zl,zh,fl,fh,u,cap,previous):
    trace_max = M0-lo+zh
    trace_min = M0-hi+zl
    assert 2 < trace_min <= trace_max < 3
    assert 0 <= fl <= fh < 1 and 0 < cap < 1
    assert 54-20*3+3*trace_min > 0 and Q(2,5)*(trace_max-2) < 10-3*M0
    mass_lower = (4*(M0-1)+2+(trace_max-2)**2/5-Q(5,8)*hi**2
                  -7*M0**2+40*M0-60+(10-3*M0)*(M0-trace_max))/4
    third = trace_min-2-u-fh
    q = min(u,third)
    assert 0 <= q < 1-cap
    tail = (u,max(fl,third),fl)
    roots = tuple(root(x) for x in tail)
    affine = []
    for x,r in zip(tail,roots,strict=True):
        candidates = [(1-r+(1-x)*alpha/2,Q(1,2)+1/(4*alpha)) for alpha in ALPHAS]
        candidates.append((Q(1),Q(0)))
        affine.append(min(candidates,key=lambda p:p[0]+p[1]/100))
    result = previous
    for s in RADII:
        square = s*s
        theta_base = 4/(s*(s+1))
        theta_delta = 2/(s*(square-1)*(1+root(1-cap)))
        for size in (3,2):
            for J in combinations(range(3),size):
                roots_J = tuple(roots[j] for j in J)
                h = 2*(min(roots_J) if size==3 else sum(roots_J))/s
                top_weight = square-1+cap
                increment = 1-cap-q
                assert top_weight > 0 and increment > 0
                mass_weight = top_weight+increment*(1-h/(4*(1+h)))
                C,D = mass_weight*theta_base,mass_weight*theta_delta
                for j,x in enumerate(tail):
                    c = q if j in J else 1-cap
                    weight = max(c-x,Q(0))/(square-x)
                    C += weight*affine[j][0]
                    D += weight*affine[j][1]
                assert D > 0
                result = max(result,(mass_lower-C)/D)
    return result


def phase_deficit(lo, hi, zl, zh, fl, fh, u, top_cap):
    m = Q(1429, 500)
    tlo, thi = m-hi+zl, m-lo+zh
    qlo = min(u, tlo-2-u-fh)
    qhi = min(u, thi-2-u-fl)
    assert 2 < tlo <= thi < 3 and 0 <= qlo <= qhi < 1
    assert Q(2,5)*(thi-2) < 10-3*m and 54-60+3*tlo > 0
    assert 0 <= fl <= fh < 1 and 0 < top_cap < 1
    L = m-1+(2+(thi-2)**2/5-Q(5,8)*hi*hi-7*m*m+40*m-60+(10-3*m)*(m-thi))/4
    root_lo, root_hi = root_floor(fl), root_ceiling(fh)
    best = Q(0)
    for s in map(Q, ('1.005','1.01','1.015','1.02','1.025','1.03')):
        S = s*s
        base = 4*(S-qlo)/(s*(s+1))
        slope = 2*(S-qlo)/(s*(S-1)*(2-top_cap))
        fifth_weight = max(Q(0),qhi-fl)/(S-fl)
        best = max(best, (L-base-fifth_weight)/slope)
        for a in map(Q, ('.015','.03','.05')):
            fifth_base = 1-root_lo+(1-fl)*a/2
            fifth_slope = root_hi/2+1/(4*a)
            best = max(best, (L-base-fifth_weight*fifth_base)/(slope+fifth_weight*fifth_slope))
    return best


ORIENTED_RADII = tuple(map(Q, ('1.004','1.008','1.014','1.024','1.04')))
POLARIZATIONS = tuple(map(Q, ('.0125','.025','.05','.10')))
REFERENCE = tuple(map(Q, ('.35','.45')))


def incidence_deficit(lo, hi, zl, zh, fl, fh, u, d):
    m = Q(1429,500)
    tlo, thi = m-hi+zl, m-lo+zh
    assert 2 < tlo <= thi < 3 and Q(2,5)*(thi-2) < 10-3*m
    assert 54-60+3*tlo > 0
    L = m-1+(2+(thi-2)**2/5-Q(5,8)*hi**2-7*m*m+40*m-60+(10-3*m)*(m-thi))/4
    rlo = max(fl,tlo-2-u-fh)
    assert 0 <= fl <= rlo <= 1 and max(rlo,u) <= 1-d
    low = (u,rlo,fl)
    roots = tuple(root_floor(x) for x in low)
    best = Q(0)
    for s in ORIENTED_RADII:
        S = s*s
        for q in (u,rlo,*REFERENCE):
            assert q <= 1-d
            weights = tuple(max(Q(0),(q-x)/(S-x)) for x in low)
            base = 4*(S-q)/(s*(s+1))
            slope = 2*(S-q)/(s*(S-1)*(2-d))
            for a in POLARIZATIONS:
                E = sum(w*min(Q(1),1-root+(1-x)*a/2) for w,root,x in zip(weights,roots,low))
                # At x >= x_min and delta <= d, E_j is decreasing in sqrt(x).
                C = sum(weights)*(Q(1,2)+1/(4*a))
                best=max(best,(L-base-E)/(slope+C))
    return best


def inherited_floor(*args):
    return max(phase_deficit(*args), incidence_deficit(*args))


def trace_floor(*args):
    return marked_floor(*args, inherited_floor(*args))
