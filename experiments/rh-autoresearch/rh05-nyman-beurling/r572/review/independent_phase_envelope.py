"""Independent exact finite checks for the sharp Bernoulli secant envelope.

Checks rational arithmetic, every joint seam on finite fixtures, width-cell
optimization, and actual odd-CF image intervals with their literal cutoff.
These data neither acquire original physical roots nor replace a universal proof.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json
import random
import sys

assert sys.version_info >= (3, 12)
COUNTS: Counter[str] = Counter()


def check(p: bool, name: str) -> None:
    assert p, name
    COUNTS[name] += 1


def fract(x: F) -> F:
    return x - x.numerator // x.denominator


def bern(x: F) -> F:
    s = fract(x)
    return s*s - s + F(1, 6)


def poly(k: int, x: F) -> F:
    return sum((bern(h*x)/(h*h) for h in range(1, k+1)), F())


def secant(k: int, v: F, width: F) -> F:
    return (poly(k, v+width)-poly(k, v))/width


def envelope(k: int, width: F) -> F:
    return sum((fract(h*width)*(1-fract(h*width))/(h*h)
                for h in range(1, k+1)), F())/width


def harmonic(k: int) -> F:
    return sum((F(1,h) for h in range(1,k+1)), F())


def dist_integer(x: F) -> F:
    s=fract(x)
    return min(s,1-s)


def check_signed_distance(k: int, v: F, width: F) -> None:
    m=envelope(k,width)
    ss=secant(k,v,width)
    left=F()
    right=F()
    for h in range(1,k+1):
        d=fract(h*width)
        s=fract(h*v)
        t=fract(h*(v+width))
        left+=min(d*s,(1-d)*(1-s))/(h*h)
        right+=min(d*(1-t),(1-d)*t)/(h*h)
    check(m+ss==2*left/width,'signed_left_exact_phase_distance')
    check(m-ss==2*right/width,'signed_right_exact_phase_distance')
    rho=dist_integer(width)
    lower=-m+2*rho*dist_integer(v)/width
    upper=m-2*rho*dist_integer(v+width)/width
    check(ss>=lower,'left_endpoint_distance_lower_bound')
    check(ss<=upper,'right_endpoint_distance_upper_bound')
    check(lower<=upper,'phase_distance_bounds_compatible')
    # Direct root-consumer substitution with positive C, arbitrary stage box.
    c=F(7,31)
    g=F(239,60)+F(289,8192)
    ilo,ihi=F(-13,7),F(17,11)
    refined_lo=ilo-c*m+2*c*rho*dist_integer(v)/width-g*c
    refined_hi=ihi+c*m-2*c*rho*dist_integer(v+width)/width-c
    check(refined_lo==ilo+c*lower-g*c,'root_consumer_lower_orientation')
    check(refined_hi==ihi+c*upper-c,'root_consumer_upper_orientation')
    check(refined_lo<=ilo+c*ss-g*c and ihi+c*ss-c<=refined_hi,
          'root_consumer_contains_exact_phase_interval')


def width_coeff(k: int, width: F) -> tuple[F, F]:
    floors = [(h*width).numerator // (h*width).denominator for h in range(1,k+1)]
    a = harmonic(k) + 2*sum((F(n,h) for h,n in enumerate(floors,1)), F())
    c = sum((F(n*(n+1),h*h) for h,n in enumerate(floors,1)), F())
    return a,c


def sqrt_bounds(x: F, precision: int = 24) -> tuple[F,F]:
    scale=10**precision
    floor=isqrt(x.numerator*scale*scale//x.denominator)
    lo=F(floor,scale)
    hi=F(floor+1,scale)
    check(lo*lo<=x<hi*hi,'rational_sqrt_bounds')
    return lo,hi


def phase_seams(k: int, width: F) -> list[F]:
    seams={F(0),F(1)}
    for h in range(1,k+1):
        for n in range(h):
            seams.add(F(n,h))
            seams.add(fract(F(n,h)-width))
    return sorted(seams)


def check_phase_case(k: int, width: F) -> None:
    m=envelope(k,width)
    check(secant(k,F(0),width)==-m,'simultaneous_negative_extremum')
    check(secant(k,-width,width)==m,'simultaneous_positive_extremum')
    ss=phase_seams(k,width)
    vals=[secant(k,s,width) for s in ss]
    for v in ss:
        check_signed_distance(k,v,width)
    check(min(vals)==-m and max(vals)==m,'all_joint_seams_exact_range')
    for j,(lo,hi) in enumerate(zip(ss,ss[1:])):
        mid=(lo+hi)/2
        val=secant(k,mid,width)
        check_signed_distance(k,mid,width)
        check(val==(vals[j]+vals[j+1])/2,'joint_seam_cell_affine')
        check(-m<=val<=m,'joint_seam_midpoint_enclosure')
        if width.denominator!=1:
            check((val==-m)==(fract(mid)==0),'unique_minimum_at_midpoint')
            check((val==m)==(fract(mid+width)==0),'unique_maximum_at_midpoint')
    if width.denominator!=1:
        for s,val in zip(ss,vals):
            check((val==-m)==(fract(s)==0),'unique_minimum_at_seams')
            check((val==m)==(fract(s+width)==0),'unique_maximum_at_seams')


def check_width_box(k: int, lo: F, hi: F) -> dict[str,str|int]:
    seams={lo,hi}
    for h in range(1,k+1):
        low=(h*lo).numerator//(h*lo).denominator
        high=(h*hi).numerator//(h*hi).denominator
        seams.update(F(n,h) for n in range(low,high+1) if lo<F(n,h)<hi)
    ss=sorted(seams)
    lower=min(envelope(k,s) for s in ss)
    upper=max(envelope(k,s) for s in ss)
    stationary=0
    for a,b in zip(ss,ss[1:]):
        mid=(a+b)/2
        aa,cc=width_coeff(k,mid)
        for j in range(9):
            w=a+(b-a)*F(j,8)
            check(envelope(k,w)==aa-k*w-cc/w,'seam_width_formula_including_boundaries')
            check(envelope(k,w)>=min(envelope(k,a),envelope(k,b)),
                  'concave_width_cell_minimum')
        if cc>=k*a*a and cc<=k*b*b:
            stationary+=1
            rlo,rhi=sqrt_bounds(k*cc)
            # Exact algebraic candidate aa-2sqrt(k*cc) enclosed rationally.
            candidate_lo,candidate_hi=aa-2*rhi,aa-2*rlo
            upper=max(upper,candidate_hi)
            check(candidate_hi>=envelope(k,a) and candidate_hi>=envelope(k,b),
                  'stationary_dominates_cell_ends')
            check(candidate_hi-candidate_lo<=F(2,10**24),'stationary_value_radius')
        for j in range(9):
            w=a+(b-a)*F(j,8)
            if cc<k*a*a:
                check(envelope(k,w)<=envelope(k,a),'decreasing_cell_maximum')
            elif cc>k*b*b:
                check(envelope(k,w)<=envelope(k,b),'increasing_cell_maximum')
    for j in range(101):
        w=lo+(hi-lo)*F(j,100)
        check(lower<=envelope(k,w)<=upper,'complete_width_box_enclosure')
    return {'K':k,'lo':str(lo),'hi':str(hi),'lower':str(lower),'upper':str(upper),
            'seam_count':len(ss),'stationary_cells':stationary}


def convergents(ds: list[int]) -> tuple[int,int,int,int]:
    pm2,pm1=1,0
    qm2,qm1=0,1
    for a in ds:
        pm2,pm1=pm1,a*pm1+pm2
        qm2,qm1=qm1,a*qm1+qm2
    return pm1,qm1,pm2,qm2


def cf_fixture(ds: list[int], v: F, width: F, k: int) -> None:
    p,q,pp,qp=convergents(ds)
    w=v+width
    y=F(p*v+pp,q*v+qp)
    z=F(p*w+pp,q*w+qp)
    delta=z-y
    n=(1/(2*delta)).__ceil__()
    check(len(ds)%2==1 and q>=32 and y<z<F(p,q),'actual_odd_cf_interval')
    check(delta==width/((q*v+qp)*(q*w+qp)),'actual_cf_gap_formula')
    check(F(1,2)<=n*delta<F(1,2)+delta,'literal_original_cutoff')
    check(k<=F(n,q*w+qp),'literal_full_head_active')
    m=envelope(k,width)
    check(-m<=secant(k,v,width)<=m,'cf_interval_joint_envelope')
    # At each sample the nested floors use that same literal N.
    for j in range(1,8):
        t=y+delta*F(j,8)
        x=t
        nn=n
        for a in ds:
            check((1/x).__floor__()==a,'actual_nested_cf_digits')
            nn=(nn*x).__floor__()
            check(nn>=1,'actual_prefix_reached')
            x=fract(1/x)


def main() -> None:
    rng=random.Random(57212010)
    cases=[]
    for k in (1,2,3,4,8,12):
        for width in (F(1,32),F(1,7),F(1,2),F(2,3),F(1),F(3,2),F(7,3)):
            cases.append((k,width))
    cases.extend((rng.randrange(1,13),F(rng.randrange(1,150),rng.randrange(1,31)))
                 for _ in range(30))
    for k,width in cases:
        check_phase_case(k,width)
        m=envelope(k,width)
        check(envelope(k,width+1)==m*width/(width+1),'periodic_numerator_scaling')
        check(envelope(k,1/width if width else 1)>=0,'nonnegative_envelope')
        check(m<=harmonic(k),'lipschitz_harmonic_bound')
        check(m<=sum((F(1,4*h*h) for h in range(1,k+1)),F())/width,
              'range_bound')
        for h in range(1,k+1):
            d=fract(h*width)
            for vv in (F(0),-width,F(13,29),F(-97,31)):
                diff=bern(h*(vv+width))-bern(h*vv)
                check(-d*(1-d)<=diff<=d*(1-d),'individual_shift_polynomial_bound')
        tail=envelope(2*k,width)-m
        check(0<=tail<=F(1,4*k*width),'finite_extension_tail_majorant')
    for k in range(1,41):
        check(envelope(k,F(1,2))==sum((F(1,2*h*h) for h in range(1,k+1) if h%2),F()),
              'half_integer_exact_formula')
        check(envelope(k,F(1,2*k))==harmonic(k)-F(1,2),'small_width_exact_formula')
        check(envelope(k,F(3))==0,'integer_width_zero')
    boxes=[check_width_box(k,a,b) for k,a,b in
           [(1,F(1,10),F(5,2)),(4,F(1,20),F(9,4)),(8,F(3,7),F(8,5)),
            (12,F(13,16),F(9,8)),(6,F(1000,1),F(1001,1))]]
    fixtures=0
    for ds in ([33],[2,1,10],[1,1,1,1,7],[4,3,2,1,7]):
        for width in (F(1,17),F(1,2),F(2,3),F(3,2)):
            for v in (F(32),F(32)-width,F(1500,37)):
                cf_fixture(list(ds),v,width,8)
                fixtures+=1
    result={'scope':'Independent exact finite checks, no Lean or original physical root acquisition',
            'source_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
            'phase_fixtures':len(cases),'actual_cf_fixtures':fixtures,
            'width_boxes':boxes,'assertions':dict(sorted(COUNTS.items())),
            'total_assertions':sum(COUNTS.values()),
            'universal_proof_status':'written derivation reviewed separately; finite checks are supporting controls'}
    out=Path(__file__).with_suffix('.json')
    out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'output':str(out),'phase_fixtures':len(cases),'cf_fixtures':fixtures,
                      'assertions':sum(COUNTS.values())},sort_keys=True))


if __name__=='__main__':
    main()
