"""Independent exact finite review of a uniform rotation-block/Abel supplier.

Finite diagnostics only; not Lean or a universal analytic proof.
"""
from collections import Counter
from fractions import Fraction as Q
import hashlib
import json
from math import gcd
from pathlib import Path
import random
import sys

assert sys.version_info >= (3,12)
HERE=Path(__file__).resolve().parent
counts=Counter()

def ck(x,label):
    assert x,label
    counts[label]+=1

def floor(x):return x.numerator//x.denominator

def fr(x):return x-floor(x)

def psi(x):return 2*fr(x)-1

def b2(x):
    f=fr(x)
    return f*f-f+Q(1,6)

def harmonic(n):return sum((Q(1,j) for j in range(1,n+1)),Q())

def block_control(a,d,eps):
    v=Q(a,d)+eps
    bound=1+d*(d-1)*abs(eps)
    # The block sum as a function of theta is affine with positive slope
    # between these exact seams, and jumps down by twice their multiplicity.
    # Check both sides of every seam, and interior points of every cell.
    seams=sorted({Q(0),Q(1)}|{fr(-h*v) for h in range(1,d+1)})
    for theta in seams[:-1]:
        val=sum((psi(theta+h*v) for h in range(1,d+1)),Q())
        multiplicity=sum(fr(theta+h*v)==0 for h in range(1,d+1))
        ck(abs(val)<=bound,'exact_right_seam_block')
        ck(abs(val+2*multiplicity)<=bound,'exact_left_seam_limit_block')
    for left,right in zip(seams,seams[1:]):
        theta=(left+right)/2
        val=sum((psi(theta+h*v) for h in range(1,d+1)),Q())
        ck(abs(val)<=bound,'exact_block_cell_midpoint')
    return v,bound

def main():
    for d in range(1,20):
        for a in range(d):
            if gcd(a,d)!=1:continue
            for num,den in [(0,1),(1,2),(-1,2),(9,10),(-9,10),(999,1000),(-999,1000)]:
                eps=Q(num,den*d*d)
                v,bound=block_control(a,d,eps)
                ck(bound<2,'strict_block_constant')
    rng=random.Random(574_193)
    for _ in range(4000):
        d=rng.randrange(1,50)
        a=rng.randrange(-100,101)
        if gcd(a,d)!=1:continue
        eps=Q(rng.randrange(-999,1000),1000*d*d)
        v=Q(a,d)+eps
        bound=1+d*(d-1)*abs(eps)
        k=rng.randrange(1,150)
        m=k+rng.randrange(1,160)
        tail=sum((psi(h*v)/h for h in range(k+1,m+1)),Q())
        radius=bound/d*(harmonic(m)-harmonic(k))+Q(d-1,k+1)
        ck(abs(tail)<=radius,'exact_harmonic_tail')
        n=m-k
        pref=sum((psi(h*v) for h in range(k+1,m+1)),Q())
        ck(abs(pref)<=bound*(n//d)+(n%d),'exact_shifted_prefix_block_partition')
        theta=Q(rng.randrange(-1000,1000),rng.randrange(1,100))
        raw=sum((psi(theta+h*v) for h in range(1,d+1)),Q())
        ck(abs(raw)<=bound,'arbitrary_shift_block')
    # Strictly smaller than q=2 is only q=1. q=1 happens to give 1/6,
    # already a counterexample unless caller requires q>=2. q=2 is minimal
    # in the denominator>=2 domain, with c=1,N=0.
    weighted=[(q,1,0,sum((h*b2(Q(-h,q)) for h in range(1,q+1)),Q())) for q in (1,2,4)]
    for q,c,n,val in weighted:
        ck(val!=Q(1,12),'weighted_period_claim_refuted')
        ck(val==Q(q+1,12),'zero_shift_correct_weighted_value')
    shifted=sum((h*b2(Q(1-3*h,4)) for h in range(1,5)),Q())
    ck(shifted==Q(7,24),'phase_shift_weighted_counterexample')
    # Coupled literal-cutoff geometry, with denominator parameter never
    # confused with rotation-grid denominator. Compare tail pointwise to
    # the common uniform M bound at all tested v, including cutoff seams.
    geom=0
    for q,up in [(3,Q(1,3)),(7,Q(2,7))]:
      for d,a in [(1,17),(3,5),(8,3)]:
       rad=Q(1,8*d*d)
       vlo=Q(a,d)-rad
       vhi=Q(a,d)+rad
       mass=(1/(vlo+up)**2-1/(vhi+up)**2)/2
       delta=(1/(vlo+up)-1/(vhi+up))/q**2
       n=floor(1/(2*delta))+1
       if 1/(2*delta)==floor(1/(2*delta)):n-=1
       ck(Q(1,2)<=n*delta<Q(1,2)+delta,'literal_original_cutoff')
       maximum=floor(Q(n,q)/(vlo+up))
       minimum=floor(Q(n,q)/(vhi+up))
       k=min(7,minimum)
       if k<1:continue
       block=1+d*(d-1)*rad
       uniform=block/d*(harmonic(maximum)-harmonic(k))+Q(d-1,k+1)
       tests={vlo,vhi,(vlo+vhi)/2}
       for h in range(minimum+1,maximum+1):
        seam=Q(n,q*h)-up
        if vlo<=seam<=vhi:tests.add(seam)
       for v in tests:
        active=floor(Q(n,q)/(v+up))
        tail=sum((psi(h*v)/h for h in range(k+1,active+1)),Q())
        ck(abs(tail)<=uniform,'uniform_actual_moving_cutoff_harmonic_bound')
        geom+=1
       ck(mass>0 and delta>0,'positive_original_weight_mass')
    out={'scope':'independent finite exact review; not Lean or original-root exclusion',
         'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'assertions':dict(counts),'total_assertions':sum(counts.values()),
         'minimal_q_ge_2_weighted_counterexample':{'q':2,'c':1,'N':0,'value':'1/4','claimed':'1/12'},
         'shifted_weighted_counterexample':{'q':4,'c':3,'N':1,'value':str(shifted)},
         'moving_cutoff_points':geom}
    (HERE/'independent_tail.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out))

if __name__=='__main__':main()
