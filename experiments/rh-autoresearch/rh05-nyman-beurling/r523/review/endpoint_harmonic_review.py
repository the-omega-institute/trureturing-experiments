"""Independent finite checks for the original-source endpoint certificate.

Exact identities and supporting bounds only; not Lean acceptance and not an
acquisition of an original physical root or infinite endpoint harmonic sum.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import gcd
import json
import sys
import sympy as s

assert sys.version_info >= (3, 12)
checks = 0

def ck(p):
    global checks
    assert p
    checks += 1

def frac(x):
    return x - x.numerator // x.denominator

def b2(x):
    x = frac(x)
    return x*x-x+Q(1,6)

def harmonic(n):
    return sum((Q(1,k) for k in range(1,n+1)), Q(0))

def head(x,n):
    return sum(((2*frac(k*x)-1)/k for k in range(1,n+1)),Q(0))

def source(x,n):
    return sum((b2(k*x)/(k*k) for k in range(1,n+1)),Q(0))

def crossing(x,z,n):
    delta = z-x
    total = Q(0)
    for k in range(1,n+1):
        a=(k*x).numerator//(k*x).denominator
        b=(k*z).numerator//(k*z).denominator
        count=b-a
        total += 2*(count*z/k-Q(count*(2*a+count+1),2*k*k))/delta
    return total

# Full endpoint formula includes integer endpoints and multiple crossings.
fixtures = 0
for den in (1,2,3,5,7,13,31):
    for num in range(-2,den+3):
        x=Q(num,den)
        for delta in (Q(1,2),Q(1,7),Q(1,32),Q(1,1000)):
            z=x+delta
            for n in (1,2,5,13,32):
                c=crossing(x,z,n)
                ck(c>=0)
                ck((source(z,n)-source(x,n))/delta==head(x,n)+n*delta-c)
                fixtures += 1

# Periodic B2 has range width 1/4 and is globally 1-Lipschitz. These
# exact fixtures test the two simultaneous bounds behind the complete tail.
for den in (1,2,3,5,7,13):
    for num in range(0,den+1):
        x=Q(num,den)
        for delta in (Q(1,2),Q(1,8),Q(1,1000)):
            for n in (1,2,3,7,31,100):
                diff=abs(b2(n*(x+delta))-b2(n*x))
                ck(diff<=n*delta)
                ck(diff<=Q(1,4))

# At physical pair scale delta<=2/Y<=1/32 and N=ceil(1/(2 delta)),
# a=N delta belongs to [1/2,17/32] and a+1/(4a)<=545/544.
for j in range(1,1001):
    delta=Q(j,32000)
    n=-(Q(1,2*delta)).numerator//(Q(1,2*delta)).denominator
    n=-n
    a=n*delta
    ck(Q(1,2)<=a<=Q(17,32))
    ck(a+1/(4*a)<=Q(545,544))

a=s.symbols('a',positive=True)
ck(s.factor(s.diff(a+1/(4*a),a))==(2*a-1)*(2*a+1)/(4*a*a))
ck(Q(17,32)+Q(8,17)==Q(545,544))
# 13 + derivative correction + cutoff correction is less than 15 for Y>=64.
ck(13+Q(3,63)+Q(545,544)<15)
# Kosc derivative: |K|<=29M/27 and each full tail remains present.
ck(Q(29,27)+2+1==Q(110,27))
ck(Q(110,27)*Q(1,36)*2==Q(55,243))
ck(Q(55,243)*10<3)  # pi^2<10

# Rational endpoint: rearrangement applies to DISTINCT residues, not merely
# arbitrary bounded summands. Full periods have signed sum -1.
rat_cases = 0
for q in range(1,81):
    for p in range(q):
        if gcd(p,q)!=1:
            continue
        aa=[2*frac(Q(p*n,q))-1 for n in range(1,q+1)]
        ck(sum(aa,Q(0))==-1)
        m=q//2
        cap=harmonic(m)-Q(2*m,q)
        prefix=Q(0)
        hh=Q(0)
        for n,av in enumerate(aa,1):
            prefix += av
            hh += av/n
            ck(hh<=harmonic(n)-Q(2*n,q))
            ck(prefix<=Q(n*(q-n-1),q))
            ck(hh<=cap)
        ck(hh<=harmonic(q)-2)
        # Abel endpoint+partial sums are tested on several whole periods.
        tail=Q(0)
        partial=Q(0)
        ext_full=sum(((1-Q(2*n,q))/n for n in range(1,q+1)),Q(0))
        ck(hh<=ext_full)
        for n in range(q+1,4*q+1):
            av=aa[(n-1)%q]
            tail += av/n
            partial += av
            ext_full += (1-Q(2*((n-1)%q+1),q))/n
            ck(partial<=Q(q,4))
            ck(tail<=Q(q,4*(q+1)))
            ck(hh+tail<=ext_full)
            ck(hh+tail<=cap)
        if q>=2 and p==q-1:
            ck(head(Q(p,q),m)==cap)
            for j in range(3):
                peak0=head(Q(p,q),j*q+m)
                peak1=head(Q(p,q),(j+1)*q+m)
                ck(peak1-peak0<=-Q(1,(j+1)*q))
        rat_cases += 1

# The continuous rearrangement envelope H_n<=log n+1 implies the bound
# log(q)-log(2); its scalar maximum occurs exactly at n/q=1/2.
u=s.symbols('u',positive=True)
ck(s.diff(s.log(u)+1-2*u,u)==1/u-2)
ck(s.diff(s.log(u)+1-2*u,u,2)==-1/u**2)
ck(s.simplify((s.log(u)+1-2*u).subs(u,Q(1,2))+s.log(2))==0)

out={
  'checks':checks,
  'finite_endpoint_fixtures':fixtures,
  'reduced_rational_fixtures':rat_cases,
  'status':'supporting_exact_checks_passed',
  'physical_derivative_debit':'55*pi^2/(243*(Y-1)) < 3/(Y-1)',
  'complete_source_tail_normalized':'sum_(n>N) min(1/n,1/(4*delta*n^2)) < 1/(4*N*delta)',
  'physical_cutoff_cost':'N*delta + 1/(4*N*delta) <= 545/544',
  'rational_harmonic_consequence':'H_N^+(p/q) <= log(q), all reduced p/q and N>=1',
  'rational_extremizer':'H_N^+(p/q) <= H_N^+((q-1)/q), every N>=1',
  'sharp_rational_cap':'H_floor(q/2)-2*floor(q/2)/q, q>=2, attained p=q-1 and N=floor(q/2)',
  'reused_inputs':['r478/r479 all-crossing finite identity and 1/(4*N) source tail','r480 rational drift bound'],
  'not_verified':['Lean/kernel','analytic reconstruction supplier','actual root existence','actual root arithmetic','uniform irrational endpoint bound']
}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,sort_keys=True))
