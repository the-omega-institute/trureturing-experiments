"""Independent finite checks for joint cotangent Mellin prefix controls.

No producer imports; does not certify physical endpoints or Lean results.
"""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
from math import gcd
import hashlib,json,sys
from flint import arb,acb,ctx
sys.set_int_max_str_digits(100000)
ctx.prec=384
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
checks=Counter()
def test(p,n):
    assert p,n
    checks[n]+=1
def B(x):
    x=F(x);return arb(x.numerator)/x.denominator
def chain(n,k):
    h=pow(n,-1,k);r=[]
    while h:
        r.append((h,k));h,k=k%h,h
    test(k==1,'Euclidean_unit_termination')
    return r

def geometry(y1,y2):
    b1,b2=2001*y1+2,2001*y2+2
    v1,v2=(1000*y1+1)/b1,(1000*y2+1)/b2
    x0=B(F(1000,2001)).sqrt();x1,x2=B(v1).sqrt(),B(v2).sqrt()
    s=(1-x0*x1)/(2*2001*B(b1)*x0*x1*(x0+x1))
    dx=B(y2-y1)/(B(b1*b2)*(x1+x2))
    tr=dx*(1-x1*x2)/(2*x1*x2*s)
    # Formula evaluated using only additions of positive terms except the
    # harmless finite-scale -1 in the a coefficient.
    db=dx/(x1*x2)+tr/x1
    da=-dx+tr*x1
    K=2*(B((1000*y2+1)*b2)**3).sqrt()
    return v1,v2,x0,x1,x2,s,dx,tr,db,da,K/B(y2-y1)

for a in range(1,8):
 for b in range(1,8):
  y1,y2=F(a,3),F(a,3)+F(b,11)
  v1,v2,x0,x1,x2,s,dx,tr,db,da,amp=geometry(y1,y2)
  c=lambda x:(x+1/x)/2
  u=c(x0)-c(x2)
  test((tr-(s-u)/s).contains(0),'stable_t_ratio_control')
  test((db-(1/x2-u/s/x1)).contains(0),'stable_b_difference_control')
  test((da-(x2-u/s*x1)).contains(0),'stable_a_difference_control')
  test(db>0 and da>0,'positive_shared_coefficients')
  test((dx-(x1-x2)).contains(0),'rationalized_delta_x')

src=ROOT/'r541/signed_secondary_cusp.json'
d=json.loads(src.read_text());p,q=int(d['physical_cusp_numerator']),int(d['physical_cusp_denominator'])
y1,y2=F(p,q)+F(4,q*q),F(p,q)+F(6,q*q)
v1,v2,x0,x1,x2,s,dx,tr,db,da,amp=geometry(y1,y2)
# Compute u/s without subtraction of a quantity near1 for unpaired terms;
# that error only affects their enclosure at ordinary working precision.
us=B(2001*y1+2)/B(2001*y2+2)*x1/x2*(x1+x0)/(x2+x0)*(1-x0*x2)/(1-x0*x1)
cs=[]
for v in (v1,v2):
 a,b=v.numerator,v.denominator
 for n,k,suffix in [(a,b,[(2,2001),(1,2)]),(b,a,[(1,1000)])]:
  z=chain(n,k);test(z[-len(suffix):]==suffix,'literal_fixture_suffix')
  cs.append({pair:(-1)**j for j,pair in enumerate(z[:-len(suffix)])})
num=sum(len(c) for c in cs);test(num==22080,'complete_prefix_count')
common=[set(cs[i])&set(cs[i+2]) for i in range(2)]
for i in range(2):
 test(len(common[i])==2766,'complete_exact_shared_count')
 for z in common[i]:test(cs[i][z]==cs[i+2][z],'shared_parity')
 for z in cs[i]:test(z not in cs[1-i],'no_cross_branch_identification')
terms=[]
for i in range(2):
 for h,k in common[i]:
  weight=db if i==0 else da
  terms.append((cs[i][h,k]*weight*B(F(h,k)).sqrt()/k,-B(F(h,k)).log()))
 for height in range(2):
  c=cs[2*height+i]
  weight=((-us/x1) if i==0 else (-us*x1)) if height==0 else (1/x2 if i==0 else x2)
  for h,k in c.keys()-common[i]:
   terms.append((c[h,k]*weight*B(F(h,k)).sqrt()/k,-B(F(h,k)).log()))
# Same exact object represented in16548 unique terms; no replacement of
# original source, arguments or anchor.
test(len(terms)==num-5532,'complete_grouped_term_count')
S=sum((abs(a) for a,w in terms),arb(0));M0=sum((a for a,w in terms),arb(0));W=max(w.upper() for a,w in terms)
test(S>0,'strict_positive_grouped_mass')
Sraw=arb(0)
for i,c in enumerate(cs):
 weight=[us/x1,us*x1,1/x2,x2][i]
 Sraw+=sum((abs(weight)*B(F(h,k)).sqrt()/k for h,k in c),arb(0))
test(S<Sraw,'grouping_decreases_mass')
# Analytic tail uses the prescribed unnormalized Z envelope and factorA/2.
def tail(T):
 pi=arb.pi();return 9*amp*S/pi*(-pi*T).exp()*((arb(T)+arb(1)/2)/pi+1/pi**2)
T=1
while tail(T)>arb(1)/4:T*=2
lo=0;hi=T
while hi-lo>1:
 mid=(lo+hi)//2
 if tail(mid)>arb(1)/4:lo=mid
 else:hi=mid
T=hi
test(tail(T)<arb(1)/4,'sufficient_complete_contour_tail')
test(tail(T-1)>arb(1)/4,'previous_integer_majorant_exceeds_budget')
# Moment/strip bounds for every finite real-signed exponential polynomial:
# |M^(m)(t+iv)|<=S W^m exp(|v|W). Check exact rank1 extremizer.
for m in range(7):
 for t in [F(-5,3),F(0),F(11,7)]:
  a,w=arb(3),arb(2)
  z=acb(B(t),arb(1)/4)
  val=a*((acb(0,1)*w)**m)*(acb(0,1)*w*z).exp()
  test(abs(val)<=a*w**m*(w/4).exp(),'strip_derivative_envelope_control')
report={'kind':'independent directed finite controls; no Lean or physical-root certificate',
 'input_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),
 'prefix_occurrences':num,'shared_pairs_by_branch':[len(x) for x in common],
 'grouped_terms':len(terms),'mass_S':S.str(35),'raw_mass_S':Sraw.str(35),
 'normalized_mass_A_S':(amp*S).str(35),'mass_improvement_log10':(Sraw/S).log()/arb(10).log(),
 'M_zero':M0.str(35),'frequency_radius':W.str(35),'t_ratio':tr.str(25),
 'b_shared_coefficient':db.str(25),'a_shared_coefficient':da.str(25),
 'sufficient_integer_T_quarter':T,'tail_at_T':tail(T).str(35),'tail_at_T_minus1':tail(T-1).str(35),
 'tail_at_18':tail(18).str(35),'checks':dict(checks),'total_assertions':sum(checks.values())}
report['mass_improvement_log10']=report['mass_improvement_log10'].str(30)
(HERE/'independent_kernel_check.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))

if '--samples' in sys.argv:
    samples=[]
    for t in [F(1,1000),F(1,10),F(1),F(3),F(10)]:
        m=sum((acb(a)*acb(0,w*B(t)).exp() for a,w in terms),acb(0))
        samples.append({'t':str(t),'M':m.str(35),'normalized_abs':(abs(m)*amp).str(35)})
    (HERE/'independent_kernel_samples.json').write_text(json.dumps({'kind':'directed finite sample values; not a contour integral certificate','samples':samples},indent=2)+'\n')
    print(json.dumps(samples,indent=2))
