"""Independent rational cotangent/three-term checks and complete-head bounds.

No producer or same-round imports. Analytic differentiation uses the written
Mellin supplier; finite controls do not establish Lean or physical roots.
"""
from pathlib import Path
from fractions import Fraction as F
from functools import cache
from math import gcd
from collections import Counter
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
ctx.prec=512
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
counts=Counter()
def ck(ok,name):
    assert ok,name
    counts[name]+=1

def B(x):
    x=F(x);return arb(x.numerator)/x.denominator
pi=arb.pi();kap=(2*pi).log()-arb.const_euler()
@cache
def C(h,k):
    if k==1:return arb(0)
    h%=k
    assert h>0 and gcd(h,k)==1
    return -sum((arb(m)/k*(pi*((m*h)%k)/k).cot() for m in range(1,k)),arb(0))/k

def E(h,k):
    return 1/(pi*h*k)-(kap+(arb(h)/k).log())/(pi*h)

def G(z):
    z=F(z);h,k=z.numerator,z.denominator
    assert 0<h<k
    return k*(C(h,k)+C(k%h,h)-E(h,k))

def J(q):
    q=B(q)
    return (kap*q+(1-q).log())/(pi*q*(1-q))

def L(q):
    q=B(q);return (kap+q.log())/q

for k in range(3,42):
 for h in range(1,(k+1)//2):
  if gcd(h,k)!=1:continue
  z=F(h,k)
  value=G(z)+G(1-z)-G(z/(1-z))/(1-B(z))
  ck((value-J(z)).contains(0),'inhomogeneous_three_term_literal_cotangent')
  ck((C(k-h,k)+C(h,k)).contains(0),'literal_cotangent_oddness')
  # The rejected homogeneous rewrite would force the nonzero J to vanish.
  ck(not J(z).contains(0),'homogeneous_three_term_countercontrol')

# Inverse head cancellation tested independently from full recurrence.
for b in range(3,45):
 for a in range(2,b):
  if gcd(a,b)!=1:continue
  h=pow(a,-1,b);ell=pow(b,-1,a)
  z,y=F(h,b),F(ell,a);e=F(1,a*b)
  ck(a*h+b*ell==a*b+1,'modular_inverse_exact_sum')
  ck(z+y==1+e,'complementarity_defect')
  x=B(F(a,b)).sqrt();base=arb(1)/arb(a*b).sqrt()
  ck((1/(x*b)-base).contains(0) and (x/a-base).contains(0),'equal_head_zero_coefficients')
  if y>F(1,2):
   q=1-y
   gh=G(z)+G(y)-G((1-y)/y)/B(y)
   W=b*E(h,b)+a*E(ell,a)-a*E(a-ell,ell)
   R=F(1,h)-F(1,a-ell)
  else:
   ck(z>F(1,2),'larger_inverse_branch')
   q=1-z
   gh=G(z)+G(y)-G((1-z)/z)/B(z)
   W=b*E(h,b)+a*E(ell,a)-b*E(b-h,h)
   R=F(1,ell)-F(1,b-h)
  ck(0<q<F(1,2),'three_term_source_domain')
  ck((gh-J(q)-G(q+e)+G(q)).contains(0),'paid_complementarity_rewrite')
  ck((pi*(W+J(q))-B(R)-L(q)+L(q+e)).contains(0),'complete_elementary_head_cancellation')
  direct=pi/2*base*(W+gh)
  reduced=base/2*(B(R)+L(q)-L(q+e)+pi*(G(q+e)-G(q)))
  ck((direct-reduced).contains(0),'complete_head_identity_literal_cotangent')

lower=F(3,10);upper=F(3,4)
Dg=18/pi**2/B(lower).sqrt()*(2/pi**3+1/pi**2+1/(4*pi))
Dgg=18/pi**2/B(lower)**(arb(3)/2)*(6/pi**4+1/pi**3+1/(4*pi**2)+1/(8*pi))
# L'=(1-kappa-log t)/t^2. On [.3,.75] it is positive and decreasing.
ck(1-kap-B(upper).log()>0,'positive_L_derivative_domain')
ck(2*kap+2*B(upper).log()-3<0,'decreasing_L_derivative_domain')
DL=(1-kap-B(lower).log())/B(lower)**2
ck(Dg<1 and DL<11,'compact_derivative_caps')
src=ROOT/'r541/signed_secondary_cusp.json'
d=json.loads(src.read_text());p,Q=int(d['physical_cusp_numerator']),int(d['physical_cusp_denominator'])
r1=F(p,Q)+F(4,Q*Q);r2=F(p,Q)+F(6,Q*Q)
b1,b2=2001*r1+2,2001*r2+2
v1,v2=(1000*r1+1)/b1,(1000*r2+1)/b2
x0=B(F(1000,2001)).sqrt();x1,x2=B(v1).sqrt(),B(v2).sqrt()
ratio=B(b1)/B(b2)*x1/x2*(x1+x0)/(x2+x0)*(1-x0*x2)/(1-x0*x1)
K2=2*(B((1000*r2+1)*b2)**3).sqrt();calA=K2/B(r2-r1)
fixtures=[];combined=arb(0)
for height,v in enumerate((v1,v2)):
 a,b=v.numerator,v.denominator;h=pow(a,-1,b);ell=pow(b,-1,a)
 z,y=F(h,b),F(ell,a);e=F(1,a*b)
 ck(a*h+b*ell==a*b+1,'physical_fixture_inverse_sum')
 if y>F(1,2):
  q=1-y;R=F(1,h)-F(1,a-ell);case='larger_a'
 else:
  q=1-z;R=F(1,ell)-F(1,b-h);case='larger_b'
 ck(lower<q<q+e<upper,'physical_fixture_compact_segment')
 factor=calA/(2*arb(a*b).sqrt())*(ratio if height==0 else 1)
 rational=factor*B(abs(R));defect=factor*B(e)*(DL+pi*Dg)
 total=rational+defect
 combined+=total
 fixtures.append({'height':height+1,'larger_branch_case':case,'q':B(q).str(35),
  'complementarity_defect':B(e).str(35),'absolute_rational_R':B(abs(R)).str(35),
  'full_physical_factor_A_weight_over_2sqrtab':factor.str(35),
  'normalized_rational_bound':rational.str(35),'normalized_smooth_defect_bound':defect.str(35),
  'normalized_complete_head_bound':total.str(35)})
ck(combined<arb('1e-200'),'original_six_heads_with_E_small_bound')
out={'kind':'independent written identity/finite supporting controls; no Lean or endpoint certificate',
 'input_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'three_term_formula':'g(q)+g(1-q)-g(q/(1-q))/(1-q)=(kappa*q+log(1-q))/(pi*q*(1-q))',
 'complete_head_formula':'[R+L(q)-L(q+e)+pi*(g(q+e)-g(q))]/(2*sqrt(a*b))',
 'g_derivative_bound_on_3_10_to_3_4':Dg.str(45),'g_second_derivative_bound':Dgg.str(45),
 'L_derivative_bound':DL.str(45),'fixtures':fixtures,
 'combined_complete_head_normalized_absolute_bound':combined.str(45),
 'assertions':dict(counts),'total_assertions':sum(counts.values()),
 'scope':'Only literal six analytic heads AND their six elementary E heads; other E prefix, signed paired analytic remainder, shared tail and original endpoint transport remain.'}
(HERE/'independent_period_check.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
