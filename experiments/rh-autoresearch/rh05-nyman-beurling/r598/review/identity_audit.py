"""Independent exact/analytic support for the fixed-depth Wilton cusp modulus.

The proof is mathematical, not Lean. Rational evaluations check identities,
not the infinite-source two-root exclusion or numerical integral estimates.
"""
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
import mpmath as mp
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
mp.mp.dps=90
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
COUNT={}
def ck(v,k):
    assert v,k
    COUNT[k]=COUNT.get(k,0)+1
def mm(v):
    v=Q(v)
    return mp.mpf(v.numerator)/v.denominator
def frac(v):return v-v.numerator//v.denominator
def wilton(v):
    v=frac(Q(v));out=mp.mpf(0);beta=Q(1);sgn=1
    while v:
        out+=sgn*mm(beta)*mp.log(1/mm(v))
        beta*=v;v=frac(1/v);sgn=-sgn
    return out
def cf(v):
    v=Q(v);ds=[]
    while v:
        a=v.numerator//v.denominator;ds.append(a);v-=a
        if v:v=1/v
    return ds
maxerr=mp.mpf(0)
for q in range(2,25):
  for p in range(1,q):
    if Q(p,q).denominator!=q:continue
    r=Q(p,q);ds=cf(r)[1:];K=len(ds);eps=(-1)**K
    pp,p0,qp,q0=1,0,0,1
    for a in ds:pp,p0,qp,q0=p0,a*p0+pp,q0,a*q0+qp
    ck(Q(p0,q0)==r,'rational_cf_reconstruction')
    al=Q(qp,q0)
    for u in [Q(-3,5),Q(-1,4),Q(-1,1000),Q(1,1000),Q(1,4),Q(3,5)]:
      s=u/(1-al*u);x=r+eps*u/q**2
      # Rational exceptional points where alpha_K=0 are excluded from FE checks.
      ax=x;bet=Q(1)
      for j in range(K):bet*=ax;ax=frac(1/ax)
      ck(bet==(1-al*u)/q,'fixed_depth_beta_exact')
      ck(ax==frac(s),'fixed_depth_gauss_exact')
      ck(cf(x)[1:K]==ds[:K-1],'common_first_K_minus_one_digits')
      if abs(u)>Q(1,4):continue
      v=abs(u);sg=1 if u>0 else -1
      lhs=mm(1-al*u)*wilton(s)-sg*mp.log(1/mm(v))
      if u>0:
        smooth=-mm(al*v)*mp.log(1/mm(v))+mm(1-al*v)*mp.log(mm(1-al*v))
        rhs=smooth-mm(v)*wilton(1/v-al)
      else:
        be=1-al
        smooth=mm(be*v)*mp.log(1/mm(v))+mm(1+al*v)*mp.log(mm(1+al*v))-mm(2+(2*al-1)*v)*mp.log(mm(1-be*v))
        rhs=smooth+mm(v)*wilton(1/v-be)
      err=abs(lhs-rhs);maxerr=max(maxerr,err)
      ck(err<mp.mpf('1e-80'),'two_sided_functional_equation_identity')
      ck(abs(smooth)<=5*mm(v)*(1+mp.log(1/mm(v))),'small_radius_smooth_bound')
# Integer rational cuts use K=0, q=1, qprev=0 and the same fixed-depth formula.
for u in [Q(-1,4),Q(-1,1000),Q(1,1000),Q(1,4)]:
    v=abs(u);sg=1 if u>0 else -1
    lhs=wilton(u)-sg*mp.log(1/mm(v))
    if u>0:
        rhs=-mm(v)*wilton(1/v)
    else:
        smooth=mm(v)*mp.log(1/mm(v))-mm(2-v)*mp.log(mm(1-v))
        rhs=smooth+mm(v)*wilton(1/v-1)
    ck(abs(lhs-rhs)<mp.mpf('1e-80'),'integer_cut_K_zero_functional_identity')
# Exact deterministic weights for exponential integrability.
for x in [Q(n,1001) for n in range(1,1001)]:
    a=x;be=Q(1)
    for k in range(20):
        ck(be<=Q(1,2**(k//2)),'pair_product_fibonacci_surrogate')
        if not a:break
        be*=a;a=frac(1/a)
ck(sum(Q(1,2**(k//2)) for k in range(40))==4-Q(1,2**18),'deterministic_weight_sum_partial')
ck(mp.log(325*mp.pi/9)<5,'large_radius_entropy_constant')
ck(1-mp.log(mp.mpf(4)/3)>mp.mpf(2)/3,'positive_actual_interval_log_factor')
ck(mp.log(5*mp.pi/2)<3,'small_interval_entropy_constant')
ck(8*mp.log(5*mp.pi/4)<11,'reciprocal_tail_entropy_constant')
# Directed verification of the four numerical constant inequalities.
ctx.prec=256
ck((325*arb.pi()/9).log()<5,'directed_large_radius_entropy_constant')
ck(1-(arb(4)/3).log()>arb(2)/3,'directed_positive_actual_interval_log_factor')
ck((5*arb.pi()/2).log()<3,'directed_small_interval_entropy_constant')
ck(8*(5*arb.pi()/4).log()<11,'directed_reciprocal_tail_entropy_constant')
# Preserve the exact native third-child cut, neither a mock source nor modified roots.
native_path=ROOT/'r597/native_child.json'
native=json.loads(native_path.read_text())
row=native['fixed_stage2803_fan']['samples']['3']
r=Q(*map(int,row['center']));qn=int(row['q'])
parent=next(x for x in native['centers'] if x['stage']==2803)
qprev=int(parent['q']);al=Q(qprev,qn)
low,high=[Q(*map(int,p)) for p in native['original_root_band']]
phase=frac(r);digits=cf(phase)[1:];K=len(digits)
ck(K==2804 and (-1)**K==1,'native_child_canonical_depth_and_orientation')
ck(digits[-1]==3,'native_third_child_digit')
ck(r.denominator==qn and phase.denominator==qn,'full_physical_denominator_preserved')
u=[qn**2*(x-r) for x in (low,high)]
H=max(map(abs,u))
ck(H<Q(2,3),'entire_native_root_containing_tube_within_modulus_domain')
ck(al>0 and al<1,'native_preceding_denominator_ratio')
out={
 'scope':'Independent uncompiled analytic proof with exact rational and high-precision identity support; no original root exclusion',
 'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 'native_input_sha256':hashlib.sha256(native_path.read_bytes()).hexdigest(),
 'constant':512,'small_radius_constant':64,'large_radius_constant':388,
 'statement':'For canonical rational depth K and full q, R as R597, q^2*hmax<2/3, delta>0: |R(h2)-R(h1)| <=512*q*hmax*delta*(1+log(1/(q^2*delta))). Both sides, crossing0, and h=0 ties included.',
 'dimensionless_derivative':'u=(-1)^K*q^2*h, alpha=qprev/q; d[q^3 R((-1)^K*u/q^2)]/du=(1-alpha*u)*W({u/(1-alpha*u)})-sign(u)*log(1/|u|) a.e.',
 'exponential_integrability':'Gauss invariance and beta[k-1]<=2^-floor(k/2), weights sum4, give integral_0^1 exp(|W|/8) dx <=pi. Hence integral_J |W| <=8*|J|*log(pi/|J|) for J subset[0,1]. No BMO premise.',
 'small_radius_proof':[
 'One/two functional equations give smooth magnitude <=5*v*(1+log(1/v)) plus +/-v*W({1/v-beta}), beta in[0,1].',
 'On [a,b], b<=1/4, delta=b-a, if a>=b/2: integral exp(|W({1/v-beta})|/8)dv <=2*pi*(delta+b^2); Jensen gives integral v|W| <=24*b*delta*(1+log(1/delta)).',
 'If a<b/2, unit-period splitting after reciprocal substitution gives integral_0^b exp(...)dv <=pi*(b+b^2)<=5*pi*b/4. Jensen yields integral v|W|<=11*b^2<=22*b*delta.',
 'Splitting at0 and binary entropy gives total tail<=48*H*delta*(1+log(1/delta)); smooth<=10*H*delta*(1+log(1/delta)); total<=58, rounded64.'
 ],
 'large_radius_proof':[
 'For |u|<2/3, s=u/(1-alpha*u), 1-alpha*u<=5/3, du/ds<25/9, and image length ell<=9*delta.',
 'Periodicity gives integral_J exp(|W({s})|/8)du <=(25*pi/9)*(9*delta+1). Since delta<4/3, log(M/delta)<=log(325*pi/(9*delta))<5+log(1/delta)<=7*(1+log(1/delta)).',
 'Jensen and coefficient5/3 give W term <=(280/3)*delta*(1+log(1/delta)); rearrangement gives cusp log term<=3*delta*(1+log(1/delta)).',
 'For H>=1/4 total<97*delta*(1+log(1/delta))<=388*H*delta*(1+log(1/delta)).'
 ],
 'ties':'R is absolutely continuous after continuous cusp extension at0. Equal endpoints give0; each one-sided proof extends to0, and opposite-side increments split at0 with binary entropy.',
 'integer_cut_extension':'K=0,q=1,qprev=0, beta[-1]=1, alpha[0]=fract(x), epsilon=1; same derivative proof and C512/C64 apply at every integer cut.',
 'canonical_depth_boundary':'Use canonical finite expansion last digit>=2, fixed K; no branch-dependent alternate depth is substituted. On |u|<2/3, s>-2/3 and canonical last digit+s>1, so firstK-1 digits persist. alpha_K={s}; s may exceed1, accounted by periodic W.',
 'native':{'canonical_depth':K,'q_bits':qn.bit_length(),'alpha':mp.nstr(mm(al),60),'u_containing_tube':[mp.nstr(mm(x),60) for x in u],'H':mp.nstr(mm(H),60)},
 'max_identity_error':mp.nstr(maxerr,10),'assertions':COUNT,'total_assertions':sum(COUNT.values()),
 'original_fixed_T0_root_equations_modified':False,'original_pair_excluded':False,'Lean_verified':False,'verified_metric_delta':0
}
(HERE/'identity_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'assertions':sum(COUNT.values()),'max_identity_error':out['max_identity_error'],'native':out['native']},indent=2))
