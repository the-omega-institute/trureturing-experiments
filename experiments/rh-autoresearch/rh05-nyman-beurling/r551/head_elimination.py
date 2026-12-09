"""Directed original-coordinate head elimination for the cotangent prefix.

Requires Python3.12 and python-flint. Finite supporting computations for a
written analytic argument; neither Lean acceptance nor endpoint containment.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
ctx.prec=512
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
counts=Counter()
def ck(ok,label):
    assert ok,label
    counts[label]+=1

def B(x):
    x=F(x)
    return arb(x.numerator)/x.denominator
pi=arb.pi();kap=(2*pi).log()-arb.const_euler()
lower=F(3,10);upper=F(3,4)
Dg=18/pi**2/B(lower).sqrt()*(2/pi**3+1/pi**2+1/(4*pi))
DL=(1-kap-B(lower).log())/B(lower)**2
ck(1-kap-B(upper).log()>0,'positive_L_prime')
ck(2*kap+2*B(upper).log()-3<0,'negative_L_second_derivative')
source=ROOT/'r541/signed_secondary_cusp.json'
d=json.loads(source.read_text());P,Q=int(d['physical_cusp_numerator']),int(d['physical_cusp_denominator'])
ys=[F(P,Q)+F(j,Q*Q) for j in (4,6)]
v=[(1000*y+1)/(2001*y+2) for y in ys]
x=[B(t).sqrt() for t in v];x0=B(F(1000,2001)).sqrt()
bphys=[2001*y+2 for y in ys]
ratio=B(bphys[0])/B(bphys[1])*x[0]/x[1]*(x[0]+x0)/(x[1]+x0)*(1-x0*x[1])/(1-x0*x[0])
calA=2*(B((1000*ys[1]+1)*bphys[1])**3).sqrt()/B(ys[1]-ys[0])
priorpath=ROOT/'r550/review/independent_six_term_check.json'
prior=json.loads(priorpath.read_text())
ck(prior['input_sha256']==hashlib.sha256(source.read_bytes()).hexdigest(),'same_physical_source')
head_data=[];center=arb(0);gerror=arb(0);absolute=arb(0);indices=[]
for i,t in enumerate(v):
    a,b=t.numerator,t.denominator
    h=pow(a,-1,b);ell=pow(b,-1,a)
    ck(a*h+b*ell==a*b+1,'exact_modular_inverse_sum')
    z,y=F(h,b),F(ell,a);e=F(1,a*b)
    ck(z+y==1+e,'exact_complementarity_defect')
    if y>F(1,2):
        q=1-y;R=F(1,h)-F(1,a-ell)
        terms=[('b',0,F(h,b)),('a',0,F(ell,a)),('a',1,F(a-ell,ell))]
        ck(a//ell==1,'larger_a_one_Euclid_step')
    else:
        q=1-z;R=F(1,ell)-F(1,b-h)
        terms=[('b',0,F(h,b)),('b',1,F(b-h,h)),('a',0,F(ell,a))]
        ck(b//h==1,'larger_b_one_Euclid_step')
    ck(lower<q<q+e<upper,'exact_compact_segment')
    zero=1/(x[i]*b)
    ck((zero-x[i]/a).contains(0),'two_equal_head_coefficients')
    expected={(s['branch'],s['original_prefix_index_j']):s for s in prior['singletons'] if s['height']==i+1}
    ck(set(expected)=={(br,j) for br,j,t0 in terms},'all_previous_unmatched_indices_retained')
    for br,j,t0 in terms:
        weight=(1/x[i] if br=='b' else x[i])*(ratio if i==0 else 1)
        signed=calA*pi/2*weight*((-1)**j)/t0.denominator*(-1 if i==0 else 1)
        # Every head fraction is already reduced by the Euclidean invariant.
        ck((signed-arb(expected[br,j]['signed_normalized_g_coefficient'])).contains(0),'same_signed_g_coefficient')
        ck(B(t0).overlaps(arb(expected[br,j]['argument_decimal'])),'same_source_argument')
        indices.append([i+1,br,j])
    factor=calA/(2*arb(a*b).sqrt())*(ratio if i==0 else 1)
    signedfactor=factor*(-1 if i==0 else 1)
    # Exact stable identity; log1p retains a 10965-digit-small relative argument.
    qb,eb=B(q),B(e)
    Ldiff=(eb*(kap+qb.log())-qb*(eb/qb).log1p())/(qb*(qb+eb))
    ck(abs(Ldiff)<DL*eb,'stable_L_increment_pays_derivative_bound')
    val=signedfactor*(B(R)+Ldiff)
    radius=factor*pi*Dg*eb
    center+=val;gerror+=radius
    absolute+=factor*(B(abs(R))+(DL+pi*Dg)*eb)
    head_data.append({'height':i+1,'q':qb.str(45),'epsilon':eb.str(45),
      'rational_R':B(R).str(45),'L_difference_stable':Ldiff.str(45),
      'physical_factor_without_sign':factor.str(45),'signed_complete_head_center':val.str(45),
      'only_unacquired_g_increment_radius':radius.str(45)})
ck(len(indices)==6,'all_six_E_and_g_heads')
ck(center>0 and center>gerror,'directed_positive_complete_head_fixture')
ck(absolute<arb('4.173e-213'),'complete_normalized_head_cap')
ck(gerror<arb('3e-5695'),'complete_normalized_analytic_increment_cap')
old=arb(prior['complete_normalized_absolute_remainder_integral'])
combined=old+absolute
ck(combined<arb('2.909'),'complete_analytic_and_head_cap')
result={'kind':'written period reduction with directed source-coordinate computations; not Lean',
 'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
 'prior_remainder_sha256':hashlib.sha256(priorpath.read_bytes()).hexdigest(),
 'source_occurrences':22080,'removed_complete_E_and_g_head_occurrences':indices,'remaining_elementary_E_occurrences':22074,
 'g_prime_bound':Dg.str(45),'L_prime_bound':DL.str(45),'heads':head_data,
 'signed_joint_head_elementary_center':center.str(45),
 'joint_head_unacquired_g_increment_radius':gerror.str(45),
 'joint_head_absolute_bound':absolute.str(45),
 'inherited_complete_paired_analytic_remainder':old.str(45),
 'complete_error_after_dropping_six_E_and_g_heads':combined.str(45),
 'certified_uniform_rounded_error_cap':'2.909',
 'remaining_center':'all original E-prefix occurrences except six heads + original d(v)*log(v) determinant + exact original-anchor shared suffix',
 'signed_full_center_acquired':False,'physical_endpoint_containment_acquired':False,
 'assertions':dict(counts),'total_assertions':sum(counts.values())}
(HERE/'head_elimination.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
