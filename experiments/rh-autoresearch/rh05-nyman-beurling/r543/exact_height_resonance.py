"""Exact-height cusp resonance: finite algebra and directed physical diagnostics.

All universal analytic suppliers are written-mathematics premises. No original
root, inverse-secant theorem, Lean acceptance or original-height retuning is
certified. The height-perturbed countercontrol is a DIFFERENT exact physical
integral graph, not the original fixed-height problem.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib
import importlib.util
import json
import math
import sys
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
ctx.prec = 640
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'r541'/'signed_secondary_cusp.json'
d=json.loads(OLD.read_text())
counts=Counter()
def check(ok,label):
    assert ok,label
    counts[label]+=1
def ball(x):
    x=F(x); return arb(x.numerator)/x.denominator
def out(x):
    return [x.lower().str(70),x.upper().str(70)]
def omega(h): return h*((1/h).log()+arb(3)/2)

# Necessary cusp-pair resonance and exact-family triple-root signs.
# Variables are dimensionless symbolic coefficient fixtures, not root claims.
for q in range(1,25):
    for m in range(6,26):
        for C in range(1,m-2):
            for gap in (0,1,5):
                M=m+gap
                # log(1/t)/q=M+C+2, log(1/u)/q=m-C-2.
                check(-M+(M+C+2)-C == 2,'inner_left_gain')
                check(m+(M+C+2)-C == m+M+2,'inner_right_gain')
                check(-m+(m-C-2)+C == -2,'outer_left_gain')
                check(q*(M+C+2)>q*(m-C-2)>0,'inner_outer_scale_order')
                # h*=exp(-q*(m-C)-1), gain=h*/q is the stationary maximum.
                check(F(1,q)*(q*(m-C)+1)+C-m == F(1,q),
                      'stationary_cusp_gain_coefficient')

# K'/K(r)<4/Y on y,r in[Y-1,Y+1], Y>=64. The ratios used are
# K(y)/K(r)<=((Y+2)/(Y-1))³, K'/K<=3/(Y-1).
check(3*F(64,63)*F(66,63)**3<4,'uniform_exact_height_multiplier_derivative')
for a in (F(-9,5),F(-2,3),F(0),F(3,7)):
    for ds in (F(-1,3),F(2,5),F(4)):
        for dp in (F(-1,7),F(0),F(3,11)):
            for k in (F(1,3),F(7,8),F(999,1000)):
                eps=F(1,100)
                check(a-k*(a+ds-dp+eps)==(1-k)*a-k*ds+k*dp-k*eps,
                      'exact_same_anchor_height_deformation')

Q,P=int(d['physical_cusp_denominator']),int(d['physical_cusp_numerator'])
xstar=F(P,Q)
r=xstar+F(5,Q*Q)
q=r.denominator
h=ball(r-xstar)
check(q==Q*Q and math.gcd(P*Q+5,Q*Q)==1,'full_interior_cusp_denominator')
parent_path=HERE.parent/'r503'/'transport.py'
spec=importlib.util.spec_from_file_location('r543_original_height',parent_path)
parent=importlib.util.module_from_spec(spec); spec.loader.exec_module(parent)
ctx.prec=22000
T0,lam,Y,alpha=parent.original_parent()
Ylo=Y.lower(); Yhi=Y.upper()
check(Yhi-Ylo<arb('1e-3000'),'original_finite_cotangent_height_reacquired')
check(Ylo>arb(d['Y'][0]).lower() and Yhi<arb(d['Y'][1]).upper(),
      'exact_height_reacquisition_within_saved_Y_interval')
Alo=arb(d['signed_F_at_secondary_cusp'][0]).lower()
Ahi=arb(d['signed_F_at_secondary_cusp'][1]).upper()
absA=(-Alo).max(Ahi)
# Original F0(r) from the SAME original anchor and complete global modulus.
F0lo=Alo+(Ylo-14)*h-omega(h)
F0hi=Ahi+(Yhi+14)*h+omega(h)
B0=F0lo.abs_upper().max(F0hi.abs_upper())
check(B0<arb('3e-216'),'original_interior_cusp_residual_enclosure')
rr=ball(r)
K=2*(((1000*rr+1)*(2001*rr+2))**3).sqrt()
check(rr>64,'interior_physical_coordinate_large')
# Prop89's normalized rational-height kappa coefficient is c(v)=(v+1)/(2sqrt(v)).
# The physical v denominator differs from the Bernoulli cusp denominator q.
v=F(1000*r+1,2001*r+2)
w=F(1000,2001)
check(v.denominator==2001*r.numerator+2*r.denominator,
      'full_autocorrelation_argument_denominator_unimodular')
check(w<v<1,'original_rational_argument_on_same_side_of_one')
cv=(ball(v)+1)/(2*ball(v).sqrt())
cw=(ball(w)+1)/(2*ball(w).sqrt())
kappa_difference=ball((v-w)*(1-1/(v*w))/4)/(cv+cw)
check(kappa_difference<0,'exact_rational_height_kappa_coefficient_does_not_cancel')
for aa in range(1,21):
 for bb in range(1,21):
  vtest,wtest=F(aa,bb),F(2,3)
  check((vtest+1)**2/(4*vtest)-(wtest+1)**2/(4*wtest)==
        (vtest-wtest)*(1-1/(vtest*wtest))/4,
        'stable_kappa_coefficient_square_difference_identity')
check(rr>Yhi-1 and rr<Ylo+1,'interior_cusp_in_original_absolute_domain')
# The original tiny band lies in [Y-1,Y+1]; certify r there using the
# freshly reacquired Y, rather than subtracting serialized 70-digit Y.
C=2*arb(q).log()+arb(17)/4
m=Ylo-15; M=Yhi+15
log_t_inv=q*(M+C+2)
log_u_inv=q*(m-C-2)
epscap=ball(F(1,2*q*q))
vl=arb(d['remaining_root_offset_over_cusp_radius'][0])/2
vu=arb(d['remaining_root_offset_over_cusp_radius'][1])/2
margin=(arb(5)-vl).min(vu-arb(5))/(arb(Q)**2)
check(log_t_inv>log_u_inv>0,'physical_inner_outer_logarithm_order')
check(log_u_inv>-(epscap).log(),'outer_scale_inside_complete_cusp_radius')
check(log_u_inv>-(margin/2).log(),'all_three_exact_family_roots_in_saved_band')
check(log_t_inv>-arb('1e-216').log(),'height_offset_smaller_than_original_residual_budget')
shift_derivative=4*(B0+epscap)/Ylo
check(shift_derivative<1,'height_deformation_changes_smooth_slope_by_less_than_one')

# Exactly preserve the supplied anchor INTERVAL (not unknown exact A).
# |1-k|<=4h/Y, F_e(xstar) is centered at -Yh, with this complete radius.
kdeficit=4*h/Ylo
transport=omega(h)+14*h+kdeficit*(absA+Yhi*h)+epscap
newAlo=-Yhi*h-transport
newAhi=-Ylo*h+transport
check(Alo<newAlo and newAhi<Ahi,'same_original_anchor_interval_contains_exact_family')

# Necessary interval for ORIGINAL T0 if a cusp-straddling pair is established.
# Its height width is exp(-q*(Y-14-C)-1)/(q*K(r)). Work with log only.
log_height_width_inv=q*(Ylo-14-C)+1+arb(q).log()+K.log()
log_height_slab_width_inv=log_t_inv+K.log()
precision_bits=log_height_width_inv/arb(2).log()
# Even acquiring only T to this scale would require this many absolute bits;
# does NOT claim this precision sufficient for the complete original theorem.
check(log_height_width_inv>arb('1.4e5479'),'necessary_original_height_resonance_log_scale')
check(precision_bits>arb('2e5479'),'absolute_height_precision_scale_in_bits')
height_move=B0/K
source_uncertainty=arb(d['analytic_radius_used'][1]).upper()
check(source_uncertainty>arb('2e-216'),'original_complete_source_uncertainty_retained')
check(log_height_width_inv+source_uncertainty.log()-K.log()>arb('1e5479'),
      'source_interval_cannot_resolve_height_resonance')

# Nonuniform inverse-secants: exact cusp envelope, arbitrary starting distance
# k*gap and arbitrary reduced denominator. No sample is an actual physical root.
secant_examples=[]
for den in (2,5,17,101):
    Cq=2*arb(den).log()+arb(17)/4
    for k in (1,2,10,100):
        target=arb(1000)
        B=(k+1)*arb(k+1).log()-k*arb(k).log()
        L=den*(target+Cq*(2*k+1)+1)+B
        secant_upper=-L/den+B/den+Cq*(2*k+1)
        check(secant_upper<-target,'arbitrarily_negative_complete_cusp_secant')
        check(L>((2*den*den*(k+1))).bit_length()*arb(2).log(),
              'inverse_countercontrol_whole_interval_inside_cusp_domain')
        secant_examples.append({'q':den,'k':k,'log_inverse_gap':out(L),
                                'signed_secant_upper':out(secant_upper)})

result={
 'scope':'conditional written mathematics and finite directed diagnostics; not Lean/kernel acceptance',
 'fixed_trureturing_input':'13c555578ff0541c64a7c560649eb7989b488d94',
 'r541_data_sha256':hashlib.sha256(OLD.read_bytes()).hexdigest(),
 'original_height_producer_sha256':hashlib.sha256(parent_path.read_bytes()).hexdigest(),
 'original_T0':out(T0),
 'original_Y_full_precision_radius':out(Y.rad()),
 'original_cusp_q_digits':len(str(q)),
 'original_interior_cusp_F0': [out(F0lo),out(F0hi)],
 'height_multiplier_K':out(K),
 'full_autocorrelation_argument_denominator_digits':len(str(v.denominator)),
 'nonzero_kappa_coefficient_difference':out(kappa_difference),
 'original_height_move_to_cusp_upper':out(height_move),
 'height_deformation_slope_debit_upper':out(shift_derivative),
 'exact_family_same_anchor_interval':[out(newAlo),out(newAhi)],
 'negative_log_necessary_original_height_interval_width_lower':out(log_height_width_inv),
 'negative_log_sufficient_perturbed_height_slab_width_upper':out(log_height_slab_width_inv),
 'absolute_height_resolution_bit_scale_lower':out(precision_bits),
 'original_source_analytic_radius_upper':out(source_uncertainty),
 'inverse_secant_countercontrols':secant_examples,
 'necessary_height_interval_requires_established_cusp_straddling':True,
 'large_secant_alone_establishes_cusp_straddling':False,
 'exact_family_countercontrol_height_equals_original_T0':False,
 'original_root_existence_or_exclusion_proved':False,
 'original_cutoff_anchor_source_Green_and_chart_budgets_replaced':False,
 'assertions':dict(counts),'total_assertions':sum(counts.values())
}
(HERE/'exact_height_resonance.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:result[k] for k in ('original_cusp_q_digits','height_multiplier_K',
 'original_height_move_to_cusp_upper','exact_family_same_anchor_interval',
 'full_autocorrelation_argument_denominator_digits','nonzero_kappa_coefficient_difference',
 'negative_log_necessary_original_height_interval_width_lower',
 'absolute_height_resolution_bit_scale_lower','total_assertions')},indent=2))
