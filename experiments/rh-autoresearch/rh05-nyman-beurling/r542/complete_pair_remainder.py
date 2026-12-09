"""Complete BBLS pair remainder and insufficiency of scalar root suppliers.

Exact finite diagnostics and directed physical constants, conditional on the
complete BBLS and rational-cusp suppliers; no Lean/kernel acceptance.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import hashlib
import json
import math
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 512
HERE = Path(__file__).resolve().parent
OLD = HERE.parent/'r541'/'signed_secondary_cusp.json'
d = json.loads(OLD.read_text())
COUNTS = Counter()

def check(ok, label):
    assert ok, label
    COUNTS[label] += 1

def ball(x):
    x = F(x)
    return arb(x.numerator)/x.denominator

def out(x):
    return [x.lower().str(65), x.upper().str(65)]

def omega(h):
    return h*((1/h).log()+arb(3)/2)

def mass(a,b):
    return (b-a)*(b*b+a*b+2*a*a)

# Exact independent monomial integration: R(t^k)(v)=k(k+1)v^(k+3)/((k+2)(k+3)).
# Constant k=0 cancels, including its endpoint and both continuous pieces.
for a in (F(1,3),F(1),F(7,3),F(5)):
    for ratio in (F(5,4),F(3,2),F(2),F(3)):
        b=a*ratio
        positive=(b**3-a**3)+(b-a)*a*a
        negative=2*((b**3-b*b*b/2)-(a**3-b*a*a/2))
        check(positive == negative == mass(a,b), 'exact_signed_masses')
        check(positive > 0, 'positive_mass')
        for k in range(13):
            R=lambda v: F(k*(k+1),(k+2)*(k+3))*v**(k+3)
            eps=(b**3-a**3)*b**k+2*(b-a)*a**(k+2)/F(k+2)-2*(3*(b**(k+3)-a**(k+3))/F(k+3)-b*(b**(k+2)-a**(k+2))/F(k+2))
            check(R(b)-R(a)-a**3*(b**k-a**k) == eps,
                  'monomial_exact_two_point_identity')
            check(abs(eps) <= (0 if k==0 else b**k)*mass(a,b),
                  'range_width_controls_full_signed_measure')
        # g=1 on [0,a] and at b, zero on (a,b) attains the bound.
        check((b**3-a**3)+(b-a)*a*a == mass(a,b),
              'bounded_source_attains_sharp_constant')
a,b=F(1),F(4)
extra=b**3/F(27)-b*a*a+2*a**3
check(extra == F(10,27), 'outside_domain_additional_positive_mass')
check(mass(a,b)+extra == F(1792,27), 'outside_domain_exact_total_variation')
check(mass(a,b)+extra > mass(a,b), 'b_le_three_a_is_necessary_for_simple_bound')

Q,P=int(d['physical_cusp_denominator']),int(d['physical_cusp_numerator'])
W=pow(P,-1,Q)
check((P*W)%Q == 1, 'full_physical_modular_inverse')
check(math.gcd(P,Q)==1, 'full_physical_cusp_reduced')
vl=arb(d['remaining_root_offset_over_cusp_radius'][0])/2
vu=arb(d['remaining_root_offset_over_cusp_radius'][1])/2
L,U=F(17,5),F(33,5)
check(ball(L)<vl and vu<ball(U), 'saved_actual_root_band_enclosed')
check(U<3*L, 'entire_band_satisfies_pair_domain')
wlo=arb(W)/Q+1/vu; whi=arb(W)/Q+1/vl
check(wlo>1 and whi<2, 'full_reciprocal_band_no_integer_seam')
Ylo=arb(d['Y'][0]).lower(); Yhi=arb(d['Y'][1]).upper()
D=arb.pi()**2/24
B=4*D*ball(U)**2
check(B<72,'complete_smooth_pair_secant_debit_below_72')
check(arb(Q).log()+2<3281,'elementary_physical_secant_debit_below_3281')
force=(Q*(Ylo-14-arb(Q).log()-2)-B)/ball(U)
check(force>arb('3.84e4054'),'negative_reciprocal_force_exceeds_3_84e4054')

# Exact original-source affine countermodel: r=y*+5/Q^2. Only a supplier
# insufficiency witness; this affine S is NOT the fixed autocorrelation graph.
r=F(P,Q)+F(5,Q*Q)
qr=r.denominator
check(math.gcd(P*Q+5,Q*Q)==1 and qr==Q*Q,
      'interior_countermodel_rational_has_full_squared_denominator')
check(vl<5 and 5<vu,'countermodel_center_inside_saved_root_band')
h=ball(F(5,Q*Q))
centerlo=-5*Yhi/(arb(Q)**2)
centerhi=-5*Ylo/(arb(Q)**2)
anchorlo=arb(d['signed_F_at_secondary_cusp'][0]).lower()
anchorhi=arb(d['signed_F_at_secondary_cusp'][1]).upper()
Cr=2*arb(qr).log()+arb(17)/4
# t1=exp(-qr*(Y-Cr-2)); t0=exp(-qr*(Y+Cr+2)).
# Compare logarithms; do not numerically form a doubly enormous tiny number.
logt1inv=qr*(Ylo-Cr-2)
cusp_radius=F(1,2*qr*qr)
margin=(ball(5)-vl).min(vu-ball(5))/(arb(Q)**2)
check(Ylo>Cr+2,'countermodel_t0_less_than_t1')
check(logt1inv > -ball(cusp_radius).log(),'both_model_scales_in_complete_cusp_domain')
check(logt1inv > -(margin/2).log(),'three_model_roots_stay_inside_original_band')
check(logt1inv > arb('1e5479'),'countermodel_scales_exponentially_smaller_than_pair_budgets')
# t0<t1<1/(2 qr^2); use this certified coarse bound to enclose the same anchor.
anchor_model_lo=centerlo-omega(h)-ball(cusp_radius)
anchor_model_hi=centerhi+omega(h)
check(anchorlo<anchor_model_lo and anchor_model_hi<anchorhi,
      'same_signed_common_anchor_interval_contains_affine_countermodel')
# All pointwise signs follow from the complete cusp supplier. Check the
# symbolic coefficients exactly, including the same NONZERO anchor shift.
for y in range(3,30):
    for c in range(1,y-1):
        check(-1-y+(y+c+2)-c==1,'inner_left_sign_coefficient')
        check(-y+(y-c-2)+c==-2,'outer_left_sign_coefficient')
        check(-1+y+(y+c+2)-c==2*y+1,'right_sign_coefficient')

# Complete rational Phi values, including all infinite tails via Hurwitz zeta.
# The fixture checks the pair estimate on the literal Bernoulli source,
# conditional on BBLS for expressing the full remainder.
ctx.prec=240
@lru_cache(maxsize=None)
def phi(x):
    x=F(x)%1; den=x.denominator; result=arb(0)
    for j in range(1,den+1):
        u=(j*x)%1
        result+=ball(u*u-u+F(1,6))*arb(2).zeta(ball(F(j,den)))/(den*den)
    return result

kap=(2*arb.pi()).log()-arb.const_euler()
fixture_count=0
for q in range(2,9):
    for p in range(1,q):
        if math.gcd(p,q)>1: continue
        pinv=pow(p,-1,q)
        V=sum((ball(F((j*p)%q,q))*(arb.pi()*ball(F(j,q))).cos()/
               (arb.pi()*ball(F(j,q))).sin() for j in range(1,q)), arb(0))
        C=arb.pi()*V+kap-1
        def e(v):
            vv=ball(v)
            return vv*(vv.log()+C)-vv*vv/(2*q)
        def rem(v):
            return q**3*(phi(F(p,q)+v/(q*q))-phi(F(p,q)))-e(v)
        for a,b in ((F(1),F(3,2)),(F(2),F(3)),(F(3),F(5))):
            gdiff=phi(F(pinv,q)+1/b)-phi(F(pinv,q)+1/a)
            epsilon=rem(b)-rem(a)-ball(a**3)*gdiff
            check(abs(epsilon)<arb.pi()**2/24*ball(mass(a,b)),
                  'literal_complete_source_pair_bound')
            fixture_count+=1

ctx.prec=512
result={
 'scope':'conditional written mathematics and finite diagnostics, not Lean/kernel acceptance',
 'fixed_trureturing_input':'13c555578ff0541c64a7c560649eb7989b488d94',
 'r541_result_sha256':hashlib.sha256(OLD.read_bytes()).hexdigest(),
 'saved_scaled_actual_root_band':[out(vl),out(vu)],
 'full_physical_inverse_phase':out(arb(W)/Q),
 'full_reciprocal_source_band':[out(wlo),out(whi)],
 'uniform_smooth_secant_debit':out(B),
 'necessary_negative_reciprocal_secant_magnitude_lower':out(force),
 'countermodel_center_scaled_offset':'5',
 'countermodel_full_reduced_denominator_digits':len(str(qr)),
 'countermodel_full_reduced_denominator_is_Q_squared':True,
 'countermodel_same_anchor_enclosure':[out(anchor_model_lo),out(anchor_model_hi)],
 'countermodel_cusp_constant':out(Cr),
 'countermodel_log_inverse_outer_scale_lower':out(logt1inv),
 'countermodel_has_three_roots_conditional_on_complete_cusp_supplier':True,
 'countermodel_is_original_fixed_physical_graph':False,
 'original_root_existence_or_exclusion_established':False,
 'original_cutoff_anchor_source_and_error_budgets_replaced':False,
 'improvement_over_r540_gap_bound_claimed':False,
 'literal_complete_rational_pair_fixtures':fixture_count,
 'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())
}
(HERE/'complete_pair_remainder.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:result[k] for k in ('uniform_smooth_secant_debit',
 'necessary_negative_reciprocal_secant_magnitude_lower',
 'countermodel_same_anchor_enclosure','countermodel_log_inverse_outer_scale_lower',
 'literal_complete_rational_pair_fixtures','total_assertions')}))
