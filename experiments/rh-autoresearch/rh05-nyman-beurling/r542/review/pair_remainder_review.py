"""Independent exact two-point signed-measure and physical-scaling checks.

The BBLS identity and the original graph's smooth-slope supplier are premises.
No numerical check establishes actual roots, exclusion, or Lean acceptance.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
ctx.prec=1000
HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]
C=Counter()
def ck(v,k):
 assert v,k
 C[k]+=1
def rd(p):return json.loads(p.read_text())
def ball(x):
 x=F(x);return arb(x.numerator)/x.denominator
def out(x):return [x.lower().str(65),x.upper().str(65)]
def mass(a,b):return (b-a)*(b*b+a*b+2*a*a)
def primitive(t,b,k,scale):
 return (3*t**(k+3)/F(k+3)-b*t**(k+2)/F(k+2))/scale
# Exact tests use independently integrated monomials, not the claimed bound.
for ad in range(1,13):
 for an in range(1,12):
  a=F(an,ad)
  for bn in range(1,19):
   b=a*(1+F(bn,10))
   ck(b<=3*a,'valid_threefold_domain')
   pos=b**3-a**3+(b-a)*a*a
   neg=2*(primitive(b,b,0,F(1))-primitive(a,b,0,F(1)))
   ck(pos==neg==mass(a,b),'signed_mass_equal_exact')
   # g=1 on [0,a] and at b, g=0 on (a,b) attains the general bounded-source maximum.
   Ra=a**3-2*primitive(a,a,0,F(1))
   Rb=b**3-2*primitive(a,b,0,F(1))
   ck(Rb-Ra==mass(a,b),'bounded_source_extremizer_exact')
   for k in range(0,7):
    scale=b**k
    ga=(a/b)**k;gb=F(1)
    Rva=a**3*ga-2*primitive(a,a,k,scale)
    Rvb=b**3*gb-2*primitive(b,b,k,scale)
    eps=(b**3-a**3)*gb+2*(b-a)*a**(k+2)/F(k+2)/scale-2*(primitive(b,b,k,scale)-primitive(a,b,k,scale))
    ck(Rvb-Rva-a**3*(gb-ga)==eps,'independent_polynomial_integral_decomposition')
    ck(abs(eps)<=mass(a,b),'range_one_bound_exact')
# The threefold restriction is essential for this exact simple mass.
a,b=F(1),F(4)
extra=b**3/F(27)-b*a*a+2*a**3
ck(extra==F(10,27)>0,'outside_domain_extra_positive_mass')
ck(mass(a,b)+extra==F(1792,27),'outside_domain_optimal_mass')
# Reconstruct the full physical rational from the unchanged original matrices.
inp=rd(BASE/'r519/input.json');old=rd(BASE/'r519/anchor_exclusion.json')
sm=rd(BASE/'r519/smooth.json');saved=rd(BASE/'r541/signed_secondary_cusp.json')
qc,rc,pn,pp,mi=[int(inp[k]) for k in ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer')]
p0,p1,q0,q1=map(int,old['surviving_root_candidate_odd_chart']['matrix'])
ck(pp*qc-pn*rc==1 and p1*q0-p0*q1==-1,'original_two_unimodular_matrices')
rstar=F(253213163,1337468359)
z=(1+rstar)/(2+rstar);t=(p0+p1*z)/(q0+q1*z)
y=mi+(pn+pp*t)/(qc+rc*t)
P,Q=y.numerator,y.denominator
S0,S1=qc*q0+rc*p0,qc*q1+rc*p1
ck(Q==(2*S0+S1)*rstar.denominator+(S0+S1)*rstar.numerator,'full_physical_denominator')
ck(P==int(saved['physical_cusp_numerator']) and Q==int(saved['physical_cusp_denominator']),'independent_physical_rational_matches_saved')
Pinv=pow(P,-1,Q)
ck((P*Pinv)%Q==1,'actual_modular_inverse_not_numerator')
omega=F(Pinv,Q)
# r541's directed root-offset enclosures, expanded outward by a rational grid.
vlow=F(3445,1000);vhigh=F(6576,1000)
hlo=arb(saved['remaining_positive_physical_root_offsets'][0])
hhi=arb(saved['remaining_positive_physical_root_offsets'][1])
vl,vh=hlo*Q*Q,hhi*Q*Q
ck(ball(vlow)<vl and vh<ball(vhigh),'saved_actual_root_band_inside_simple_scaled_band')
ck(vhigh<3*vlow,'whole_band_obeys_threefold_domain')
xlo=ball(omega)+1/ball(vhigh);xhi=ball(omega)+1/ball(vlow)
ck(1<xlo and xhi<2,'reciprocal_band_above_one_without_integer_seam')
Y=(arb(sm['log10_Y'])*arb(10).log()).exp()
D=arb.pi()**2/24
kappa=(2*arb.pi()).log()-arb.const_euler()
ck(1<kappa and kappa<2,'kappa_coarse_bound')
U=ball(vhigh)
# |Esec|/Q <= log Q + 2 follows from cotangent pairing and Q>=10.
ck(arb(Q)>10 and U<7 and U.log()<2,'elementary_secant_bound_domain')
ck(4/arb(Q)+U/(arb(Q)**2)<1,'elementary_bound_finite_remainder')
force=(arb(Q)*(Y-14-arb(Q).log()-2)-4*D*U**2)/U
ck(force>arb(38)*arb(10)**4053,'uniform_reciprocal_negative_force_exceeds_3_8e4054')
ck(force<arb(39)*arb(10)**4053,'uniform_reciprocal_force_below_3_9e4054')
ck(4*D*U**2<72,'complete_pair_smooth_error_coefficient_below_72')
# Reciprocal order and exact separation scaling, independently checked at sample rational offsets.
for ia in range(1,30):
 a=vlow+(vhigh-vlow)*F(ia,31)
 b=a+(vhigh-a)/F(7)
 xa=omega+1/a;xb=omega+1/b
 ck(xb<xa and xa-xb==(b-a)/(a*b),'reciprocal_order_and_pair_gap')
 ck((b-a)/(Q*Q)==a*b*(xa-xb)/(Q*Q),'actual_physical_gap_preserved')
# Literal-source affine countermodel: three roots under the same coarse
# source, slope and anchor-interval data. It is not the original physical S.
from math import gcd
rcusp=y+F(5,Q*Q)
qr=rcusp.denominator
ck(qr==Q*Q and gcd(P*Q+5,Q*Q)==1,'countermodel_full_reduced_cusp_denominator')
Cr=2*arb(qr).log()+arb(17)/4
ck(Y>Cr+2,'countermodel_positive_exponential_scales')
logt1=arb(qr)*(Y-Cr-2)
ck(logt1>(2*arb(qr)**2).log(),'both_test_scales_in_full_rational_cusp_domain')
ck(logt1>(100*arb(Q)**2).log(),'both_test_scales_inside_root_band_margin')
ck(vl<arb(499)/100 and arb(501)/100<vh,'countermodel_three_root_neighborhood_inside_saved_band')
anchorcenter=-5*Y/arb(Q)**2
h=5/arb(Q)**2
anchorerror=h*((1/h).log()+arb(3)/2)+1/(100*arb(Q)**2)
anchorlow=arb(saved['signed_F_at_secondary_cusp'][0]).lower()
anchorhigh=arb(saved['signed_F_at_secondary_cusp'][1]).upper()
ck(anchorlow<anchorcenter-anchorerror and anchorcenter+anchorerror<anchorhigh,
   'countermodel_anchor_inside_complete_saved_interval')
# The cusp inequalities give normalized exact test-point signs using
# log(1/t0)/qr=Y+Cr+2 and log(1/t1)/qr=Y-Cr-2.
for yy in range(20,80):
 for cc in range(1,10):
  ck(-1-yy+(yy+cc+2)-cc==1,'left_near_point_positive_sign')
  ck(-yy+(yy-cc-2)+cc==-2,'left_far_point_negative_slope_sign')
  ck(-1+yy+(yy+cc+2)-cc==2*yy+1>0,'right_near_point_positive_sign')
res={'scope' :'independent conditional written mathematics; no Lean or actual root acquisition',
 'fixed_trureturing_input':'13c555578ff0541c64a7c560649eb7989b488d94',
 'signed_mass_formula':'(b-a)*(b^2+a*b+2*a^2), for 0<a<b<=3a',
 'sharpness_scope':'all bounded sources of range width one; not asserted sharp for Bernoulli source',
 'threefold_failure_fixture':{'a':'1','b':'4','extra_positive_mass':'10/27','optimal_mass':'1792/27'},
 'full_physical_denominator_digits':len(str(Q)),
 'full_physical_Q':out(arb(Q)),'physical_modular_inverse_phase':out(ball(omega)),
 'scaled_actual_root_band': [out(vl),out(vh)],
 'simple_scaled_band':['3445/1000','6576/1000'],
 'reciprocal_phase_band':[out(xlo),out(xhi)],
 'complete_pair_smooth_error_coefficient_upper':out(4*D*U**2),
 'uniform_negative_reciprocal_secant_magnitude_lower':out(force),
 'original_Y':out(Y),'original_common_anchor_must_be_retained':True,
 'countermodel':{'same_literal_Phi':True,'same_Y_slope':True,'same_anchor_interval':True,'same_actual_anchor_value_not_claimed':True,'original_physical_S_not_reconstructed':True,'number_of_IVT_root_intervals':3,'cusp_denominator_is_Q_squared':True,'anchor_center':out(anchorcenter),'anchor_error_upper':out(anchorerror),'log_inverse_larger_scale':out(logt1)},
 'root_pair_exclusion_proved':False,'source_suppliers_compiled':False,
 'checks':dict(C),'total_assertions':sum(C.values())}
(HERE/'pair_remainder_review.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps({'total_assertions':sum(C.values()),'force':out(force),'scaled_band':[out(vl),out(vh)],'phase_band':[out(xlo),out(xhi)]},indent=2))
