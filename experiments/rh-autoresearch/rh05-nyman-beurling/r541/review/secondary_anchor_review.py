"""Independent complete physical rational-cusp anchor audit.

Conditional on inherited complete source reconstruction and smooth slope.
No Lean/kernel verification and no root acquisition.
"""
from pathlib import Path
from fractions import Fraction as F
from math import gcd
from collections import Counter
import hashlib, json, sys
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
ctx.prec=20000
HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]
C=Counter()
def ck(x,k):
 assert x,k
 C[k]+=1
def rd(name):return json.loads((BASE/'r519'/name).read_text())
def bh(x):return arb(x.numerator)/x.denominator
def out(x):return [x.lower().str(70),x.upper().str(70)]
def sh(p):return hashlib.sha256(p.read_bytes()).hexdigest()
inp,sm,src,prior=[rd(n) for n in ('input.json','smooth.json','source704.json','anchor_exclusion.json')]
ck(src['input_sha256']==sm['input_sha256']==sh(BASE/'r519/input.json'),'same_original_physical_input')
ck(prior['source_sha256']==sh(BASE/'r519/source704.json'),'same_complete_source_file')
ck(len(src['error_components'])==4,'four_source_components')
finite=arb(src['approximation'])
ck(finite.rad()>=arb(src['arithmetic_radius']).upper(),'arithmetic_inside_serialized_ball')
source_radius=max(arb(src['analytic_radius']).upper(),sum((arb(v).upper() for v in src['error_components'].values()),arb(0)).upper())
source=finite+arb(0,source_radius)
scale=arb(10)**sm['smooth_floor_places']; idx=int(sm['smooth_floor'])
smooth=arb(2*idx+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
ck(smooth.overlaps(arb(sm['Csm'])),'same_original_smooth_floor')
green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
R=smooth-source
Fanchor=R+arb(0,green)
ck(Fanchor.overlaps(arb(prior['F'])) and Fanchor<0,'original_signed_anchor_with_complete_error')
Y=(arb(sm['log10_Y'])*arb(10).log()).exp()
qc,rc,pn,pp,mi=[int(inp[k]) for k in ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer')]
ck(pp*qc-pn*rc==1,'original_physical_determinant')
c=F(int(inp['s_num']),int(inp['s_den']))
yc=F(int(inp['y_num']),int(inp['y_den']))
od=prior['surviving_root_candidate_odd_chart']
p0,p1,q0,q1=map(int,od['matrix'])
S0,S1=int(od['physical_denominator']),int(od['physical_affine_slope'])
ck(p1*q0-p0*q1==-1,'odd_chart_determinant')
ck((S0,S1)==(qc*q0+rc*p0,qc*q1+rc*p1),'literal_full_denominator_coefficients')
def tz(z):return (p0+p1*z)/(q0+q1*z)
def ts(s):return tz((1+s)/(2+s))
def phys(t):return mi+(pn+pp*t)/(qc+rc*t)
def ys(s):return phys(ts(s))
ck(phys(c)==yc,'original_anchor_exact')
r=F(253213163,1337468359)
a=F(21618869703616786,114190565148191607)
b=F(43237739407233574,228381130296383213)
ck(a<r<b,'cusp_inside_same_terminal_box')
ystar=ys(r); gap=ystar-yc
ck(gap>0,'cusp_right_of_original_anchor')
qs=(2*S0+S1)*r.denominator+(S0+S1)*r.numerator
ck(ystar.denominator==qs,'full_physical_cusp_denominator_without_cancellation')
ck(qs!=r.denominator,'terminal_denominator_not_physical')
# Full original anchor-to-cusp transport. This uses a global source modulus,
# not the force bound known only between two hypothetical actual roots.
h=bh(gap)
phi_error=h*((1/h).log()+arb(3)/2)
slope_error=14*h
transport_error=phi_error+slope_error
Fcusp=Fanchor+Y*h+arb(0,transport_error.upper())
Rphys=1/(2*arb(qs)**2)
Cq=2*arb(qs).log()+arb(17)/4
m=Y.lower()-14; M=Y.upper()+14
ck(m>Cq,'physical_smooth_slope_above_complete_cusp_error')
# Physical orientation reversed; negative offset corresponds to terminal s>r.
lo=ys(b)-ystar; hi=ys(a)-ystar
ck(lo<0<hi,'unchanged_candidate_has_both_physical_sides')
ck(abs(lo)>F(1,2*qs*qs),'left_candidate_endpoint_outside_cusp_domain')
ck(abs(hi)>F(1,2*qs*qs),'right_candidate_endpoint_outside_cusp_domain')
ck(Fcusp<0,'secondary_cusp_negative_residual')
# A negative anchor excludes the LEFT physical cusp provided its strict
# margin exceeds the maximal adverse h log(1/h) gain. Safe bound 1/(e*q).
Amin=-Fcusp.upper()
ck(Amin*qs>1,'negative_anchor_left_cusp_exclusion_strict_margin')
# Right physical candidates require A~Y*h. Does the local right endpoint
# acquire enough drift? Use a simple stronger bound requiring no log term.
right_endpoint=bh(hi)
right_upper=Fcusp.upper()+M*right_endpoint+right_endpoint*((1/right_endpoint).log()/qs+Cq)
ck(right_upper>0,'far_candidate_right_endpoint_not_excluded')
right_cusp_upper=Fcusp.upper()+M*Rphys+Rphys*((1/Rphys).log()/qs+Cq)
ck(right_cusp_upper<0,'complete_right_cusp_domain_root_free')
# Global complete-source branch consumption, independently checked from
# F=S-Phi, with |Delta Phi| <= h(log(1/h)+3/2). It does not extend
# the rational-cusp theorem beyond its radius.
Amax=-Fcusp.lower()
ck(Amin*m>1,'entire_physical_left_branch_excluded_by_global_modulus')
# For m>=2, max_{h>0} h(log(1/h)+3/2-m)=exp(1/2-m)<1/m.
ck(m>2,'global_left_gain_comparison_premise')
rho=6*Rphys
omega=lambda h:h*((1/h).log()+arb(3)/2)
right_debit=M*rho+omega(rho)
ck(right_debit<Amin,'right_root_free_radius_six_cusps')
L=(1/rho).log()+arb(3)/2
ck(m>L,'strict_root_localization_denominator')
rootlo=Amin/(M+L)
roothi=Amax/(m-L)
ck(rootlo>rho,'remaining_right_roots_outside_acquired_cusp_disk')
ck(roothi<bh(hi),'remaining_right_roots_inside_original_candidate')
D0,D1=2*S0+S1,S0+S1
Sstar=bh(D0+D1*r)
def inv_offset(h):return (bh(r)-h*Sstar*D0)/(1+h*Sstar*D1)
slo,shi=inv_offset(roothi),inv_offset(rootlo)
ck(bh(a)<slo and slo<shi and shi<bh(r),'reconstructed_terminal_root_box_strictly_below_rstar')
ck(bh(r)<bh(b),'complementary_terminal_branch_retained_and_excluded')
# Compare independently retained r539 absolute band. It is entirely on the
# same physical right side, so exclusion does not acquire a missing root.
old=json.loads((BASE/'r539/cusp_root_certificate.json').read_text())
old_lo,old_hi=[arb(x) for x in old['root_offset_from_negative_anchor_bounds']]
ck(old_lo>h+Rphys,'prior_surviving_band_is_already_outside_secondary_cusp')
# Source-fidelity control at q=1. BBLS Proposition 77 retains a LINEAR
# (kappa-1)t term; the extra trailing t in printed Proposition 78 would
# change this into a quadratic term. Complete residue-class Hurwitz sums
# independently distinguish those formulas with the full cubic remainder.
ctx.prec=400
negative_kernel_mass=F(1,54)
positive_kernel_mass=F(14,27)
ck(2*(negative_kernel_mass+positive_kernel_mass)==F(29,27),
   'complete_reciprocal_kernel_absolute_mass')
ck((1+F(29,27))/24==F(7,81),'complete_q_one_cubic_error_coefficient')
def full_rational_phi(t):
 t=F(t)%1
 q=t.denominator
 return sum((bh((F(j)*t%1)**2-(F(j)*t%1)+F(1,6))*
             arb(2).zeta(bh(F(j,q)))/(q*q) for j in range(1,q+1)),arb(0))
pi=arb.pi()
kappa=(2*pi).log()-arb.const_euler()
phi_zero=pi*pi/36
ck(full_rational_phi(F(0)).overlaps(phi_zero),'complete_integer_source_normalization')
source_cases=[]
for den in (16,32,64):
 t=bh(F(1,den))
 delta=full_rational_phi(F(1,den))-phi_zero
 linear=t*t.log()+(kappa-1)*t-t*t/2
 extra_t=t*t.log()+(kappa-1)*t*t-t*t/2
 cubic=7*pi*pi*t**3/81
 correct_error=delta-linear
 incorrect_error=delta-extra_t
 ck(abs(correct_error)<cubic,'correct_q_one_linear_expansion_with_complete_cubic_error')
 ck(abs(incorrect_error)>cubic,'printed_extra_t_expansion_contradicts_complete_source')
 source_cases.append({'t':f'1/{den}','full_phi_difference':out(delta),
  'linear_formula_remainder':out(correct_error),
  'complete_cubic_bound':out(cubic),
  'extra_t_formula_remainder':out(incorrect_error),
  'absolute_extra_t_error_over_cubic_bound':out(abs(incorrect_error)/cubic)})
source_fidelity={'source':'BBLS arXiv:math/0306251v1, printed p.35, Proposition 77',
 'primary_pdf_sha256':'4c786619a6d2a81b1de6808f489a8a4f8c85de42d4a50d5c20f58f4a518fd9f9',
 'q_one_literal_expansion':'Phi(t)-Phi(0)=t log t+(kappa-1)t-t^2/2+R',
 'full_cubic_bound':'abs(R)<=(7*pi^2/81)*t^3',
 'complete_Delta_bound':'abs(Phi(t)-Phi(0))<=pi^2/24',
 'complete_integral_absolute_mass':'2*integral_0^1 v*abs(3v-1)dv=29/27',
 'reciprocal_argument':'1/t, not t',
 'printed_proposition_78_extra_t_used':False,'directed_complete_source_controls':source_cases}
ctx.prec=20000
res={
 'scope':'conditional written mathematics; no Lean/kernel acceptance',
 'original_anchor_F':out(Fanchor),'original_anchor_R':out(R),
 'source_radius_used':out(source_radius),'green_radius_used':out(green),
 'all_four_source_error_components':src['error_components'],
 'Y':out(Y),'rstar':str(r),'physical_Qstar_digits':len(str(qs)),
 'physical_Qstar':arb(qs).str(75),'physical_cusp_radius':out(Rphys),
 'cusp_offset_from_original_anchor':out(h),'complete_phi_transport_bound':out(phi_error),
 'complete_smooth_transport_bound':out(slope_error),'secondary_physical_F':out(Fcusp),
 'secondary_residual_center_scaled_by_1e216':out(Fcusp*arb(10)**216),
 'full_physical_candidate_relative_to_cusp':[out(bh(lo)),out(bh(hi))],
 'left_candidate_endpoint_radius_ratio':out(bh(-lo)/Rphys),
 'right_candidate_endpoint_radius_ratio':out(bh(hi)/Rphys),
 'negative_left_exclusion_margin_times_Qstar':out(Amin*qs),
 'C_Qstar':out(Cq),'right_candidate_maximum_upper_envelope':out(right_upper),'right_cusp_domain_upper_envelope':out(right_cusp_upper),
 'full_original_window_cusp_coordinate':out(arb(sm['original_window_coordinate'])+Y*h),
 'global_left_exclusion_margin_times_m':out(Amin*m),
 'six_cusp_right_debit':out(right_debit),
 'six_cusp_right_debit_over_Amin':out(right_debit/Amin),
 'right_root_distance_bounds':[out(rootlo),out(roothi)],
 'right_root_distance_over_cusp_radius':[out(rootlo/Rphys),out(roothi/Rphys)],
 'terminal_root_coordinate_bounds':[out(slo),out(shi)],
 'full_cusp_denominator_sha256':hashlib.sha256(str(qs).encode()).hexdigest(),
 'source_fidelity_diagnostics':source_fidelity,
 'assertions':dict(C),'total_assertions':sum(C.values()),
 'root_acquired':False,'uniqueness':False,'Lean_verified':False
}
(HERE/'secondary_anchor_review.json').write_text(json.dumps(res,indent=2)+'\n')
for k in ['secondary_physical_F','physical_Qstar','physical_cusp_radius','full_physical_candidate_relative_to_cusp','left_candidate_endpoint_radius_ratio','right_candidate_endpoint_radius_ratio','right_candidate_maximum_upper_envelope','right_root_distance_bounds','right_root_distance_over_cusp_radius','terminal_root_coordinate_bounds','six_cusp_right_debit_over_Amin','total_assertions']:print(k,res[k])
