"""Independent direct endpoints for the complete second right coset.

Finite Arb diagnostics; all original infinite realization premises remain.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import sys, json, hashlib
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
counts=Counter()
def ck(p,k):
    assert p,k
    counts[k]+=1
def sh(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p): return json.loads((ROOT/p).read_text())
def ab(f):
    f=F(f)
    return arb(f.numerator)/f.denominator
def en(a): return a.str(190,more=True)
ctx.prec=60000
prior=rd('r741/right_discrete.json')
node=rd('r665/acquired_node.json')
src=rd('r696/refined_source.json')
inp=rd('r519/input.json')
sm=rd('r519/smooth.json')
phy=rd('r558/joint_supplier.json')
native=rd('r611/native_child.json')
for p,h in prior['dependency_sha256'].items(): ck(sh(ROOT/p)==h,'prior_direct_dependency_hash')
ck(sh(ROOT/'r741/right_discrete.py')==prior['program_sha256'],'prior_program_hash')
ck(sh(ROOT/'r665/acquire_one_node.py')==node['program_sha256'],'actual_acquired_program_hash')
ck(sh(ROOT/'r519/input.json')==node['input_sha256'],'actual_acquired_input_hash')
yc=F(int(inp['y_num']),int(inp['y_den']))
a=F(int(inp['a_num']),int(inp['a_den']))
ck(a==-2*(1/(yc+F(1,1000))+1/(yc+F(2,2001))) and abs(a)<1,'full_original_denominators_and_a_domain')
ck(yc%1==F(int(inp['A']),int(inp['S'])),'actual_original_phase')
ck(node['j']==2355 and F(node['coordinate'])==F(2355,360) and F(node['weight'])==F(1,360),'actual_acquired_endpoint_coordinate_weight')
ck(node['K_bits']==488 and node['remaining_indices']=='2357,2359,...','historical_cutoff_and_strict_remaining_coset')
original=prior['all_twenty_original_components']
ck(original==src['error_components'] and len(original)==20,'unchanged_twenty_original_occurrences')
ck(prior['four_untouched_components']['second_odd_right']==original['second_odd_right']==node['new_complete_half_line'],'exact_current_second_right_supplier_matches_acquired_bank')
ck(prior['K_bits']==488 and prior['global_integrand_K_bits']==496,'full_historical_source_not_increment')
# Rational diagnostics support the algebraic inequalities used in the written proof.
for den in range(1,37):
    for num in range(den+1):
        v=F(num,den)
        b2=v*v-v+F(1,6)
        b3=v*(v-F(1,2))*(v-1)
        ck(0<=v*(1-v)<=F(1,4) and abs(v-F(1,2))<=F(1,2),'unit_interval_factor_controls')
        ck(abs(b2)<=F(1,6) and abs(b3)<=F(1,8),'Bernoulli_polynomial_controls')
        for aa in [F(-1),F(-1,7),F(0),F(1)]:
            for n in [1,2,11]:
                ck(abs(n*b2-aa*b3/3)/2<=F(5,48)*n,'literal_half_cubic_coefficient_controls')
T=(arb(2355)/360).exp()
s,w,C=arb(1)/180,arb(1)/360,arb(5)/48
q=(3*s-T*s.expm1()).exp()
def g(t): return t**3*(-t).exp()/(1-(-t).exp())**2
rho=w*C*g(T)*q/(1-q)
oldrad=arb(node['new_complete_half_line']).upper()
ck(T>3 and s>0 and 0<q<1 and 0<rho<oldrad,'complete_strict_geometric_tail_improves_supplier')
# The inherited bound is half of the uniform integral envelope at this log spacing.
integ=w*C/s*(-T).exp()*(T*T+2*T+2)/(1-(-T).exp())**2
ck(arb(node['new_complete_half_line']).contains(integ),'old_integral_radius_recomputed')
for k in [1,2,3,7,16,32,64,100]:
    tk=T*(k*s).exp()
    ck(2355+2*k>=2357 and (2355+2*k)%2==1,'strict_original_coset_indices')
    ck(g(tk)<g(T)*q**k,'strict_geometric_point_majorant_controls')
for n in [1,2,3,9,32,64]:
    part=sum((w*C*g(T)*q**k for k in range(1,n+1)),arb(0))
    rest=w*C*g(T)*q**(n+1)/(1-q)
    ck((part+rest).overlaps(rho),'complete_geometric_partition_controls')
first=T*s.exp()
sharper=w*C*g(first)/(1-(3*s-first*s.expm1()).exp())
ck(0<sharper<rho,'first_omitted_tighter_cap_diagnostic')
# Direct endpoint accounting: no old rounded F endpoint is radius-shifted.
signed=prior['retained_twelve_signed_occurrences']
three={k:v for k,v in prior['four_untouched_components'].items() if k!='second_odd_right'}
ck(len(signed)==12 and len(three)==3 and set(signed)|set(three)|{'source','odd_left','second_odd_left','odd_right','second_odd_right'}==set(original),'twenty_occurrences_disjoint_complete')
centers=[arb(src['finite_grid'])]+[arb(v[0]) for v in signed.values()]
centers += [arb(prior[k]) for k in ['LEFT224_head_retained','RIGHT96_head_retained','signed32_head_retained']]
center_lo=sum((v.lower() for v in centers),arb(0))
center_hi=sum((v.upper() for v in centers),arb(0))
complement=sum((arb(v[1]).upper() for v in signed.values()),arb(0))
complement+=sum((arb(v).upper() for v in three.values()),arb(0))
for k in ['complete_composite_radius_retained','odd_left_cubic_remainder_retained','second_odd_left_cubic_remainder_retained','selected_complete_discrete_remainder']:
    complement+=arb(prior[k]).upper()
ck(src['serialized_finite_radius']==prior['finite_radius_retained'] and src['reverse_conversion_explicit_radius']==prior['reverse_conversion_explicit_radius_retained'],'complete_finite_serialization_and_reverse_conversion_retained')
chart=native['centers'][-1]
qd,qp=int(chart['q']),int(chart['qprev'])
u0=F(*map(int,chart['r']))*qd
ck(u0.denominator==1,'integral_chart_numerator')
u0=int(u0)
u1,rem=divmod(u0*qp+1,qd)
D=166884076*qd+34305871*qp
E=2768313*qd+569074*qp
P=166884076*u0+34305871*u1
R=2768313*u0+569074*u1
ck(rem==0 and u1*qd-u0*qp==1 and P*E-R*D==-1 and D>0 and E>0,'original_chart_determinant_and_orientation')
def x(v):
    v=F(v)
    return (P*v+R)/(D*v+E)
x0=x(1)
Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
d0=ab(x0-yc)
sc=arb(sm['original_window_coordinate'])
ck(Y.rad()<1 and -1<sc+Y*d0<1 and 2/Y<arb(1)/2,'reference_common_convex_window')
ck(sm['smooth_floor_places']==4037,'smooth_floor_precision_retained')
sl=ab(F(int(sm['smooth_floor']),10**4037))
su=ab(F(int(sm['smooth_floor'])+1,10**4037))
green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
transport=(abs(d0)*(arb(31)/2-abs(d0).log())).upper()
def levels(radius):
    source_lo=center_lo-complement-radius
    source_hi=center_hi+complement+radius
    lo=sl-source_hi+(Y*d0).lower()-green-transport
    hi=su-source_lo+(Y*d0).upper()+green+transport
    return lo,hi,source_lo,source_hi
lo,hi,slo,shi=levels(rho.upper())
plo,phi,_,_=levels(oldrad)
for v,saved in zip([plo,phi],prior['complete_parent_level_bounds'],strict=True):
    ck(abs(v-arb(saved))<arb('2e-302'),'complete_prior_interval_reproduced_from_suppliers')
ck(plo<lo<hi<phi<0,'complete_physical_subtraction_nested')
m,M=Y-1-5/Y,Y+1+5/Y
ck(arb(1)/2-m<arb('1e-300').log(),'both_uniform_transport_costs_charged')
anchors=[]
for v in map(F,['1/2','501/1000','101/200','13/25','14/27','15/29','16/31']):
    r=x(v)
    delta=r-x0
    ck(delta==(1-v)/((D*v+E)*(D+E))>0,'full_denominator_displacement_exact')
    dd=ab(delta)
    coordinate=sc+Y*ab(r-yc)
    ck(-1<coordinate<1 and 0<dd<arb(1)/2,'anchor_same_original_window')
    omega=dd*(arb(3)/2-dd.log())
    lower=lo+m*dd-omega
    upper=hi+M*dd+omega
    uniform_lo=lower-arb('1e-300')
    uniform_hi=upper+arb('1e-300')
    if v==F(1,2): ck(uniform_lo>0,'half_uniform_positive')
    if v==F(14,27): ck(uniform_hi<0,'fourteen_twentysevenths_uniform_negative')
    floor=su-center_lo+(Y*d0).upper()+green+transport+complement+(M*dd).upper()+omega.upper()-rho.upper()
    arg=(1000*r+1)/(2001*r+2)
    ck(r.denominator==D*v.numerator+E*v.denominator,'full_reduced_physical_denominator')
    anchors.append({'v':str(v),'lower':en(lower.lower()),'upper':en(upper.upper()),'uniform_right_lower':en(uniform_lo.lower()),'uniform_left_upper':en(uniform_hi.upper()),'fixed_second_right_only_certificate_floor':en(floor.lower()),'distance':en(dd),'window_coordinate':en(coordinate),'denominator_digits':[len(str(r.denominator)),len(str(arg.denominator))]})
paths=['r741/right_discrete.json','r741/right_discrete.py','r665/acquired_node.json','r665/acquire_one_node.py','r696/refined_source.json','r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
out={'scope':'independent complete historical second odd right tail and full physical endpoints','program_sha256':sh(Path(__file__)),'dependency_sha256':{p:sh(ROOT/p) for p in paths},'last_acquired_j':2355,'first_strict_remaining_j':2357,'index_step':2,'weight':'1/360','effective_log_spacing':'1/180','actual_historical_K_bits':488,'new_node_count':0,'existing_signed_node_not_readded':True,'T':en(T),'q':en(q),'selected_complete_discrete_remainder':en(rho),'old_complete_remainder':en(oldrad),'radius_ratio':en(rho/oldrad),'first_omitted_cap_diagnostic_only':en(sharper),'complete_source_bounds':[en(slo.lower()),en(shi.upper())],'complete_parent_level_bounds':[en(lo.lower()),en(hi.upper())],'point_width_ratio':en((hi-lo)/(phi-plo)),'anchor_rows':anchors,'twenty_original_occurrences_retained':True,'both_actual_roots_in_same_window_required':True,'both_original_equations_required':True,'literal_N':'ceil(1/(2Delta))','both_anchored_errors_retained':True,'retained_gap_barrier':prior['retained_gap_barrier'],'universal_prefix_validity_verified':False,'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'verified_milestone_delta':0,'shift61_used':False,'checks':dict(counts),'total_checks':sum(counts.values())}
(HERE/'second_right_review.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:out[k] for k in ['T','q','selected_complete_discrete_remainder','radius_ratio','complete_parent_level_bounds','point_width_ratio','anchor_rows','total_checks']},indent=2))
print('SOURCE_SHA256',sh(Path(__file__)))
print('RESULT_SHA256',sh(HERE/'second_right_review.json'))
