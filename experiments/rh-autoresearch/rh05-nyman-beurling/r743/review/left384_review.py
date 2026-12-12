"""Independent strict LEFT384 interval and complete direct physical endpoints.
Finite directed support only; original universal suppliers remain assumptions.
"""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from importlib.util import spec_from_file_location, module_from_spec
import sys,json,hashlib
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
counts=Counter()
def ck(b,k):
    assert b,k
    counts[k]+=1
def rd(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(q):
    q=Q(q);return arb(q.numerator)/q.denominator
def en(v,n=190):return v.str(n,more=True)
def load(name,p):
    sp=spec_from_file_location(name,ROOT/p);m=module_from_spec(sp);sp.loader.exec_module(m);return m
ctx.prec=4096
prior=rd('r737/signed_composite_left.json')
current=rd('r742/second_right_discrete.json')
original=rd('r657/refined_source.json')
input=rd('r519/input.json')
src=rd('r696/refined_source.json')
right=rd('r735/signed_composite_right.json')
for doc in [prior,current]:
    for p,h in doc['dependency_sha256'].items():ck(sha(ROOT/p)==h,'inherited_direct_dependency_hash')
ck(sha(ROOT/'r737/signed_composite_left.py')==prior['program_sha256'],'LEFT224_program_hash')
ck(sha(ROOT/'r742/second_right_discrete.py')==current['program_sha256'],'R742_program_hash')
ck(prior['last_head_j']==-123460 and prior['first_strict_remaining_j']==-123461 and prior['cumulative_head_terms']==224,'LEFT224_endpoint')
ck(current['LEFT224_head_retained']==prior['signed_head'] and current['LEFT224_remainder_retained']==prior['selected_complete_remainder'],'complete_LEFT224_identity')
ck(current['RIGHT96_head_retained']==right['signed_head'] and current['RIGHT96_remainder_retained']==right['selected_complete_remainder'],'complete_RIGHT96_identity')
old64=rd('r736/signed_composite_left.json')
oldindices=set(range(original['first_j'],original['last_j']+1))|set(r['j'] for r in old64['nodes'])|set(r['j'] for r in prior['nodes'])
oldindices |= set(range(-120805,-120709))
newindices=list(range(-123461,-123621,-1))
ck(len(newindices)==160 and not oldindices.intersection(newindices),'exact160_disjoint_fresh_indices')
ck([r['j'] for r in prior['nodes']]==list(range(-123301,-123461,-1)),'retained_prior160_bank')
A,S=int(input['A']),int(input['S'])
yc=Q(int(input['y_num']),int(input['y_den']))
aq=Q(int(input['a_num']),int(input['a_den']))
ck(yc%1==Q(A,S) and aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'literal_source_phase_and_coefficient')
K,L=2**488,2**496
h=w=arb(1)/360
budget=load('ind_budget','r563/denominator_discrepancy.py')
bk,bl=budget.budget(Q(A,S),K),budget.budget(Q(A,S),L)
for N,b in [(K,bk),(L,bl)]:
    ck({k:str(v) for k,v in b.items()}==prior['prefix_budgets'][str(N)],'prefix_budgets_exactly_recomputed')
mu=ab(Q(1,6*S*S));a=ab(aq)
c2K,c2L=ab(bk['C2']),ab(bl['C2'])
c3=ab(bk['C3']+bl['C3'])
# One all-prefix C2L controls both original endpoints. Their full variation is at most 2 max(g).
def caps(t):
    direct=w*(mu*t/(2*h.expm1())+c2L*t*t/(arb(1).exp()*(2*h).expm1())+abs(a)*c3*t**3/(6*(3*h).expm1()))
    cubic_coeff=mu*arb(L*(L+1)-K*(K+1))/4+c2L*L+abs(a)*c3/6
    cubic=w*cubic_coeff*t**3/(3*h).expm1()
    separate_coeff=mu*arb(K*(K+1)+L*(L+1))/4+c2K*(arb(K)-arb(1)/2)+c2L*(arb(L)-arb(1)/2)+abs(a)*c3/6
    separate=w*separate_coeff*t**3/(3*h).expm1()
    return direct,cubic,separate
jet=load('ind_jet','r501/flattened_laplace.py')
je={N:jet.Evaluator(N+1,A,S) for N in [K,L]}
head=arb(0);nodes=[]
for j in newindices:
    t=(arb(j)/360).exp()
    v=w*t**3/2*(jet.extract(je[L].flattened(t),a)-jet.extract(je[K].flattened(t),a))
    direct,cubic,separate=caps(t)
    ck(v.rad()<arb('1e-900'),'high_precision_direct_node')
    point=mu*t/2+c2L*t*t/arb(1).exp()+abs(a)*c3*t**3/6
    ck(abs(v)<w*point,'node_under_direct_interval_envelope')
    vv=en(v,600);ck(arb(vv).contains(v),'outward_node_serialization')
    nodes.append({'j':j,'coordinate':str(Q(j,360)),'weight':'1/360','value':vv})
    head+=v
(HERE/'left384_review.json').write_text(json.dumps({'scope':'independent160 acquired nodes; complete consumer pending','program_sha256':sha(Path(__file__)),'nodes':nodes,'fresh_signed_head':en(head,600),'direct_interval_exact_remainder':en(direct),'global_interval_cubic_remainder':en(cubic)},indent=2)+'\n')
rho=direct.upper()
ck(direct<cubic and direct<separate,'direct_interval_cap_dominates_both_global_cubic_caps')
ck(arb(0,arb(prior['selected_complete_remainder']).upper()).contains(head+arb(0,rho)),'fresh160_plus_complete_strict_tail_inside_prior_tail')
fullhead=arb(prior['signed_head'])+head
# Finite bounded-prefix diagnostics for the exact interval Abel identity and total variation.
ctx.prec=384
for ell in range(2,27):
    for kay in sorted(set([1,ell//2,ell-1])):
        for tq in map(Q,['1/100','1/3','2','10']):
            t=ab(tq);g={n:arb(n)*(-arb(n)*t).exp() for n in range(kay+1,ell+1)}
            for kind in range(4):
                X=[Q(0)]+[Q((-1)**(n+kind)) if kind<2 else Q(((3*n+kind)%5)-2,2) for n in range(1,ell+1)]
                actual=sum((ab(X[n]-X[n-1])*g[n] for n in range(kay+1,ell+1)),arb(0))
                byparts=ab(X[ell])*g[ell]-ab(X[kay])*g[kay+1]+sum((ab(X[n])*(g[n]-g[n+1]) for n in range(kay+1,ell)),arb(0))
                ck(actual.overlaps(byparts) and abs(actual-byparts)<arb('1e-90'),'original_prefix_interval_Abel_identity')
                variation=g[ell]+g[kay+1]+sum((abs(g[n]-g[n+1]) for n in range(kay+1,ell)),arb(0))
                ck(abs(actual)<=variation or abs(abs(actual)-variation)<arb('1e-90'),'common_prefix_variation_bound')
                ck(variation<=arb(2)*ell or abs(variation-arb(2)*ell)<arb('1e-90'),'global_interval_cubic_variation')
                peak=2/(arb(1).exp()*t)
                ck(variation<peak or abs(variation-peak)<arb('1e-90'),'continuous_peak_variation_bound_including_integer_peak_equality')
ctx.prec=60000
# All20 original source occurrences: twelve signed, three whole, composite, four cosets.
errors=current['all_twenty_original_components']
signed=current['retained_twelve_signed_occurrences'];three=current['three_untouched_components']
ck(errors==src['error_components'] and len(errors)==20 and len(signed)==12 and len(three)==3,'all20_original_occurrences')
ck(set(signed)|set(three)|{'source','odd_left','second_odd_left','odd_right','second_odd_right'}==set(errors),'complete_disjoint_twenty_partition')
retained={k:original[k] for k in ['full_infinite_source_tail','increment_strip_discretization']}
rebuilt=sum((arb(original[k]) for k in ['full_infinite_source_tail','complete_left_increment_residual','complete_right_increment_residual','increment_strip_discretization']),arb(0))
surcharge=(max(arb(errors['source']).upper(),rebuilt.upper())-rebuilt.lower()).upper()
ck(arb(prior['serialization_surcharge']).contains(surcharge),'complete_serialization_surcharge')
composite=(sum((arb(v).upper() for v in retained.values()),arb(0))+arb(current['RIGHT96_remainder_retained']).upper()+rho+surcharge).upper()
centers=[arb(src['finite_grid'])]+[arb(v[0]) for v in signed.values()]+[fullhead,arb(current['RIGHT96_head_retained']),arb(current['signed32_head_retained'])]
centerlo=sum((v.lower() for v in centers),arb(0));centerhi=sum((v.upper() for v in centers),arb(0))
comp=sum((arb(v[1]).upper() for v in signed.values()),arb(0))+sum((arb(v).upper() for v in three.values()),arb(0))
comp+=sum((arb(current[k]).upper() for k in ['odd_left_cubic_remainder_retained','second_odd_left_cubic_remainder_retained','odd_right_discrete_remainder_retained','selected_complete_discrete_remainder']),arb(0))
comp+=composite
ck(src['serialized_finite_radius']==current['finite_radius_retained'] and src['reverse_conversion_explicit_radius']==current['reverse_conversion_explicit_radius_retained'],'finite_and_reverse_conversion_uncertainties_retained')
sm,phy,native=map(rd,['r519/smooth.json','r558/joint_supplier.json','r611/native_child.json'])
c=native['centers'][-1];qd,qp=int(c['q']),int(c['qprev']);u0=Q(*map(int,c['r']))*qd
ck(u0.denominator==1,'integral_original_numerator');u0=int(u0);u1,rem=divmod(u0*qp+1,qd)
D,E=166884076*qd+34305871*qp,2768313*qd+569074*qp
P,R=166884076*u0+34305871*u1,2768313*u0+569074*u1
ck(rem==0 and u1*qd-u0*qp==1 and P*E-R*D==-1 and D>0 and E>0,'exact_original_chart_determinant_orientation')
def x(v):
    v=Q(v);return (P*v+R)/(D*v+E)
Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);d=ab(x(1)-yc);sc=arb(sm['original_window_coordinate'])
ck(Y.rad()<1 and -1<sc+Y*d<1 and 2/Y<arb(1)/2,'reference_in_original_convex_window')
ck(sm['smooth_floor_places']==4037,'full_smooth_floor_precision')
sl,su=ab(Q(int(sm['smooth_floor']),10**4037)),ab(Q(int(sm['smooth_floor'])+1,10**4037))
green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
transport=(abs(d)*(arb(31)/2-abs(d).log())).upper()
lo=sl-(centerhi+comp)+(Y*d).lower()-green-transport
hi=su-(centerlo-comp)+(Y*d).upper()+green+transport
ck(arb(current['complete_parent_level_bounds'][0])<lo<hi<arb(current['complete_parent_level_bounds'][1]),'complete_new_F_level_nested_in_R742')
m,M=Y-1-5/Y,Y+1+5/Y
ck(arb(1)/2-m<arb('1e-300').log(),'global_uniform_transport_cost_below_budget')
rows=[]
for v in map(Q,['251/500','201/400','503/1000','63/125','101/200','17/33','18/35','19/37','20/39','21/41','1/2']):
    r=x(v);delta=r-x(1)
    ck(delta==(1-v)/((D*v+E)*(D+E))>0,'exact_full_denominator_chart_displacement')
    dd=ab(delta);coord=sc+Y*ab(r-yc)
    ck(0<dd<arb(1)/2 and -1<coord<1,'anchor_same_original_convex_window')
    omega=dd*(arb(3)/2-dd.log())
    lower=lo+m*dd-omega-arb('1e-300');upper=hi+M*dd+omega+arb('1e-300')
    B=su-centerlo+(Y*d).upper()+green+transport+comp-rho+(M*dd).upper()+omega.upper()
    floor=B-rho
    arg=(1000*r+1)/(2001*r+2)
    ck(r.denominator==D*v.numerator+E*v.denominator,'full_reduced_physical_denominator')
    rows.append({'v':str(v),'uniform_right_lower':en(lower.lower()),'uniform_left_upper':en(upper.upper()),'fixed_LEFT_only_floor':en(floor.lower()),'physical_displacement':en(dd),'window_coordinate':en(coord),'denominator_digits':[len(str(r.denominator)),len(str(arg.denominator))],'uniform_positive_certified':bool(lower>0),'uniform_negative_certified':bool(upper<0)})
paths=['r737/signed_composite_left.json','r737/signed_composite_left.py','r742/second_right_discrete.json','r742/second_right_discrete.py','r736/signed_composite_left.json','r657/refined_source.json','r735/signed_composite_right.json','r519/input.json','r696/refined_source.json','r563/denominator_discrepancy.py','r501/flattened_laplace.py','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
out={'scope':'independent original LEFT384 with exactly160 fresh nodes and retained RIGHT96, complete20 consumer','program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in paths},'new_node_count':160,'first_head_j':-123461,'last_head_j':-123620,'first_strict_remaining_j':-123621,'cumulative_head_terms':384,'nodes':nodes,'fresh_signed_head':en(head,600),'signed_head':en(fullhead,600),'direct_interval_exact_remainder':en(direct),'global_interval_cubic_remainder':en(cubic),'sum_full_prefix_cubic_remainder':en(separate),'selected_complete_remainder':en(rho),'complete_left_tail_bounds':[en((fullhead-rho).lower()),en((fullhead+rho).upper())],'new_composite_radius':en(composite),'all_twenty_original_components':errors,'retained_twelve_signed_occurrences':signed,'three_untouched_components':three,'complete_parent_level_bounds':[en(lo.lower()),en(hi.upper())],'anchor_rows':rows,'both_actual_roots_in_same_window_required':True,'both_original_equations_required':True,'literal_N':'ceil(1/(2Delta))','retained_gap_barrier':current['retained_gap_barrier'],'physical_source_realization_verified':False,'universal_prefix_validity_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'verified_milestone_delta':0,'shift61_used':False,'checks':dict(counts),'total_checks':sum(counts.values())}
(HERE/'left384_review.json').write_text(json.dumps(out,indent=2)+'\n')
print('CHECKS',out['total_checks'])
for k in ['fresh_signed_head','signed_head','direct_interval_exact_remainder','global_interval_cubic_remainder','sum_full_prefix_cubic_remainder','new_composite_radius','complete_parent_level_bounds']:print(k,out[k])
for row in rows:print(row['v'],row['uniform_right_lower'][:40],row['uniform_left_upper'][:40],row['fixed_LEFT_only_floor'][:40])
print('SOURCE_SHA256',sha(Path(__file__)))
print('RESULT_SHA256',sha(HERE/'left384_review.json'))
