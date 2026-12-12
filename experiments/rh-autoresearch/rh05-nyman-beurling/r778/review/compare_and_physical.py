"""Independent comparison and complete physical reconstruction of r778 finite ray steps.

Reads producer outputs only after the independent source and result were sealed.
Every original observation, component, continuation and same-window root premise
is retained; no full three-moment box optimum or Lean acceptance is asserted.
"""
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
from importlib.util import module_from_spec,spec_from_file_location
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(2000000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];CHECK=Counter();READS=set()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):READS.add(p);return json.loads((ROOT/p).read_text())
def ck(p,k):assert p,k;CHECK[k]+=1
def ld(name,path):
 sp=spec_from_file_location(name,path);m=module_from_spec(sp);sp.loader.exec_module(m);return m
review=ld('sealed_outer_review',HERE/'outer_review.py');aa,show=review.old.aa,review.old.show
def det(A):
 return A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0])
def thirds_witness(B,mom):
 n=B+1;cuts=[0,n//3,2*n//3,n];ranges=[(cuts[j],cuts[j+1]-1) for j in range(3)]
 matrix=[[Q(review.rngpow(l,r)[k]) for l,r in ranges] for k in range(3)];D=det(matrix);ck(D!=0,'three_contiguous_thirds_moment_matrix_invertible')
 values=[]
 for j in range(3):
  A=[row.copy() for row in matrix]
  for k in range(3):A[k][j]=mom[k]
  values.append(det(A)/D)
 ck(all(sum((matrix[k][j]*values[j] for j in range(3)),Q(0))==mom[k] for k in range(3)),'explicit_constant_thirds_reconstruct_all_three_original_moments')
 ck(all(0<=v<=1 for v in values),'explicit_constant_thirds_are_box_feasible')
 return {'ranges':[[str(v) for v in rr] for rr in ranges],'values':list(map(str,values)),'values_ball':[show(aa(v)) for v in values],'all_three_moments_exact':True,'box_feasible':True}

def main():
 ctx.prec=20000
 sealed=rd('r778/review/outer_review.json')
 ck(sealed['source_sha256']==sha(HERE/'outer_review.py')=='42a21922e8c80ac9146e7eca564afbc945bd27d3d49dd3972424b2473bf6a01a','independent_source_sealed_before_producer_read')
 ck(sha(HERE/'outer_review.json')=='2ded8afd26912239d60b12e86b26ee937ff684574122394b161d16b98ec5510a','independent_result_sealed_before_producer_read')
 prod=rd('r778/outer_ray.json');prev=rd('r777/review/capacity_review.json');base=rd('r770/subdivide_7k2.json')
 ck(prod['source_sha256']==sha(ROOT/'r778/outer_ray.py'),'producer_source_matches_output')
 for p,h in prod['dependency_sha256'].items():ck(sha(ROOT/p)==h,'producer_dependencies_unchanged')
 ck(prod['new_original_observations']==prod['new_cutoffs']==prod['new_log_grid_nodes']==0,'no_new_observation_cutoff_or_log_grid_node')
 ck(prod['total_blocks']==17 and len(prod['rows'])==17,'all_seventeen_original_blocks')
 C2=Q(base['local_budget']['C2']);extra={'minimum':Q(0),'maximum':Q(0)};error=extra.copy();rows=[]
 for pb in prod['rows']:
  a,b=int(pb['a']),int(pb['b'])
  for pc in pb['certificates']:
   kind='maximum' if pc['complement'] else 'minimum';pr=next(v for v in prev['certificate_rows'] if int(v['a'])==a and int(v['b'])==b and v['kind']==kind)
   r=pr['certificate'];p,s,q,B=(int(r[k]) for k in ('p','s','q','B'))
   alpha,beta=Q(r['alpha']),Q(r['beta']);m=q-p-1+alpha+beta;z=review.ps1(q)-review.ps1(p+1)+p*alpha+q*beta;u=Q(r['actual_second'])
   ray=review.Ray(a,p,s,q,B,m,z,u);mom=[m,z,u];witness=thirds_witness(B,mom)
   ck(list(map(Q,pc['moments_exact']))==mom,'same_all_three_original_or_complementary_moments')
   ck(list(map(Q,pc['P_exact']))==ray.P and list(map(Q,pc['V_exact']))==ray.V,'same_exact_interpolant_and_outer_direction')
   evaluated={}
   for key in ('selected','bracket_low','bracket_high'):
    out=ray.evaluate(Q(pc[key]['epsilon']));evaluated[key]=out
    ck(out['value']==Q(pc[key]['dual']),'all_producer_duals_equal_independent_exact_evaluation')
    ck(out['left_slope']==Q(pc[key]['left_slope']) and out['right_slope']==Q(pc[key]['right_slope']),'all_producer_both_contact_slopes_equal_independent_exact_evaluation')
    ck(out['L']==int(pc[key]['left']) and out['R']==int(pc[key]['right']),'all_producer_exact_root_brackets_equal_independent')
   out,low,high=(evaluated[k] for k in ('selected','bracket_low','bracket_high'))
   start=ray.evaluate(Q(0));gain=out['value']-start['value'];scaled=2*C2*gain;extra[kind]+=scaled
   ck(scaled==Q(pc['incremental_gain_exact'])>0,'all_thirty_four_strict_scaled_gains_match')
   ck(low['right_slope']>0>high['left_slope'] and low['epsilon']<high['epsilon'],'both_slopes_certify_concave_ray_optimum_bracket')
   width=high['epsilon']-low['epsilon'];err=2*C2*width*min(low['right_slope'],-high['left_slope']);error[kind]+=err
   ck(0<=err<=Q(pc['ray_optimality_debit_exact']),'both_endpoint_ray_error_improves_producer_one_endpoint_error')
   ck(high['L']<=low['L']<s<low['R']<=high['R'],'outer_sign_interval_expands_through_complete_ray_optimizer_bracket')
   forced_min=s-low['L']+B-high['R']-1;forced_max=s-high['L']+B-low['R'];max_free=3
   below=m<forced_min;above=m>forced_max+max_free
   ck(below or above,'uniform_mass_obstruction_for_every_exact_ray_maximizer')
   capacity_margin=Q(forced_min)-m if below else m-Q(forced_max+max_free)
   uniform_capacity={'forced_one_count_lower':str(forced_min),'forced_one_count_upper':str(forced_max),'maximum_free_contacts':max_free,'actual_mass':str(m),'mass_below_forced_minimum':below,'mass_above_forced_maximum_plus_free':above,'strict_mass_capacity_margin':str(capacity_margin),'all_epsilon_in_optimizer_bracket_infeasible':True}
   # Reconstruct equality's complete residual moment triple at selected epsilon.
   L,R=out['L'],out['R'];forced=[review.rngpow(L,s-1)[j]+review.rngpow(R+1,B)[j] for j in range(3)]
   if L<s and int(out['poly'](L))==0:
    for j in range(3):forced[j]-=L**j
   remain=[v-f for v,f in zip(mom,forced,strict=True)];contacts=out['zeros']
   ck(contacts==[s],'only_middle_contact_at_selected_rational_step')
   mass_ok=0<=remain[0]<=1;first_ok=remain[1]==s*remain[0];second_ok=remain[2]==s*s*remain[0]
   ck(not mass_ok and not first_ok and not second_ok,'all_three_remaining_capacity_obligations_fail_so_no_box_attainment')
   rows.append({'a':str(a),'b':str(b),'kind':kind,'selected_epsilon':str(out['epsilon']),
    'left':str(L),'right':str(R),'contacts':list(map(str,contacts)),'remaining_equality_moments':list(map(str,remain)),
    'remaining_mass_box_feasible':mass_ok,'remaining_first_moment_consistent':first_ok,'remaining_second_moment_consistent':second_ok,
    'gain':str(scaled),'finite_box_fiber_witness':witness,'uniform_ray_maximizer_capacity_obstruction':uniform_capacity,'ray_optimization_error_upper':str(err)})
 interval=list(map(Q,prev['interval']));interval=[interval[0]+extra['minimum'],interval[1]-extra['maximum']]
 ck(interval==list(map(Q,prod['interval_exact'])),'complete_source_interval_matches_independent_exact_gain_transport')
 center=sum(interval)/2;radius=(interval[1]-interval[0])/2
 ck(center==Q(prod['center_exact']) and radius==Q(prod['radius_exact']),'exact_complete_center_radius_match')
 ck(interval[0]<0<interval[1],'complete_infinite_interval_still_contains_zero')
 oldraw=list(map(Q,base['raw_interval_exact']));oldcenter=sum(oldraw)/2;oldradius=(oldraw[1]-oldraw[0])/2
 gains={'minimum':interval[0]-oldraw[0],'maximum':oldraw[1]-interval[1]}
 # Independent original physical reconstruction from sealed inputs.
 inp=rd('r519/input.json');sm=rd('r519/smooth.json');phy=rd('r558/joint_supplier.json');native=rd('r611/native_child.json')['centers'][-1]
 obs=rd('r774/review/quadratic_review.json')['observations'];K=2**496;Bcut=2**512
 yc=Q(int(inp['y_num']),int(inp['y_den']));Sden=int(inp['S']);ap=-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001)));mu=Q(1,6*Sden*Sden)
 C3=Q(base['local_budget']['C3']);g2=Q(base['global_budget']['C2']);g3=Q(base['global_budget']['C3'])
 rem=mu/K+C2*(Q(1,(32*K+1)**2)-Q(1,(Bcut+1)**2))+g2*Q(1,(Bcut+1)**2)
 rem+=abs(ap)/3*(C3*(Q(1,(K+1)**3)-Q(1,(Bcut+1)**3))+g3*Q(1,(Bcut+1)**3))
 fixed=-Q(obs[str(K)]['X'])/(K+1)**2+ap*Q(obs[str(K)]['Z'])/(3*(K+1)**3)
 ck(rem==Q(base['remaining_radius_exact'])==Q(prev['remaining_radius_exact'])==Q(prod['remaining_radius_exact']) and fixed==Q(prev['fixed_exact']),'complete_infinite_mean_cubic_continuation_and_fixed_original_boundary_reconstructed')
 direct=[fixed+sum((Q(v[k]) for v in prod['rows']),Q(0))+sgn*rem for k,sgn in (('lower_exact',-1),('upper_exact',1))]
 ck(direct==interval,'direct_all_seventeen_blocks_plus_complete_infinite_continuation_equals_interval')
 heads=base['all_retained_centers'].copy();radii=base['all_retained_radii'].copy();hs,rs=(base['replaced_slots'][k] for k in ('head','composite_radius'))
 heads[hs]=show(arb(heads[hs])+aa(center-oldcenter));radii[rs]=show((arb(radii[rs])-aa(oldradius-radius)).upper())
 ck(len(heads)==len(radii)==20 and all(heads[i]==base['all_retained_centers'][i] for i in range(20) if i!=hs) and all(radii[i]==base['all_retained_radii'][i] for i in range(20) if i!=rs),'all_twenty_occurrences_nineteen_unchanged_heads_and_radii')
 ck(arb(radii[rs])>0,'composite_radius_positive')
 source=sum(map(arb,heads),arb(0))+arb(0,sum((arb(v).upper() for v in radii),arb(0)).upper())
 q,q0=int(native['q']),int(native['qprev']);U0=Q(*map(int,native['r']))*q
 ck(U0.denominator==1,'native_chart_integer_numerator');U0=int(U0);U1,remainder=divmod(U0*q0+1,q)
 D=166884076*q+34305871*q0;E=2768313*q+569074*q0;P=166884076*U0+34305871*U1;R0=2768313*U0+569074*U1
 ck(remainder==0 and U1*q-U0*q0==1 and P*E-R0*D==-1 and min(D,E)>0,'native_full_denominators_and_decreasing_orientation')
 x0=Q(P+R0,D+E);yc=Q(int(inp['y_num']),int(inp['y_den']));dd=aa(x0-yc);Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);wc=arb(sm['original_window_coordinate']);eps=arb('1e-300')
 ck(Y.rad()<1 and -1<wc+Y*dd<1 and 2/Y<arb(1)/2,'reference_same_original_window_with_absolute_Y_precision')
 ck(sm['smooth_floor_places']==4037,'original_4037_place_smooth_floor')
 scale=10**4037;smooth=aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper());transport=abs(dd)*(arb(31)/2-abs(dd).log())
 level=smooth-source+Y*dd+arb(0,green)+arb(0,transport.upper())
 transported=[arb(base['complete_parent_level_bounds'][0])+aa(gains['maximum']),arb(base['complete_parent_level_bounds'][1])-aa(gains['minimum'])]
 endpoint_difference=[level.lower()-transported[0],level.upper()-transported[1]]
 rounding_debit=max(abs(v) for v in endpoint_difference)
 ck(rounding_debit<arb('1e-307'),'full_outward_reconstruction_records_signed_discrepancy_and_absolute_budget')
 ck(abs(sum(endpoint_difference,arb(0)))<arb('1e-360'),'physical_center_matches_exact_signed_source_gain_transport')
 mlo,mhi=Y-1-5/Y,Y+1+5/Y;ck(arb(1)/2-mlo<eps.log(),'uniform_arbitrarily_small_gap_debit_retained')
 anchors=[]
 for v in map(Q,('509472/1000000','509684/1000000','509473/1000000','509683/1000000')):
  x=(P*v+R0)/(D*v+E);delta=x-x0;ds=aa(delta)
  ck(delta==(1-v)/((D*v+E)*(D+E))>0,'exact_original_full_denominator_anchor_displacement')
  ck(-1<wc+Y*aa(x-yc)<1 and 0<ds<arb(1)/2,'all_anchors_in_original_same_window')
  omega=ds*(arb(3)/2-ds.log());lo=level.lower()+mlo*ds-omega-eps;hi=level.upper()+mhi*ds+omega+eps
  anchors.append({'v':str(v),'lower':show(lo.lower()),'upper':show(hi.upper()),'physical_denominator':str(x.denominator),'Hphys_denominator':str(((1000*x+1)/(2001*x+2)).denominator)})
 ck(arb(anchors[0]['lower'])>0 and arb(anchors[1]['upper'])<0,'prior_conditional_root_band_retained')
 ck(arb(anchors[2]['lower'])<0<arb(anchors[3]['upper']),'narrower_target_still_not_certified')
 comparison_differences=[]
 for ours,theirs in zip((level.lower(),level.upper()),map(arb,prod['complete_physical_level_bounds']),strict=True):
  diff=abs(ours-theirs);comparison_differences.append(show(diff));ck(diff<arb('1e-370'),'independent_physical_bound_agreement_with_explicit_budget')
 for ours,theirs in zip(anchors,prod['anchor_rows'],strict=True):
  ck(Q(ours['v'])==Q(theirs['v']),'same_original_native_anchor_parameters')
  for key in ('lower','upper'):
   diff=abs(arb(ours[key])-arb(theirs[key]));comparison_differences.append(show(diff));ck(diff<arb('1e-370'),'independent_all_anchor_bounds_agree_with_explicit_budget')
 retained={k:base[k] for k in ('literal_N','gap_barrier_retained','both_original_equations_retained','both_actual_roots_same_W_required','both_anchored_errors_retained','all_twenty_original_components')}
 ck(retained['literal_N']=='ceil(1/(2Delta))' and all(retained[k] for k in ('gap_barrier_retained','both_original_equations_retained','both_actual_roots_same_W_required','both_anchored_errors_retained')),'literal_N_original_equations_actual_root_same_window_anchored_errors_gap_barrier_retained')
 result={'scope':__doc__,'source_sha256':sha(Path(__file__)),'producer_source_sha256':sha(ROOT/'r778/outer_ray.py'),'producer_result_sha256':sha(ROOT/'r778/outer_ray.json'),
  'certificate_rows':rows,'incremental_gains_exact':{k:str(v) for k,v in extra.items()},'incremental_gain_balls':{k:show(aa(v)) for k,v in extra.items()},
  'rigorous_ray_optimization_error_upper':{k:str(v) for k,v in error.items()},'rigorous_ray_optimization_error_balls':{k:show(aa(v)) for k,v in error.items()},
  'interval':list(map(str,interval)),'center_exact':str(center),'radius_exact':str(radius),'center_ball':show(aa(center)),'radius_ball':show(aa(radius)),
  'radius_saving_percent_vs_r777':show(aa(100*(Q(prev['radius_exact'])-radius)/Q(prev['radius_exact']))),
  'physical_level_bounds':[show(level.lower()),show(level.upper())],'outward_rounding_endpoint_differences':list(map(show,endpoint_difference)),
  'outward_rounding_radius_debit':show(rounding_debit),'producer_physical_comparison_absolute_differences':comparison_differences,'producer_physical_comparison_budget':'1e-370','anchor_rows':anchors,'conditional_band':['63684/125000','127421/250000'],'target_band_certified':False,
  'all_retained_centers':heads,'all_retained_radii':radii,'retained_native_obligations':retained,'retained_native_obligations_source':'r770/subdivide_7k2.json',
  'new_observations':0,'new_cutoffs':0,'new_log_grid_nodes':0,'full_three_moment_box_optimum_claimed':False,'Lean_acceptance_claimed':False,'verified_milestone_delta':0,
  'checks':dict(CHECK),'evaluation_checks':dict(review.C),'total_checks':sum(CHECK.values())+sum(review.C.values()),'dependency_sha256':{p:sha(ROOT/p) for p in sorted(READS)}}
 dest=HERE/'comparison_and_physical.json';dest.write_text(json.dumps(result,indent=2)+'\n')
 print('COMPARE_PHYSICAL_SEALED',result['total_checks'],flush=True)
 for k in ('incremental_gain_balls','rigorous_ray_optimization_error_balls','center_ball','radius_ball','radius_saving_percent_vs_r777','physical_level_bounds','outward_rounding_radius_debit'):print(k,result[k],flush=True)
 print('anchors',[{k:r[k] for k in ('v','lower','upper')} for r in anchors],flush=True)
 print('SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(dest),flush=True)
if __name__=='__main__':main()
