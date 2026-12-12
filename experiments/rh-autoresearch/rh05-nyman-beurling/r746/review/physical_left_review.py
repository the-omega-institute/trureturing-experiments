"""Independent direct-endpoint reconstruction with the strict signed left tail."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
C=Counter()
def ck(p,k):
 assert p,k
 C[k]+=1
def rd(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def aa(q):
 q=Q(q);return arb(q.numerator)/q.denominator
def st(v):return v.str(160,more=True)
def main():
 ctx.prec=60000
 review=rd('r746/review/signed_left_review.json')
 ck(sha(HERE/'signed_left_review.py')=='6c00eefe68f6b8882eec008c478f7170559306fe2071b575467f267ffbe9b0fb','independent_moment_source_seal')
 ck(sha(HERE/'signed_left_review.json')=='98d40a3322f4abbc18b7a5dea254c23b2485c510cc1bbf493955a6c68b730f4b','independent_moment_result_seal')
 for p,h in review['dependency_sha256'].items():ck(sha(ROOT/p)==h,'unchanged_independent_moment_input')
 pri,lef,old,src,inp,sm,phy,native=map(rd,['r745/native_right.json','r744/left448.json','r742/second_right_discrete.json','r696/refined_source.json','r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json'])
 for doc,p in [(pri,'r745/native_right.py'),(lef,'r744/left448.py')]:
  ck(sha(ROOT/p)==doc['program_sha256'],'direct_prior_program')
  for p,h in doc['dependency_sha256'].items():ck(sha(ROOT/p)==h,'direct_prior_dependency')
 signed,whole,four=pri['retained_twelve_signed_occurrences'],pri['retained_two_whole_components'],pri['retained_four_other_remainders']
 errors=pri['all_twenty_original_components']
 ck(errors==lef['all_twenty_original_components']==src['error_components'],'literal_twenty_occurrences')
 ck(len(errors)==20 and len(signed)==12 and len(whole)==2 and len(four)==4,'occurrence_counts')
 ck(set(signed)|set(whole)|{'source','right','odd_left','second_odd_left','odd_right','second_odd_right'}==set(errors),'whole_twenty_partition')
 ck(four==lef['retained_four_other_remainders'],'four_original_coset_suppliers_retained')
 ck(lef['last_head_j']==-123684 and lef['cumulative_head_terms']==448 and lef['first_strict_remaining_j']==-123685,'LEFT448_full_cutoff')
 ck(pri['LEFT448_head_retained']==lef['signed_head'] and pri['retained_composite_radius']==lef['new_composite_radius'],'LEFT448_complete_composite')
 ck(pri['RIGHT96_head_retained']==lef['RIGHT96_head_retained'] and pri['RIGHT96_remainder_retained']==lef['RIGHT96_remainder_retained'],'RIGHT96_complete_retained')
 ck(pri['last_acquired_j']==2356 and pri['first_strict_omitted_j']==2360 and pri['weight']=='1/360' and pri['spacing']=='1/90','native2356_retained')
 ck(src['serialized_finite_radius']==old['finite_radius_retained'] and src['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius_retained'],'serialization_reverse_unchanged')
 K=2**488;M0=Q(review['M0_exact']);D4=Q(review['D4'])
 T=(arb(-122985)/360).exp();h=arb(1)/180;w=arb(1)/360
 center=w*aa(M0)*T**3/(2*(3*h).expm1());error=w*aa(D4)*T**4/(4*h).expm1()
 ck(center.overlaps(arb(review['center'])) and error.overlaps(arb(review['error'])),'independent_signed_left_result_recomputed')
 oldR=arb(four['second_odd_left_cubic_remainder_retained']).upper()
 ck(oldR.overlaps(arb(review['old_radius'])) and abs(center)+error<oldR,'new_signed_tail_inside_old')
 # Lower and upper endpoints are assembled directly from every supplier.
 centers=[arb(src['finite_grid'])]+[arb(v[0]) for v in signed.values()]+[arb(pri['RIGHT96_head_retained']),arb(old['signed32_head_retained']),arb(pri['LEFT448_head_retained']),arb(pri['signed_new_head'])]
 radii=[arb(v[1]).upper() for v in signed.values()]+[arb(v).upper() for v in whole.values()]+[arb(v).upper() for k,v in four.items() if k!='second_odd_left_cubic_remainder_retained']+[arb(pri['retained_composite_radius']).upper(),arb(pri['complete_strict_remainder']).upper()]
 baseLo=sum((v.lower() for v in centers),arb(0));baseHi=sum((v.upper() for v in centers),arb(0));comp=sum(radii,arb(0)).upper()
 # Reconstruct actual source and explicitly preserve its subtraction sign.
 sourcelo=baseLo+center.lower()-comp-error.upper();sourcehi=baseHi+center.upper()+comp+error.upper()
 ck(sourcelo<sourcehi,'complete_new_source_endpoints_ordered')
 cc=native['centers'][-1];q,q0=int(cc['q']),int(cc['qprev']);U0=Q(*map(int,cc['r']))*q
 ck(U0.denominator==1,'original_chart_integer');U0=int(U0);U1,rem=divmod(U0*q0+1,q)
 D,E=166884076*q+34305871*q0,2768313*q+569074*q0;P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
 ck(rem==0 and U1*q-U0*q0==1 and P*E-R*D==-1 and D>0 and E>0,'original_decreasing_chart')
 point=lambda v:(P*Q(v)+R)/(D*Q(v)+E)
 x0=point(1);yc=Q(int(inp['y_num']),int(inp['y_den']));Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
 ds0=aa(x0-yc);sc=arb(sm['original_window_coordinate']);yd=Y*ds0
 ck(Y.rad()<1 and -1<sc+yd<1 and 2/Y<arb(1)/2,'reference_same_window_absolute_precision')
 scale=10**4037;ck(sm['smooth_floor_places']==4037,'smooth_full4037_floor')
 smlo=aa(Q(int(sm['smooth_floor']),scale));smhi=aa(Q(int(sm['smooth_floor'])+1,scale))
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 transport=(abs(ds0)*(arb(31)/2-abs(ds0).log())).upper()
 # All endpoint formulas subtract source; no approximate parent-ball radius is reused.
 base_physical_lo=smlo-baseHi+yd.lower()-green-transport-comp
 base_physical_hi=smhi-baseLo+yd.upper()+green+transport+comp
 priorlo=base_physical_lo-oldR;priorhi=base_physical_hi+oldR
 newlo=base_physical_lo-center.upper()-error.upper();newhi=base_physical_hi-center.lower()+error.upper()
 ck(newlo>priorlo and newhi<priorhi,'strict_nesting_physical_interval')
 ck(priorlo>arb(pri['complete_parent_level_bounds'][0]) and priorhi<arb(pri['complete_parent_level_bounds'][1]),'direct_interval_inside_prior_ball_endpoints')
 for a,b in zip([priorlo,priorhi],pri['complete_parent_level_bounds'],strict=True):
  ck(abs(a-arb(b))<arb('3e-305'),'old_parent_direct_endpoints_match')
 ck(abs((newlo-priorlo)-(-center.upper()+oldR-error.upper()))<arb('1e-1000'),'lower_physical_subtraction_shift')
 ck(abs((newhi-priorhi)-(-center.lower()-oldR+error.upper()))<arb('1e-1000'),'upper_physical_subtraction_shift')
 m,M,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300');ck(arb(1)/2-m<eps.log(),'full_uniform_cost_proved_sufficient')
 rows=[]
 for v in map(Q,['63/125','101/200','37/72','19/37']):
  x=point(v);delta=x-x0;da=aa(delta);co=sc+Y*aa(x-yc)
  ck(delta==(1-v)/((D*v+E)*(D+E))>0,'exact_full_denominator_displacement')
  ck(0<da<arb(1)/2 and -1<co<1,'anchor_in_same_original_window')
  omega=da*(arb(3)/2-da.log());lower=newlo+(m*da).lower()-omega.upper()-eps;upper=newhi+(M*da).upper()+omega.upper()+eps
  # This is a direct fixed-complement certificate minimum as residual varies.
  B=base_physical_hi-center.lower()+(M*da).upper()+omega.upper()+eps
  stopping=B-error.upper()
  ck(abs((upper-stopping)-2*error.upper())<arb('1e-1000'),'individual_endpoint_stopping_formula')
  if v==Q(101,200):ck(lower>0,'new_positive101_200')
  if v==Q(37,72):ck(upper<0,'new_negative37_72')
  if v==Q(19,37):ck(upper>0 and stopping>0,'nineteen37_current_and_best_certificate_fail')
  Harg=(1000*x+1)/(2001*x+2)
  ck(x.denominator==D*v.numerator+E*v.denominator,'physical_denominator_fully_reduced')
  rows.append({'v':str(v),'uniform_right_lower':st(lower.lower()),'uniform_left_upper':st(upper.upper()),'fixed_second_left_only_best_upper':st(stopping.lower()),'window_coordinate':st(co),'displacement':st(da),'physical_denominator':str(x.denominator),'Hphys_argument_denominator':str(Harg.denominator),'denominator_digits':[len(str(x.denominator)),len(str(Harg.denominator))]})
 paths=['r745/native_right.json','r745/native_right.py','r744/left448.json','r744/left448.py','r742/second_right_discrete.json','r696/refined_source.json','r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r746/review/signed_left_review.py','r746/review/signed_left_review.json']
 out={'scope':'independent complete twenty-occurrence direct-endpoint physical reconstruction conditional on unchanged universal and analytic suppliers','program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in paths},'all_twenty_original_components':errors,'retained_twelve_signed_occurrences':signed,'retained_two_whole_components':whole,'retained_three_other_coset_remainders':{k:v for k,v in four.items() if k!='second_odd_left_cubic_remainder_retained'},'LEFT448_head_retained':pri['LEFT448_head_retained'],'RIGHT96_head_retained':pri['RIGHT96_head_retained'],'native2356_head_retained':pri['signed_new_head'],'complete_source_endpoints':[st(sourcelo.lower()),st(sourcehi.upper())],'complete_parent_level_bounds':[st(newlo.lower()),st(newhi.upper())],'anchor_rows':rows,'both_original_roots_membership_required':True,'both_original_equations_retained':True,'literal_N':'ceil(1/(2Delta))','universal_prefix_validity_verified':False,'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'new_nodes':0,'checks':dict(C),'total_checks':sum(C.values())}
 (HERE/'physical_left_review.json').write_text(json.dumps(out,indent=2)+'\n')
 print('CHECKS',out['total_checks']);print('PARENT',*[arb(v).str(35) for v in out['complete_parent_level_bounds']])
 for row in rows:print(row['v'],arb(row['uniform_right_lower']).str(35),arb(row['uniform_left_upper']).str(35),'floor',arb(row['fixed_second_left_only_best_upper']).str(35))
if __name__=='__main__':main()
