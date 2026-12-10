"""Complete original-physical first-fan interval screening after source refinement.

Suppliers for the literal Bernoulli source, convergence and physical transport
remain conditional. This excludes selected actual physical intervals, not every
algebraic coefficient middle slab and not every pair of original roots.
"""
from joint_branch_audit import *
def main():
 ctx.prec=22000
 src=read(HERE.parent/'refined_source.json');phy=read(HERE.parent/'native_child.json')
 old=read(ROOT/'r606/refined_source.json');inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
 prior=read(HERE/'joint_branch_audit.json')
 ck(src['program_sha256']==sha(HERE.parent/'refine_source.py') and phy['program_sha256']==sha(HERE.parent/'native_child.py'),'fresh_producer_identity')
 ck(src['input_sha256']==phy['input_sha256']==sha(ROOT/'r519/input.json'),'one_literal_original_input')
 ck(phy['source_sha256']==sha(HERE.parent/'refined_source.json'),'actual_consumer_source_identity')
 ck(len(src['error_components'])==len(old['error_components'])==12,'all_twelve_source_debits')
 for k,v in old['error_components'].items():
  if k!='left':ck(src['error_components'][k]==v,'every_nonleft_debit_string_preserved')
 ck(prior['program_sha256']==sha(HERE/'joint_branch_audit.py') and not prior['r607_owner_outputs_read'],'independent_prior_audit_identity')
 er={k:arb(v) for k,v in src['error_components'].items()}
 source=(arb(src['finite_grid'])+arb(0,sum((v.upper() for v in er.values()),arb(0)).upper())).union(arb(src['complete_source']))
 ck(arb(old['complete_source']).contains(source),'serialized_outer_union_inside_prior_source')
 scale=arb(10)**sm['smooth_floor_places'];smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 Fa=smooth-source+arb(0,green);Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 yc=Q(int(inp['y_num']),int(inp['y_den']));integer=int(inp['chart_integer'])
 row=next(c for c in phy['centers'] if c['stage']==2818)
 r=Q(*map(int,row['r']));q,qp=int(row['q']),int(row['qprev']);p=(r-integer).numerator;pp=(1+p*qp)//q
 ck(row['epsilon']==1 and r.denominator==q and pp*q-p*qp==1,'same_even_actual_parent')
 children={n:r+Q(1,q*(n*q+qp)) for n in range(1,5)}
 for n,x in children.items():ck(x.denominator==n*q+qp,'literal_reduced_full_child_denominator')
 def domain(x):return abs(arb(sm['original_window_coordinate'])+Y*b(x-yc))<1
 def E(x):return b(x)*(arb(31)/2-b(x).log()) if x else arb(0)
 def envelope(lo,hi):
  hm=max(abs(lo-yc),abs(hi-yc))
  ck(lo<hi and Y>0 and 0<b(hm)<1,'positive_affine_and_increasing_modulus')
  ck(domain(lo) and domain(hi),'convex_segment_inside_physical_supplier_domain')
  return (Fa+Y*b(lo-yc)).lower()-E(hm).upper(),(Fa+Y*b(hi-yc)).upper()+E(hm).upper()
 negative=envelope(r,children[3]);positive=envelope(children[2],children[1]);oldtail=envelope(r,children[4])
 ck(negative[1]<0,'whole_n_ge3_child_cylinders_negative')
 ck(positive[0]>0,'whole_first_child_cylinder_positive')
 priorupper=arb(prior['prior_uniform_tail_height_upper'][0]).union(arb(prior['prior_uniform_tail_height_upper'][1]))
 ck(oldtail[1]<priorupper.lower(),'old_n_ge4_segment_bound_improved')
 lo,hi=(Q(*map(int,v)) for v in phy['original_root_band'])
 ck(children[3]<lo<hi<children[2],'whole_original_pair_tube_strictly_inside_child_two')
 stage2819=next(c for c in phy['centers'] if c['stage']==2819);stage2820=next(c for c in phy['centers'] if c['stage']==2820)
 ck(Q(*map(int,stage2819['r']))==children[2] and int(stage2819['q'])==2*q+qp,'actual_child_two_odd_endpoint')
 ck(Q(*map(int,stage2820['r']))==children[3] and int(stage2820['q'])==3*q+qp and int(stage2820['qprev'])==2*q+qp,'terminal_one_identity_2_1_equals_3')
 rows={}
 for n,x in children.items():
  hh=abs(x-yc);FF=Fa+Y*b(x-yc)+arb(0,E(hh).upper())
  rows[str(n)]={'center_num':str(x.numerator),'center_den':str(x.denominator),'denominator_bits':x.denominator.bit_length(),'F':ob(FF),'sign':1 if FF>0 else -1 if FF<0 else 0}
 ck(rows['3']['sign']==-1 and rows['2']['sign']==1,'actual_child_three_negative_child_two_positive')
 # Finite exact controls substantiate the rational identity; the universal
 # inclusion itself follows immediately from monotonicity of nq+qprev.
 for n in range(3,1003):
  cn=r+Q(1,q*(n*q+qp));cnext=r+Q(1,q*((n+1)*q+qp))
  ck(r<cnext<cn<=children[3],'all_tail_child_cylinders_in_uniform_negative_segment')
 out={'scope':'conditional whole original-physical first-fan interval screening; not all coefficient middle slabs or original-pair exclusion; not Lean',
  'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE.parent/'refined_source.json'),'consumer_sha256':sha(HERE.parent/'native_child.json'),'prior_audit_sha256':sha(HERE/'joint_branch_audit.json'),
  'input_sha256':sha(ROOT/'r519/input.json'),'stage':2818,'parent_denominator_bits':q.bit_length(),
  'children':rows,'uniform_negative_tail_interval':'[r,c3]','uniform_negative_tail_bounds':[ob(negative[0]),ob(negative[1])],
  'uniform_positive_first_child_interval':'[c2,c1]','uniform_positive_first_child_bounds':[ob(positive[0]),ob(positive[1])],
  'new_uniform_old_tail_upper':ob(oldtail[1]),'prior_uniform_old_tail_upper':prior['prior_uniform_tail_height_upper'],
  'all_n_ge3_actual_child_cylinders_excluded_conditional':True,'first_actual_child_cylinder_excluded_conditional':True,
  'remaining_child_two_contains_entire_original_pair_tube':True,'terminal_one_identity':'[prefix2818,2,1]=[prefix2818,3]=c3',
  'coefficient_middle_slab_for_all_n_certified':False,'remaining_deeper_pairs_excluded':False,
  'both_original_fixed_T0_equations_literal_N_retained':True,'root_existence_claimed':False,'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,'verified_metric_delta':0,
  'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'actual_fan.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k not in ('children','uniform_negative_tail_bounds','uniform_positive_first_child_bounds')},indent=2))
 print(json.dumps({'negative_tail_uniform_upper':ob(negative[1]),'positive_first_child_uniform_lower':ob(positive[0]),'children':{n:{k:v for k,v in row.items() if k not in ('center_num','center_den')} for n,row in rows.items()}},indent=2))
if __name__=='__main__':main()
