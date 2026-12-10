"""Exact odd-parent geometry and complete conditional physical fan audit.

Python>=3.12, python-flint0.8.0; no independent acquisition output is read.
Literal source convergence, physical transport and same-pair secant suppliers
are unproved here. Finite checks establish neither existence nor exclusion.
"""
from native_child import *
def rat(v):return Q(*map(int,v))
def main():
 ctx.prec=22000
 inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
 src=read(HERE/'refined_source.json');phy=read(HERE/'native_child.json')
 oldsrc=read(ROOT/'r609/refined_source.json');oldphy=read(ROOT/'r609/native_child.json')
 ck(src['input_sha256']==phy['input_sha256']==sha(ROOT/'r519/input.json'),'literal_original_source')
 for obj,p in ((src,HERE/'refine_source.py'),(phy,HERE/'native_child.py'),(oldsrc,ROOT/'r609/refine_source.py'),(oldphy,ROOT/'r609/native_child.py')):
  ck(obj['program_sha256']==sha(p),'producer_identity')
 ck(phy['source_sha256']==sha(HERE/'refined_source.json') and src['old_source_sha256']==sha(ROOT/'r609/refined_source.json'),'one_source_chain')
 ck(len(src['error_components'])==13 and set(src['error_components'])==set(oldsrc['error_components']),'all13_debits')
 for k,v in oldsrc['error_components'].items():
  if k!='left':ck(src['error_components'][k]==v,'untargeted_debit_verbatim')
 for k in ('reverse_conversion_debit_already_in_baseline','reverse_conversion_explicit_radius','all_missing_right_cutoff_differences_charged','mixed_new_right_K_bits','strip_half_width'):
  ck(src[k]==oldsrc[k],'remaining_allowance_and_parameter_preserved')
 source=(arb(src['finite_grid'])+arb(0,sum((arb(v).upper() for v in src['error_components'].values()),arb(0)).upper())).union(arb(src['complete_source']))
 ck(arb(oldsrc['complete_source']).contains(source),'outer_union_nested')
 scale=arb(10)**sm['smooth_floor_places'];smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 Fa=smooth-source+arb(0,green);Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 yc=Q(int(inp['y_num']),int(inp['y_den']));integer=int(inp['chart_integer'])
 def domain(x):return abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1
 def modulus(h):return ab(h)*(arb(31)/2-ab(h).log()) if h else arb(0)
 def value(x):
  ck(domain(x),'physical_domain');return Fa+Y*ab(x-yc)+arb(0,modulus(abs(x-yc)).upper())
 def segment(a,b):
  h=max(abs(a-yc),abs(b-yc));ck(a<b and 0<ab(h)<1,'segment_modulus_domain')
  ck(arb(29)/2-ab(h).log()>0 and domain(a) and domain(b),'segment_monotone_modulus_and_convex_domain')
  e=modulus(h).upper();return (Fa+Y*ab(a-yc)).lower()-e,(Fa+Y*ab(b-yc)).upper()+e
 lo,hi=map(rat,phy['original_root_band']);oldlo,oldhi=map(rat,oldphy['original_root_band'])
 ck(oldlo<lo<hi<oldhi,'both_roots_in_nested_tube')
 ds,nextrange=common_cf(lo-integer,hi-integer);ods,_=common_cf(oldlo-integer,oldhi-integer)
 ck(ds[:len(ods)]==ods and len(ods)==2825 and ds[2825:]==[3] and nextrange==[1,23],'exact_common_cf')
 ctr=oldphy['centers'][-1];r=rat(ctr['r']);q,qp=int(ctr['q']),int(ctr['qprev']);eps=-1
 ck(ctr['stage']==2825 and ctr['epsilon']==eps and r.denominator==q,'actual_odd_parent')
 alpha=Q(qp,q);u0,u1=sorted((eps*q*q*(lo-r),eps*q*q*(hi-r)));v0,v1=1/u1-alpha,1/u0-alpha
 ck(0<u0<u1<1 and 3<v0<v1<4,'whole_pair_in_actual_child3')
 children={n:r+Q(eps,q*(n*q+qp)) for n in range(1,9)}
 ck(children[3]<lo<hi<children[4],'strict_actual_cylinder_inclusion')
 childrows={}
 for n,x in children.items():
  FF=value(x);ck(x.denominator==n*q+qp and eps/(q*q*(x-r))-alpha==n,'full_child_denominator_phase')
  childrows[str(n)]={'F':outer(FF),'sign':1 if FF>0 else -1 if FF<0 else 0,'denominator_bits':x.denominator.bit_length()}
 neg=segment(children[1],children[3]);pos=segment(children[4],r)
 ck(neg[1]<0 and pos[0]>0,'uniform_whole_fan_signs')
 for n in range(1,1001):
  cn=r+Q(eps,q*(n*q+qp));nxt=r+Q(eps,q*((n+1)*q+qp))
  ck(cn<nxt<r and cn.denominator==n*q+qp and nxt.denominator==(n+1)*q+qp,'complete_cylinder_geometry_control')
  ck(eps/(q*q*(cn-r))-alpha==n,'exact_reciprocal_control')
  if n<=2:ck(children[1]<=cn<nxt<=children[3],'initial_negative_segment_control')
  if n>=4:ck(children[4]<=cn<nxt<r,'tail_positive_segment_control')
 pp,p,qqp,qq=1,0,0,1
 for idx,d in enumerate(ds,1):
  pp,p,qqp,qq=p,d*p+pp,qq,d*qq+qqp
  ck(pp*qq-p*qqp==(-1)**idx,'all_common_convergent_determinants')
 ck(integer+Q(p,qq)==children[3] and qq==3*q+qp,'new_center_literal_denominator')
 C=(2*arb.pi()).log()-arb.const_euler()-1;M=arb.pi()**2/36
 gap=arb(qq)*(Y-14-((2*arb(qq)).log()+4*(C+1)+4+44*M))-arb(3)/2-3*M
 ck(gap.overlaps(arb(phy['complete_source_gap_barrier'][0]).union(arb(phy['complete_source_gap_barrier'][1]))) and str(qq)==phy['gap_barrier_full_denominator'],'complete_gap_recomputed')
 ck(gap.lower()>arb(oldphy['complete_source_gap_barrier'][1]).upper(),'same_pair_gap_strict_improvement')
 for n in range(2,102):
  yy=lo+(hi-lo)/4;zz=yy+(hi-lo)/(2*n)
  ck(lo<yy<zz<hi and zz-yy<(hi-lo)/n,'tube_has_no_positive_gap_lower_bound')
 out={'scope':'exact odd CF/common-source and conditional uniform actual-fan audit; not Lean',
  'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),'consumer_sha256':sha(HERE/'native_child.json'),
  'independent_acquisition_outputs_read':False,'parent_stage':2825,'parent_orientation':eps,
  'parent_denominator_bits':q.bit_length(),'new_denominator_bits':qq.bit_length(),'remaining_child':3,
  'child_phase':'u=-q^2*(x-r),v=1/u-qprev/q,dv/dx=q^2/u^2>0','pair_phase':outer(ab(v0).union(ab(v1))),
  'children':childrows,'uniform_negative_initial_upper':outer(neg[1]),'uniform_positive_tail_lower':outer(pos[0]),
  'negative_fan_for_all_n_le':2,'positive_fan_for_all_n_ge':4,
  'new_common_cf_length':len(ds),'new_common_digits_after_2825':ds[2825:],'unresolved_next_digit_range':nextrange,
  'gap_barrier':outer(gap),'same_anchor_cancellation':'Y*(z-y)=E(y)-E(z)',
  'root_existence_claimed':False,'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,
  'both_original_fixed_T0_equations_literal_N_preserved':True,'verified_metric_delta':0,
  'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'actual_branch.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k not in ('children','assertions')},indent=2))
if __name__=='__main__':main()
