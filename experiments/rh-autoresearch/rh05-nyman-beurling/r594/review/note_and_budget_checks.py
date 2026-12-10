"""Independent bounded checks of quoted results and unacquired allowances.

This verifies finite numerical consequences of written analytic suppliers;
it does not establish Lean acceptance or the missing short-chord estimate.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,importlib.util,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNTS=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,n):assert x,n;COUNTS[n]+=1
def ab(x):x=Q(x);return arb(x.numerator)/x.denominator
def iv(p):return arb(p[0]).union(arb(p[1]))
def st(x):return x.str(160,more=True)
def main():
 ctx.prec=1536
 inp=read(ROOT/'r519/input.json');acq=read(HERE/'independent_acquisition.json');owner=read(ROOT/'r594/refined_source.json')
 ck(sha(ROOT/'r519/input.json')==acq['input_sha256']==owner['input_sha256'],'same_literal_input')
 targets={'left':'1.404750e-253','source':'2.816398e-254','right':'2.290268e-269','discretization':'3.311969e-257',
  'omitted_increment':'6.976899e-431','omitted_r588_cutoff_increment':'9.355341e-258',
  'omitted_new_cutoff_increment':'8.153033e-258','omitted_r593_cutoff_increment':'8.145748e-258'}
 for d in (acq,owner):
  for k,b in targets.items():ck(0<arb(d['error_components'][k])<arb(b),'quoted_component_strict_upper_bound')
  ck(arb(d['analytic_radius'])<arb('1.687e-253'),'quoted_total_analytic_upper')
  nodes=d.get('nodes',d.get('selected_nodes'))
  rawfinite=arb(read(ROOT/'r593/refined_source.json')['finite_grid'])+sum((arb(r['value']) for r in nodes),arb(0))/90
  ck(rawfinite.rad()<arb('8.691e-257'),'quoted_raw_finite_radius_upper')
  ck(arb(d['finite_grid']).contains(rawfinite),'serialized_finite_encloses_raw')
  ck(arb(d['finite_grid']).rad()<arb('8.701e-257'),'separate_serialized_finite_radius_upper')
  ck(arb('4.1478877118455532449033e-256')<arb(d['correction'])<arb('4.1478877118455532449034e-256'),'correction_quoted_approximation')
 for key in ('omitted_r588_cutoff_increment','omitted_new_cutoff_increment'):
  d=owner['recovered_omission_envelopes'][key]
  ck(arb(d['remainder'])<arb('1e-257')<arb(d['preceding_remainder']),'quoted_retained_envelope_endpoint_minimality')
 # Independent discrepancy implementation, rather than the owner's producer.
 spec=importlib.util.spec_from_file_location('r594_note_independent_discrepancy',ROOT/'r590/review/independent_checks.py')
 legacy=importlib.util.module_from_spec(spec);spec.loader.exec_module(legacy)
 A,S=int(inp['A']),int(inp['S']);a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
 c2,c3=legacy.discrepancy(A,S,2**424);mu=arb(1)/(6*arb(S)**2)
 er={k:arb(v) for k,v in acq['error_components'].items()}
 nonleft=sum((v.upper() for k,v in er.items() if k!='left'),arb(0))
 def left(j):
  t=(-arb(j)/90).exp();return mu*t/2+ab(c2)*t*t/(2*arb(1).exp())+abs(a)*ab(c3)*t**3/18
 chosen=left(26400);analytic=chosen+nonleft;target=er['source']/2
 ck(chosen<arb('1.522299e-254'),'quoted_prospective_left_upper')
 ck(analytic<arb('4.344575e-254'),'quoted_prospective_total_upper')
 ck(er['source']<nonleft<arb('2.822276e-254'),'quoted_nonleft_floor')
 prev=left(26300)
 ck(prev>target,'initial_left_above_half_frequency')
 for count in range(1,105):
  cur=left(26300+count);ck(cur<prev,'strict_left_envelope_decrease')
  if count<104:ck(cur>target,'all_preceding_left_envelopes_above_half_frequency')
  else:ck(cur<target,'104th_left_envelope_below_half_frequency')
  prev=cur
 forecast=read(ROOT/'r594/prospective_budget.json')
 ck(forecast['program_sha256']==sha(ROOT/'r594/prospective_budget.py'),'owner_forecast_program_identity')
 ck(arb(forecast['left_after_100']).overlaps(chosen),'independent_forecast_left_matches')
 ck(arb(forecast['complete_analytic_after_100']).overlaps(analytic),'independent_forecast_total_matches')
 ck(arb(forecast['nonleft_floor']).overlaps(nonleft),'independent_forecast_nonleft_matches')
 ck(forecast['minimal_nodes_for_left_below_half_frequency_bound']==104 and forecast['minimal_endpoint']==26404,'independent_minimal_endpoint_matches')
 ctx.prec=22000
 physical=[read(ROOT/'r594/native_child.json'),read(HERE/'independent_physical.json'),read(HERE/'independent_consumed.json')]
 yc=Q(int(inp['y_num']),int(inp['y_den']))
 for index,d in enumerate(physical):
  owner_mode=index==0;phys=d if owner_mode else d['physical'];fan=d['fixed_stage2799_fan'] if owner_mode else d['stage2799_fan']
  width=iv(d['band_width'] if owner_mode else phys['root_width']);contraction=iv(d['contraction'] if owner_mode else d['contraction_from_r593'])
  ck(width<arb('7.380314e-2885'),'quoted_nested_root_tube_width')
  ck(contraction>arb('6.3313609'),'quoted_contraction_lower')
  ck(iv(d['complete_source_radius'])<arb('1.690001e-253'),'quoted_consumed_serialized_radius')
  rows=phys['centers'];row=next(v for v in rows if v['stage']==2799)
  rootcoords=iv(row['u_root'] if owner_mode else row['w_original_roots'])
  ck(arb('0.31053253')<rootcoords<arb('0.35064118'),'quoted_odd_normalized_root_coordinates')
  low,high=(Q(*map(int,z)) for z in (d['original_root_band'] if owner_mode else phys['root_band']))
  cut=Q(*map(int,row['r'] if owner_mode else row['center']));q,qp=int(row['q']),int(row['qprev']);alpha=Q(qp,q)
  w0,w1=q*q*(cut-high),q*q*(cut-low);phase0,phase1=1/w1-alpha,1/w0-alpha
  ck(Q('2.26820340')<phase0<phase1<Q('2.63655955'),'quoted_actual_phase_from_exact_root_endpoints')
  s=fan['samples'];F2=iv(s['2']['F']);F3=iv(s['3']['F'])
  ck(arb('-6.447337e-253')<F2<arb('-3.067335e-253'),'quoted_second_child_height')
  ck(arb('2.6539068e-253')<F3<arb('6.033908e-253'),'quoted_third_child_height')
  ck(s['1']['sign']==s['2']['sign']==-1 and all(s[str(n)]['sign']==1 for n in range(3,41)),'quoted_all_forty_child_signs')
  child=Q(*map(int,s['3']['center']))
  ck(not child<=yc<=cut,'physical_anchor_outside_uniform_interval')
  uniform=iv(fan['uniform_positive_tail_bound'] if owner_mode else fan['uniform_positive_tail_lower'])
  ck(uniform>arb('2.6539068e-253'),'quoted_uniform_complete_physical_tail_lower')
  for n in ('1','2'):
   D,p=iv(s[n]['D']),iv(s[n]['p_positive'])
   ck(D<0<p and (-D).log()+1-p<(arb(1)/4).log(),'quoted_negative_child_log_slab_screen')
  ck(iv(row['D'])>0,'terminal_one_same_height_positive')
  gap=iv(d['complete_source_gap_barrier'] if owner_mode else phys['complete_source_gap_consumer']['new_gap'])
  ck(gap>arb('2.75846881e4073'),'quoted_same_pair_gap_lower')
  ck(not d['original_pair_exclusion_claimed'],'original_pair_exclusion_not_claimed')
 out={'scope':'bounded independent note and unacquired-budget verification; conditional suppliers, no Lean',
  'program_sha256':sha(Path(__file__)),'independent_acquisition_sha256':sha(HERE/'independent_acquisition.json'),
  'owner_physical_sha256':sha(ROOT/'r594/native_child.json'),
  'left_after_100':st(chosen),'total_analytic_after_100':st(analytic),'nonleft_floor':st(nonleft),
  'first_extension_below_half_frequency':104,'preceding_left':st(left(26403)),'minimal_left':st(left(26404)),
  'all_quoted_result_bounds_checked':True,'finite_correction_acquired':False,
  'counts':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
 (HERE/'note_and_budget_checks.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
