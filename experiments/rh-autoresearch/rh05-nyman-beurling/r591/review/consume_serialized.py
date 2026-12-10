"""Consume serialized owner data using cached independent all-34 acquisition.

No source node is reevaluated. Analytic suppliers remain conditional.
"""
from __future__ import annotations
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import hashlib,importlib.util,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNTS=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def ck(x,n):assert x,n;COUNTS[n]+=1
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def ob(v):return [v.lower().str(110,more=True),v.upper().str(110,more=True)]
def pair(q):return [str(q.numerator),str(q.denominator)]
def main():
 ctx.prec=1536
 original=read(HERE/'independent_acquisition.json');pre=read(HERE/'independent_result.json')
 d=read(ROOT/'r591/refined_source.json');old=read(ROOT/'r590/refined_source.json')
 inp=read(ROOT/'r519/input.json')
 ck(original['program_sha256']==sha(HERE/'independent_checks.py'),'cached_acquisition_program_identity')
 ck(original['input_sha256']==d['input_sha256']==sha(ROOT/'r519/input.json'),'same_original_input')
 ck(original['old_source_sha256']==d['old_source_sha256']==sha(ROOT/'r590/refined_source.json'),'same_old_finite_source')
 ck((d['K_bits'],d['B_bits'],d['left'],d['right'],d['h'])==(416,432,25800,580,'1/90'),'current_cutoff_and_grid_preserved')
 ck(d['recovered_cutoff_K_bits']==[400,408] and (d['recovered_first_index'],d['recovered_last_index'])==(-24659,-24626),'exact_recovered_block')
 ck(d['remaining_Abel_tail_first_index']==-24625 and d['remaining_Abel_split_index']==-24626,'next_node_remaining_tail')
 ownnodes={r['j']:arb(r['flattened_difference']) for r in original['signed_nodes']}
 ownernodes={r['j']:arb(r['value']) for r in d['selected_nodes']}
 ck(set(ownnodes)==set(ownernodes)==set(range(-24659,-24625)),'same_34_actual_nodes')
 for j in ownnodes:ck(ownernodes[j].contains(ownnodes[j]),'all_scalar_nodes_contain_independent_flattened')
 correction=sum(ownnodes.values(),arb(0))/90
 ck(arb(d['correction']).contains(correction),'owner_correction_contains_independent_cached_sum')
 finite=arb(old['finite_grid'])+correction
 ck(arb(d['finite_grid']).contains(finite),'owner_finite_contains_independent_cached_reconstruction')
 inherited=load('r591_consume_legacy_independent',ROOT/'r590/review/independent_checks.py')
 er=inherited.errors(inp)
 a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
 C2,C3=inherited.discrepancy(int(inp['A']),int(inp['S']),2**408)
 n0=arb(2**400+1);ts=(-arb(24626)/90).exp()
 remaining=(ab(C2)+abs(a)*ab(C3)/(3*n0))*(-n0*ts).exp()*(ts**2+2*ts/n0+2/n0**2)
 er['omitted_r588_cutoff_increment']=remaining
 for k,v in er.items():ck(arb(d['error_components'][k]).contains(v),'all_owner_analytic_debits_contain_independent_recomputation')
 ck(d['reverse_conversion_debit_already_in_baseline']==old['reverse_conversion_debit_already_in_baseline'],'reverse_conversion_debit_preserved')
 analytic=sum((v.upper() for v in er.values()),arb(0))
 own_source=finite+arb(0,analytic.upper());serialized=arb(d['complete_source'])
 ck(serialized.contains(own_source),'serialized_source_contains_independent_complete_source')
 source=own_source.union(serialized)
 ck(source.rad()>=arb(d['complete_radius']),'serialization_widening_charged')
 ctx.prec=22000
 phys=inherited.physical(inp,source)
 low,high=(Q(int(p[0]),int(p[1])) for p in phys['root_band'])
 oldphys=read(ROOT/'r590/native_child.json')
 oldlow,oldhigh=(Q(int(p[0]),int(p[1])) for p in oldphys['original_root_band'])
 ck(oldlow<low<high<oldhigh,'serialized_band_nested_in_r590')
 ds,nxt=inherited.common_cf(low-int(inp['chart_integer']),high-int(inp['chart_integer']))
 ck(ds[:2792]==inherited.common_cf(oldlow-int(inp['chart_integer']),oldhigh-int(inp['chart_integer']))[0],'whole_r590_common_word_preserved')
 sm=read(ROOT/'r519/smooth.json');physical=read(ROOT/'r558/joint_supplier.json')['physical']
 scale=arb(10)**sm['smooth_floor_places']
 smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 anchor=smooth-source+arb(0,green);Y=arb(physical['fresh_Y_ball_absolute_precision_retained'])
 yc=Q(int(inp['y_num']),int(inp['y_den']))
 def domain(x):return abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1
 def val(x):
  ck(domain(x),'fan_point_in_original_physical_supplier_domain')
  h=ab(abs(x-yc));return anchor+Y*ab(x-yc)+arb(0,(14*h+h*(-h.log()+arb(3)/2)).upper())
 row=next(v for v in oldphys['centers'] if v['stage']==2792)
 cut=Q(int(row['r'][0]),int(row['r'][1]));q,qp=int(row['q']),int(row['qprev']);alpha=Q(qp,q)
 ck(cut.denominator==q,'stage2792_same_reduced_full_denominator')
 u0,u1=q*q*(low-cut),q*q*(high-cut)
 samples={}
 for n in range(1,7):
  child=cut+Q(1,q*(n*q+qp));qc=n*q+qp
  ck(child.denominator==qc,'child_full_reduced_physical_denominator')
  F=val(child);D=arb(qc)**3*F;sign=1 if F>0 else -1 if F<0 else 0
  samples[str(n)]={'center':pair(child),'full_q':str(qc),'q_bits':qc.bit_length(),
   'F':ob(F),'D':ob(D),'sign':sign,'in_new_root_band':low<=child<=high}
 ck(samples['4']['sign']==-1 and not samples['4']['in_new_root_band'],'fourth_child_strictly_negative_and_outside_new_tube')
 ck(ds[2792:]==[3,1],'two_new_common_digits')
 out={'scope':'cached independent all-34 acquisition consumed with complete serialized source; not Lean',
  'program_sha256':sha(Path(__file__)),'cached_acquisition_sha256':sha(HERE/'independent_acquisition.json'),
  'cached_result_sha256':sha(HERE/'independent_result.json'),'owner_source_sha256':sha(ROOT/'r591/refined_source.json'),
  'input_sha256':sha(ROOT/'r519/input.json'),'new_node_evaluations':0,
  'physical':phys,'stage2792_fan':{'cut':pair(cut),'q':str(q),'qprev':str(qp),
   'normalized_roots':ob(ab(u0).union(ab(u1))),
   'reciprocal_phase':ob(ab(1/u1-alpha).union(ab(1/u0-alpha))),'samples':samples,
   'original_pair_exclusion_claimed':False},
  'r590_to_new_width_contraction':ob(ab((oldhigh-oldlow)/(high-low))),
  'complete_source_radius':ob(source.rad()),'complete_serialized_radius':ob(serialized.rad()),
  'all_error_components_and_reverse_conversion_preserved':True,
  'counts':dict(COUNTS),'inherited_counts':dict(inherited.COUNT),
  'total_assertions':sum(COUNTS.values())+sum(inherited.COUNT.values()),
  'both_original_equations_fixed_T0_literal_N_preserved':True,'original_pair_exclusion_claimed':False}
 target=HERE/'independent_consumed.json';target.write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({'source_radius':out['complete_source_radius'],'common_cf_length':len(ds),
 'digits_after2792':ds[2792:],'next_digit_range':nxt,'fourth_child_F':samples['4']['F'],
 'reciprocal_phase':out['stage2792_fan']['reciprocal_phase'],
 'gap':phys['complete_source_gap_consumer']['new_gap'],
 'width':phys['root_width'],'contraction':out['r590_to_new_width_contraction'],
 'total_assertions':out['total_assertions'],'new_node_evaluations':0},indent=2))
if __name__=='__main__':main()
