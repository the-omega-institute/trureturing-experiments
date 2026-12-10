"""Compare blind scalar data with the producer and complete-box consumer.

Suppliers remain conditional; no numerical check supplies Lean acceptance.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNTS=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,n):assert x,n;COUNTS[n]+=1
def iv(v):return arb(v[0]).union(arb(v[1]))
def qp(v):return Q(*map(int,v))
def main():
 ctx.prec=22000
 own=read(HERE/'independent_acquisition.json');phys=read(HERE/'independent_physical.json')
 audit=read(HERE/'joint_box_audit.json')
 p=read(HERE.parent/'refined_source.json');n=read(HERE.parent/'native_child.json')
 prior=read(ROOT/'r596/refined_source.json')
 ck(own['program_sha256']==sha(HERE/'independent_acquire.py'),'independent_acquisition_unchanged')
 ck(phys['program_sha256']==sha(HERE/'independent_physical.py'),'blind_physical_program_unchanged')
 ck(phys['acquisition_sha256']==sha(HERE/'independent_acquisition.json'),'blind_physical_input_unchanged')
 ck(p['program_sha256']==sha(HERE.parent/'refine_source.py'),'producer_program_identity')
 ck(n['program_sha256']==sha(HERE.parent/'native_child.py'),'native_program_identity')
 ck(n['source_sha256']==sha(HERE.parent/'refined_source.json'),'native_exact_source_identity')
 for k in ('input_sha256','old_source_sha256','baseline_sha256'):
  ck(p[k]==own[k],'same_exact_source_inputs')
 for k in ('K_bits','B_bits','left','right','h','replacement_old_K_bits','replacement_new_K_bits'):
  ck(p[k]==own[k],'same_finite_source_parameters')
 def key(row):return ('difference' if 'difference' in row['stage'] else 'left',row['j'])
 pn={key(r):arb(r['value']) for r in p['selected_nodes']}
 on={key(r):arb(r['value']) for r in own['nodes']}
 ck(len(pn)==len(on)==741 and set(pn)==set(on),'exact_same_741_unique_nodes')
 for k,v in on.items():ck(pn[k].contains(v),'every_producer_node_contains_independent_scalar')
 owncorrection=sum(on.values(),arb(0))/90
 for rnd in (590,592):
  vals=[v for k,v in on.items() if (k[0]=='left' and k[1]<=-25801)==(rnd==592)]
  subtotal=sum(vals,arb(0))/90
  ck(arb(p['replacement_corrections'][str(rnd)]).contains(subtotal),'each_replacement_correction_contains_independent_sum')
 pcorr=sum((arb(v) for v in p['replacement_corrections'].values()),arb(0))
 ck(pcorr.contains(owncorrection),'combined_replacement_contains_independent')
 finite=arb(read(ROOT/'r588/refined_source.json')['finite_grid'])+owncorrection
 for rnd in (591,593,594,595,596):
  data=read(ROOT/f'r{rnd}/refined_source.json')
  ck(p['retained_correction_sha256'][str(rnd)]==sha(ROOT/f'r{rnd}/refined_source.json'),'each_retained_correction_identity')
  ck(own['retained_corrections'][str(rnd)]==data['correction'],'each_retained_correction_value')
  finite+=arb(data['correction'])
 ck(arb(p['finite_grid']).contains(finite),'producer_finite_contains_independent_raw')
 ck(arb(p['finite_grid']).overlaps(arb(own['finite_grid'])),'serialized_finite_balls_overlap')
 ck(p['error_components']==own['error_components']==prior['error_components'],'nine_error_strings_literally_unchanged')
 ck(len(p['error_components'])==9,'all_nine_analytic_debits')
 for k in p['error_components']:
  ck(arb(p['error_components'][k]).overlaps(arb(own['error_components'][k])),'each_analytic_debit_overlaps')
 ck(p['reverse_conversion_debit_already_in_baseline']==prior['reverse_conversion_debit_already_in_baseline']==own['reverse_conversion_debit_already_in_baseline'],'reverse_conversion_debit_retained')
 er=sum((arb(v).upper() for v in p['error_components'].values()),arb(0))
 raw=finite+arb(0,er.upper())
 ck(arb(p['complete_source']).contains(raw),'producer_complete_contains_independent_raw')
 ck(arb(p['complete_source']).overlaps(arb(own['complete_source'])),'outward_serialized_complete_balls_overlap')
 ck(iv(n['complete_source_radius'])<arb('6.261e-257'),'complete_native_radius_target')
 ck(iv(phys['complete_source_radius'])<arb('6.261e-257'),'complete_independent_radius_target')
 ck(n['new_common_cf_length']==phys['common_cf_length']==2803,'same_common_prefix_length')
 ck(n['new_common_digits_after_2803']==phys['digits_after2803']==[],'no_new_digit_claimed')
 ck(n['unresolved_next_digit_range']==phys['next_digit_range']==[2,3],'same_unresolved_next_digit')
 nb=[qp(v) for v in n['original_root_band']];ib=[qp(v) for v in phys['physical']['root_band']]
 ck(max(nb[0],ib[0])<min(nb[1],ib[1]),'independent_original_root_tubes_overlap')
 # Different sound outward source unions yield different containing tubes;
 # compare the common directional guarantee, not equality of their widths.
 ck(iv(n['contraction'])>arb('2.39615') and iv(phys['contraction_from_r596'])>arb('2.39615'),'both_original_root_tubes_contract_by_common_bound')
 ck(iv(n['complete_source_gap_barrier']).overlaps(iv(phys['physical']['complete_source_gap_consumer']['new_gap'])),'same_complete_source_gap')
 ck(n['gap_barrier_full_denominator']==phys['physical']['complete_source_gap_consumer']['q_latest'],'same_full_gap_denominator')
 nf=n['fixed_stage2803_fan'];sf=phys['stage2803_fan'];af=audit['cases']['independent_precise']
 fixed=n['centers'][0]
 ck(fixed['r']==sf['cut'] and fixed['q']==sf['q'] and fixed['qprev']==sf['qprev'],'identical_full_stage2803_geometry')
 ck(nf['stage']==sf['stage']==2803 and nf['orientation']==sf['epsilon']==-1,'same_fixed_odd_orientation')
 ck(iv(nf['root_reciprocal_phase']).overlaps(iv(sf['reciprocal_phase'])),'root_phase_enclosures_overlap')
 for k,s in nf['samples'].items():
  t=sf['samples'][k]
  ck(s['center']==t['center'] and s['q']==t['full_q'],'each_same_full_child_geometry')
  ck(s['sign']==t['sign'],'each_same_height_sign')
  for a,b in (('F','F'),('D','D'),('p_positive','p_positive')):
   ck(iv(s[a]).overlaps(iv(t[b])),'each_physical_height_slope_enclosure_overlaps')
  D=iv(s['D']);pmin=iv(s['p_positive']).lower();B=max(arb(0),-D.lower())
  ck(B==0 or pmin>1+(4*B).log(),'every_serialized_joint_box_slab_certificate')
  ck(s['sign_independent_slab_certificate'] and s['center_slab_excluded'],'each_native_joint_box_verdict')
 ck(nf['unresolved_samples']==sf['unresolved_samples']==[3],'third_height_sign_remains_unresolved')
 ck(nf['all_integer_first_fan_center_slabs_excluded'] and af['all_first_fan_slabs_excluded'],'whole_fan_joint_box_conclusion_agrees')
 ck(nf['all_later_child_heights_positive'] and sf['uniform_positive_tail_acquired'],'uniform_positive_tail_agrees')
 ck(iv(nf['uniform_positive_tail_bound'])>0 and iv(sf['uniform_positive_tail_lower'])>0,'both_directed_tail_lower_bounds_positive')
 ck(nf['terminal_one_opposite_orientation_slab_excluded'] and sf['terminal_one_slab_excluded'],'terminal_one_slab_agrees')
 ck(audit['cases']['prior']['all_first_fan_slabs_excluded'],'same_entire_fan_already_from_prior_source')
 ck(not n['original_pair_exclusion_claimed'] and not n['Lean_verification_claimed'] and n['verified_metric_delta']==0,'producer_claims_preserve_boundary')
 result={'scope':'independent scalar/source/geometry/joint-box comparison; conditional suppliers; not Lean',
  'program_sha256':sha(Path(__file__)),'producer_source_sha256':sha(HERE.parent/'refined_source.json'),
  'producer_native_sha256':sha(HERE.parent/'native_child.json'),
  'independent_acquisition_sha256':sha(HERE/'independent_acquisition.json'),
  'independent_physical_sha256':sha(HERE/'independent_physical.json'),
  'joint_box_audit_sha256':sha(HERE/'joint_box_audit.json'),
  'compared_nodes':741,'all_node_balls_contain_independent':True,
  'complete_fan_excluded_without_height_sign':True,'height_sign_unresolved':True,
  'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,
  'counts':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
 (HERE/'comparison.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps(result,indent=2))
if __name__=='__main__':main()
