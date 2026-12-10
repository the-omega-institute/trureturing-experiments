"""Compare independently reconstructed same-source conditional consumers.

Requires Python >=3.12 and python-flint. This is finite evidence, not Lean.
"""
from pathlib import Path
from fractions import Fraction as Q
import hashlib, json, sys
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def box(v):return arb(v[0]).union(arb(v[1]))
def band(v):return [Q(int(a),int(b)) for a,b in v]

def main():
    ctx.prec=22000;checks=[]
    def ck(x,name):assert x,name;checks.append(name)
    n=read(HERE/'native_child.json');r=read(HERE/'review/independent_consumed.json')
    s=read(HERE/'refined_source.json');p=r['physical'];f=n['next_full_fan'];g=p['fan']
    ck(n['program_sha256']==sha(HERE/'native_child.py'),'native_source_identity')
    ck(r['program_sha256']==sha(HERE/'review/independent_checks.py'),'review_source_identity')
    ck(s['program_sha256']==sha(HERE/'refine_source.py'),'acquisition_source_identity')
    ck(n['source_sha256']==r['refined_source_sha256']==sha(HERE/'refined_source.json'),'one_acquired_source')
    ck(n['input_sha256']==r['input_sha256']==s['input_sha256'],'one_original_input')
    ck(s['node_counts']=={'new_left':400,'signed_cutoff_difference':341},'exact_acquisition_partition')
    ck((s['K_bits'],s['B_bits'],s['left'],s['right'],s['h'],s['cutoff_difference_last_index'])==
       (408,424,25400,580,'1/90',-24660),'exact_original_grid_refinement')
    ck(isinstance(s['resumed_producer_sha256'],str) and s['resumed_nodes']==700,'actual_saved_prefix_reuse')
    ck(arb(s['analytic_radius'])<arb('1.810409e-244'),'complete_analytic_budget')
    ck(arb(s['finite_grid_radius'])<arb('3.368e-259'),'propagated_finite_arithmetic')
    for k,v in r['errors'].items():ck(arb(s['error_components'][k]).overlaps(box(v)),'same_error_'+k)
    ck(n['new_common_cf_length']==p['common_cf_length']==2787,'same_full_common_word_length')
    ck(n['new_common_digits_after_2783']==p['new_digits_after_2783']==[1,1,73,1],'same_four_added_digits')
    ck(n['unresolved_next_digit_range']==p['unresolved_next_digit_range']==[3,4],'same_unresolved_next_digit_range')
    nl,nh=band(n['original_root_band']);rl,rh=band(p['root_band'])
    ol,oh=band(read(HERE.parent/'r587/native_child.json')['original_root_band'])
    ck(ol<nl<nh<oh and ol<rl<rh<oh,'both_tubes_refine_original_tube')
    ck(max(nl,rl)<min(nh,rh),'independent_exact_rational_tubes_overlap')
    ck(box(n['band_width']).overlaps(box(p['root_width'])),'same_root_width')
    ck(box(n['band_width'])<arb('7.94804e-2876'),'root_width_bound')
    ck(box(n['contraction']).overlaps(box(p['contraction_from_r587'])),'same_contraction')
    ck(box(n['contraction'])>arb('43516.48'),'contraction_bound')
    gg=p['complete_source_gap_consumer']
    ck(n['gap_barrier_full_denominator']==gg['q_latest'],'full_latest_denominator_used_for_gap')
    ck(box(n['complete_source_gap_barrier']).overlaps(box(gg['new_gap'])),'same_complete_source_gap')
    ck(box(n['complete_source_gap_barrier'])>arb('3.24693e4068'),'new_strict_gap_barrier')
    ck(box(n['gap_barrier_ratio_to_r575']).overlaps(box(gg['new_over_old_ratio'])),'same_gap_improvement')
    ck(box(n['gap_barrier_ratio_to_r575'])>56880,'gap_improvement_bound')
    bystage={c['stage']:c for c in n['centers']}
    for c in p['centers']:
        a=bystage[c['stage']]
        ck(a['q']==c['q'] and a['qprev']==c['qprev'] and a['r']==c['center'],'full_center_'+str(c['stage']))
        for k in ('F','D','p'):ck(box(a[k]).overlaps(box(c[k])),'center_'+k+'_'+str(c['stage']))
        ck(a['center_slab_excluded_by_signed_size']==c['middle_slab_excluded'],'same_center_slab_'+str(c['stage']))
    ck(f['even_stage']==g['even_stage']==2786,'same_even_cut')
    ck(f['first_negative_index']==g['first_negative_index']==2,'same_first_strict_negative_sample')
    ck(f['all_n_ge_one_slab_excluded'] and g['all_n_ge_one_slab_excluded'],'same_complete_fan_screen')
    ck(f['terminal_one_center_slab_excluded'] and g['terminal_one_center_slab_excluded'],'same_terminal_one_screen')
    ck(box(f['n_one']['F']).overlaps(box(g['samples']['1']['F'])),'same_direct_n_one_sign')
    ck(-box(f['samples']['2']['D'])>arb('6.89538e4068'),'large_negative_n_two_residual')
    ck(box(bystage[2786]['u_root'])>arb('0.76028'),'roots_above_half_cylinder_domain')
    ck(not f['half_cylinder_modulus_used_at_crossing'],'no_derivative_extrapolation')
    ck(not n['original_root_exclusion_claimed'] and not p['original_pair_excluded'],'pair_exclusion_not_claimed')
    ck(not p['middle_slab_necessity_claimed'],'middle_slab_not_assumed_necessary')
    out={'scope':'finite cross-comparison of conditional mathematical consumers; not Lean',
        'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
        'checks':checks,'assertions':len(checks),'original_pair_excluded':False,
        'Lean_verification_claimed':False,'verified_metric_delta':0}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'assertions':len(checks),'all_passed':True,'metric_delta':0}))
if __name__=='__main__':main()
