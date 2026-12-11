"""Bind independent parent checks to the same unchanged physical source inputs."""
from collections import Counter
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
SEALED='9ad706f22c5b8523ee2161120c1a85857a416d7b96e89cce64a325a1abed1d3d'
CHECKS=Counter()
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(v,label):
    assert v,label
    CHECKS[label]+=1
def read(p): return json.loads((HERE/p).read_text())
def st(x): return x.str(150,more=True)

def main():
    ctx.prec=60000
    own,src,rev=map(read,('parent10.json','refined_source.json','review/independent_parent10.json'))
    old=json.loads((ROOT/'r667/refined_source.json').read_text())
    ck(own['program_sha256']==src['program_sha256']==sha(HERE/'evaluate_parent10.py'),
       'current_owner_program_bound')
    ck(rev['program_sha256']==SEALED==sha(HERE/'review/independent_parent10.py') and
       rev['owner_r668_outputs_read'] is False,'independent_checker_sealed_before_owner_outputs')
    ck(own['new_complete_source_sha256']==sha(HERE/'refined_source.json'),'exact_fresh_complete_source_bound')
    for p,h in own['dependency_sha256'].items():
        ck(sha(ROOT/p)==h==rev['dependency_sha256'][p], 'all_fixed_inputs_agree')
    ck(src['finite_grid']==rev['finite_grid']==old['finite_grid'], 'finite_midpoint_and_radius_byte_exact')
    ck(src['error_components']==rev['error_components']==old['error_components'] and
       len(src['error_components'])==20, 'all_twenty_error_strings_byte_exact')
    for v in src['error_components'].values(): ck(arb(v)>0,'every_analytic_debit_positive')
    for k in ('reconstructed_R630_parts','reconstruction_stages','reverse_conversion_explicit_radius'):
        ck(src[k]==old[k], 'all_actual_finite_and_reverse_conversion_leaves_retained')
    analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    raw=arb(src['finite_grid'])+arb(0,analytic.upper())
    for encoded in (src['complete_source'],rev['complete_source']):
        parsed=arb(encoded)
        ck(parsed.contains(raw),'fresh_serialization_contains_same_complete_reconstruction')
        ck(arb(old['complete_source']).contains(parsed), 'fresh_serialization_inside_old_outward_ball')
        ck(parsed.rad()<arb(old['complete_source']).rad(), 'only_representation_enlargement_removed')
    for a,b in zip(own['old_parent_level_bounds'],rev['old_saved_union_parent_level_bounds']):
        ck(arb(a).overlaps(arb(b)), 'same_old_parent_endpoints')
    a,b=map(arb,own['parent_level_bounds']); c,d=map(arb,rev['parent_level_bounds'])
    ck(a<c<d<b<0,'independent_parent_interval_inside_owner_outward_interval')
    ck(arb('-1.09329368e-293')<a and b<arb('-6.95599e-297'), 'safe_complete_parent_bounds')
    lo,hi=map(arb,own['actual_V16_band'])
    rlo,rhi=map(arb,rev['actual_same_original_root_s_band'])
    ck(arb('10.01509927')<lo<rlo<rhi<hi<arb('58.67329266'),
       'both_original_root_bands_above10_without_sign_based_branch_selection')
    nlo,nhi=map(arb,own['next_negative_return_band'])
    rnlo,rnhi=map(arb,rev['next_reciprocal_band'])
    ck(arb('0.02054514797')<nlo<rnlo<rnhi<nhi<arb('66.22835993'),
       'same_legal_negative_reciprocal_band')
    ck(own['parent_native_w']==rev['parent_native_w']=='26338835/128127694', 'same_native_parent')
    for k in ('parent_physical_denominator_digits','parent_original_H_denominator_digits'):
        ck(own[k]==rev[k], 'both_full_original_denominator_sizes')
    ck(own['parent_sign']==rev['parent_sign']==-1 and
       own['parent_straddle_excluded'] and rev['parent_straddle_excluded'], 'same_conditional_parent_judgment')
    for d in (own,rev):
        ck(arb(d['parent_straddle_log_magnitude_upper'])<683<arb('4.56552057228522e4094')<
           arb(d['parent_straddle_log_window_lower']), 'complete_straddle_margin')
        ck(d['necessary_gap_log_lower']==own['necessary_gap_log_lower'] and
           arb(d['necessary_gap_log_lower'])>arb('3.57218044054884e4094'), 'same_stronger_inherited_gap_barrier')
        ck(d['new_signed_nodes']==0 and d['verified_metric_delta']==0, 'no_acquisition_or_verified_metric_increment')
        ck(not any(d[k] for k in ('fixed_T0_changed','literal_N_changed','physical_realization_verified',
             'original_pair_excluded','Lean_acceptance_claimed')), 'conditional_scope_not_overclaimed')
    ck(own['optional_sharpening_applied'] is False and src['replacement_component'] is None,
       'optional_analytic_tail_bound_not_used')
    ck(arb(own['optional_sharpened_second_odd_right']).overlaps(
       arb(rev['optional_new_complete_second_odd_right_not_applied'])), 'optional_bound_agrees')
    files=('evaluate_parent10.py','parent10.json','refined_source.json',
        'review/independent_parent10.py','review/independent_parent10.json')
    out={'scope':'independent comparison of complete same-source conditional parent10 evaluation',
        'program_sha256':sha(Path(__file__)), 'dependency_sha256':{p:sha(HERE/p) for p in files},
        'all_twenty_analytic_strings_unchanged':True,'finite_grid_unchanged':True,
        'source_change':'tighter proved-containing outward serialization only',
        'conditional_parent_sign':-1,'same_original_pair_above10':True,
        'safe_s_band':['10.01509927','58.67329266'],
        'safe_next_negative_return_band':['0.02054514797','66.22835993'],
        'same_original_pair_excluded':False,'new_signed_nodes':0,
        'Lean_acceptance_claimed':False,'physical_realization_verified':False,'verified_metric_delta':0,
        'assertions':dict(CHECKS),'total_assertions':sum(CHECKS.values()),
        'owner_assertions':own['total_assertions'],'reviewer_assertions':rev['total_assertions']}
    (HERE/'comparison_and_next.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__': main()
