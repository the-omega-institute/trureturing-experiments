"""Exact comparison of independently sealed all-block quadratic certificates."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(200000);ctx.prec=60000
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((ROOT/p).read_text())
def main():
    p=rd('r775/all_block_quadratic.json');r=rd('r775/review/all_blocks_review.json');base=rd('r770/subdivide_7k2.json');prev=rd('r774/quadratic_support.json')
    ck(sha(HERE/'review/all_blocks_review.py')=='7bfc076d6efe435888cfc8ffc593d3ae047d16bb7f9226aa4cd74dd873fc3715','sealed_independent_source_unchanged')
    ck(sha(HERE/'review/all_blocks_review.json')=='c99c589d7852faa9c5f2cec05d6b74a97fed4b918f83900ee38f98fccc3e5471','sealed_independent_result_unchanged')
    for obj,path in ((p,'all_block_quadratic.py'),(r,'review/all_blocks_review.py')):
        ck(obj['source_sha256']==sha(HERE/path),'source_hash')
        for dep,h in obj['dependency_sha256'].items():ck(sha(ROOT/dep)==h,'scientific_dependency_hash')
    ck(r['no_concurrent_owner_producer_read_before_sealing'],'independent_input_isolation')
    sums=[Q(0),Q(0)];incremental=[Q(0),Q(0)]
    for b in p['rows']:
        ck(Q(b['second_prefix_exact'])==Q(r['second_prefix_moments']['/'.join(b['labels'])]),'all_seventeen_original_second_prefix_moments')
        for cert in b['certificates']:
            kind='maximum' if cert['complement'] else 'minimum';i=int(cert['complement'])
            rr=next(v for v in r['certificate_rows'] if v['a']==b['a'] and v['b']==b['b'] and v['kind']==kind)
            for k in ('p','q','alpha','beta','gamma','actual_second','old_second'):
                ck(Q(cert[k])==Q(rr['certificate'][k]),'all_thirty_four_original_certificate_parameters')
            ck(Q(cert['second_mismatch_exact'])==Q(rr['certificate']['second_gap']),'all_thirty_four_second_moment_mismatches')
            gain=Q(cert['gain_exact']);ck(gain==Q(rr['scaled_gain'])>0,'all_thirty_four_scaled_gains')
            ck(Q(b['upper_exact' if i else 'lower_exact'])==Q(rr['new_bound']),'all_thirty_four_updated_block_endpoints')
            sums[i]+=gain
            if 'Scut' not in b['labels']: incremental[i]+=gain
    ck(sums==list(map(Q,p['total_gains_from_two_moment_exact']))==[Q(r['gains'][k]) for k in ('minimum','maximum')],
       'full_source_gains_exact')
    ck(incremental==list(map(Q,p['additional_fifteen_block_gains_exact'])) and
       [sums[i]-incremental[i] for i in (0,1)]==[Q(prev[k]) for k in ('new_source_lower_gain_exact','new_source_upper_gain_exact')],
       'incremental_gains_exclude_already_applied_two_children')
    ck(list(map(Q,p['interval_exact']))==list(map(Q,r['interval'])),'complete_infinite_interval_exact')
    for k in ('center_exact','radius_exact'): ck(Q(p[k])==Q(r[k]),'complete_signed_center_and_radius_exact')
    ck(p['remaining_radius_exact']==r['remaining_radius_exact']==base['remaining_radius_exact'],'complete_32K_continuation_literal')
    for name in ('complete_physical_level_bounds','all_retained_centers','all_retained_radii'):
        for x,y in zip(p[name],r[name]):ck(arb(x).overlaps(arb(y)),'independent_arb_output_intersection')
    for row in p['anchor_rows']:
        rr=next(v for v in r['anchor_rows'] if v['v']==row['v'])
        for k in ('lower','upper'):ck(arb(row[k]).overlaps(arb(rr[k])),'four_original_anchor_readings_overlap')
    ck(p['requested_band_certified'] and p['conditional_target_band']==r['conditional_band']==['50947/100000','50969/100000'],
       'both_debited_target_signs')
    ck(p['new_cutoffs']==r['new_cutoffs']==p['new_log_grid_nodes']==r['new_log_grid_nodes']==p['new_original_observations']==r['new_observations']==0,'no_new_arithmetic_observation_cutoff_or_log_grid_node')
    ck(len(p['all_twenty_original_components'])==len(p['all_retained_centers'])==len(p['all_retained_radii'])==20,'all_twenty_occurrences')
    hs,rs=p['replaced_slots']['head'],p['replaced_slots']['composite_radius']
    for i in range(20):
        if i!=hs:ck(p['all_retained_centers'][i]==base['all_retained_centers'][i],'nineteen_other_heads_literal')
        if i!=rs:ck(p['all_retained_radii'][i]==base['all_retained_radii'][i],'nineteen_other_radii_literal')
    ck(p['literal_N']==r['literal_N']==base['literal_N'] and p['gap_barrier_retained']==base['gap_barrier_retained']
       and p['both_original_equations_retained'] and p['both_anchored_errors_retained'] and p['both_actual_roots_same_W_required'],
       'native_equations_N_gap_anchors_and_roots_retained')
    ck(not p['universal_prefix_validity_verified'] and not p['physical_realization_verified'] and
       not p['fresh_supplier_to_current_Lean_linkage_verified'] and not p['actual_root_existence_and_window_membership_verified'] and
       not p['original_pair_excluded'] and not r['original_pair_excluded'] and not p['Lean_acceptance_claimed'] and not r['Lean_acceptance_claimed'],
       'formal_and_analytic_unverified_boundaries_explicit')
    files=['all_block_quadratic.py','all_block_quadratic.json','review/all_blocks_review.py','review/all_blocks_review.json']
    out={'scope':__doc__,'source_sha256':sha(Path(__file__)),'scientific_files_sha256':{f:sha(HERE/f) for f in files},
         'checks':dict(C),'total_checks':sum(C.values()),'producer_checks':p['total_checks'],'independent_checks':r['total_checks'],
         'Lean_acceptance_claimed':False,'original_pair_excluded':False,'verified_milestone_delta':0}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print('COMPARISON',out['total_checks'],'PRODUCER',out['producer_checks'],'INDEPENDENT',out['independent_checks'])
if __name__=='__main__':main()
