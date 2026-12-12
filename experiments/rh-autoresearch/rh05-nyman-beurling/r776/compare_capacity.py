"""Compare sealed independent movable-node certificates and native consumer."""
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
    p=rd('r776/capacity_quadratic.json');r=rd('r776/review/capacity_review.json')
    base=rd('r770/subdivide_7k2.json');prev=rd('r775/all_block_quadratic.json')
    ck(sha(HERE/'review/capacity_review.py')=='77f2e45f922b81fcfcba292bba537477375e4b2a0301e9da820554dcdf7f2a1e','independent_source_sealed_before_comparison')
    ck(sha(HERE/'review/capacity_review.json')=='fc6e817741595a03469e9a33905312c89889cc25ab24f0e969c7709ad10be2c0','independent_result_sealed_before_comparison')
    for obj,path in ((p,'capacity_quadratic.py'),(r,'review/capacity_review.py')):
        ck(obj['source_sha256']==sha(HERE/path),'scientific_source_hash')
        for dep,h in obj['dependency_sha256'].items():ck(sha(ROOT/dep)==h,'scientific_input_hash')
    ck(r['no_concurrent_r776_producer_read_before_sealing'],'independent_input_isolation')
    totals=[Q(0),Q(0)];increments=[Q(0),Q(0)]
    for block in p['rows']:
        for i,cert in enumerate(block['certificates']):
            rr=next(row for row in r['certificate_rows'] if row['a']==block['a'] and row['b']==block['b'] and row['kind']==('maximum' if i else 'minimum'))
            cc=rr['certificate']
            for key in ('p','q','s','B'):ck(cert[key]==cc[key],'all_original_selected_contact_indices_exact')
            for k1,k2 in (('delta','second_gap'),('gamma','gamma_s'),('capacity_exact','K_s')):
                ck(Q(cert[k1])==Q(cc[k2]),'all_original_exact_dual_parameters')
            ck(Q(cert['gain_exact'])==Q(rr['scaled_gain'])>0,'all_thirty_four_complete_gains_exact')
            ck(Q(cert['incremental_gain_exact'])==Q(rr['additional_gain'])>0,'all_thirty_four_incremental_gains_exact')
            ck(Q(block['upper_exact' if i else 'lower_exact'])==Q(rr['new_bound']),'all_block_endpoints_exact')
            ck(cc['left_clipped'] and cc['s']==cc['q'] and Q(cc['second_gap'])>Q(cc['K_s'])
               and not cc['dual_equality_candidate']['box_feasible'] and not cc['dual_equality_candidate']['all_moments_consistent'],
               'family_optimality_does_not_assert_full_box_attainment')
            totals[i]+=Q(cert['gain_exact']);increments[i]+=Q(cert['incremental_gain_exact'])
    ck(totals==list(map(Q,p['total_gains_exact']))==[Q(r['gains'][k]) for k in ('minimum','maximum')],'complete_total_gains_exact')
    ck(increments==list(map(Q,p['incremental_gains_exact']))==[Q(r['additional_gains'][k]) for k in ('minimum','maximum')],'complete_incremental_gains_exact')
    ck(all(totals[i]-increments[i]==Q(prev['total_gains_from_two_moment_exact'][i]) for i in (0,1)),'old_certificates_charged_once')
    ck(list(map(Q,p['interval_exact']))==list(map(Q,r['interval']))==list(map(Q,r['raw_interval'])),'complete_infinite_raw_and_intersected_interval_exact')
    for key in ('center_exact','radius_exact'):ck(Q(p[key])==Q(r[key]),'signed_center_radius_exact')
    ck(p['remaining_radius_exact']==r['remaining_radius_exact']==base['remaining_radius_exact'],'complete_continuation_literal')
    for x,y in zip(p['complete_physical_level_bounds'],r['physical_level_bounds']):
        ck(arb(x).overlaps(arb(y)),'direct_twenty_term_physical_reconstructions_overlap')
    for name in ('all_retained_centers','all_retained_radii'):
        changed=p['replaced_slots']['head' if name=='all_retained_centers' else 'composite_radius']
        for i,(x,y) in enumerate(zip(p[name],r[name])):
            ck(arb(x).overlaps(arb(y)) if i==changed else x==y,'independent_source_slots_match_literal_or_outward_interval')
    anchor_differences=[]
    for row in p['anchor_rows']:
        rr=next(v for v in r['anchor_rows'] if Q(v['v'])==Q(row['v']))
        for key in ('lower','upper'):
            discrepancy=abs(arb(row[key])-arb(rr[key])).upper();anchor_differences.append(discrepancy)
            ck(discrepancy<arb('1e-370'),'anchor_endpoint_difference_below_seventy_digit_comparison_budget')
    ck(p['requested_band_certified'] and r['target_band_certified'] and list(map(Q,p['conditional_target_band']))==list(map(Q,r['conditional_band'])), 'requested_conditional_band_with_all_debits')
    ck(p['new_cutoffs']==r['new_cutoffs']==p['new_log_grid_nodes']==r['new_log_grid_nodes']==p['new_original_observations']==r['new_observations']==0,'no_new_original_acquisition')
    ck(len(p['all_twenty_original_components'])==len(p['all_retained_centers'])==len(p['all_retained_radii'])==20,'all_twenty_occurrences')
    hs,rs=p['replaced_slots']['head'],p['replaced_slots']['composite_radius']
    for i in range(20):
        if i!=hs:ck(p['all_retained_centers'][i]==base['all_retained_centers'][i],'nineteen_other_heads_literal')
        if i!=rs:ck(p['all_retained_radii'][i]==base['all_retained_radii'][i],'nineteen_other_radii_literal')
    native=r['retained_native_obligations']
    for key in ('literal_N','gap_barrier_retained','both_original_equations_retained','both_actual_roots_same_W_required','both_anchored_errors_retained'):
        ck(p[key]==native[key]==base[key],'original_N_equations_window_gap_anchor_obligations')
    ck(not p['universal_prefix_validity_verified'] and not p['physical_realization_verified'] and not p['fresh_supplier_to_current_Lean_linkage_verified']
       and not p['actual_root_existence_and_window_membership_verified'] and not p['original_pair_excluded'] and not r['original_pair_excluded']
       and not p['Lean_acceptance_claimed'] and not r['Lean_acceptance_claimed'] and not p['full_three_moment_box_optimality_claimed'], 'unverified_boundaries_explicit')
    files=['capacity_quadratic.py','capacity_quadratic.json','review/capacity_review.py','review/capacity_review.json']
    result={'scope':__doc__,'source_sha256':sha(Path(__file__)),'scientific_files_sha256':{f:sha(HERE/f) for f in files},'checks':dict(C),'total_checks':sum(C.values()),
            'maximum_anchor_endpoint_discrepancy':max(anchor_differences).str(80),'anchor_comparison_budget':'1e-370',
            'producer_checks':p['total_checks'],'independent_checks':r['total_checks'],'Lean_acceptance_claimed':False,'original_pair_excluded':False,'verified_milestone_delta':0}
    (HERE/'comparison.json').write_text(json.dumps(result,indent=2)+'\n')
    print('COMPARISON',result['total_checks'],'PRODUCER',result['producer_checks'],'INDEPENDENT',result['independent_checks'])
if __name__=='__main__':main()
