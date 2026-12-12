"""Compare independently sealed original moments, exact tails and physical consumers.

The exact finite observations are checked; universal prefix bounds, physical
realization and both actual roots' original-window membership remain hypotheses.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(200000);ctx.prec=60000
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;C=Counter()
def ck(ok,name):
    assert ok,name
    C[name]+=1
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def rd(path):return json.loads((HERE/path).read_text())
def aa(q):q=Q(q);return arb(q.numerator)/q.denominator
def out(x):return x.str(100,more=True)

def main():
    a,b=rd('subdivide_7k2.json'),rd('review/subdivision_review.json')
    gain=rd('review/gain_review.json')
    ck(sha(HERE/'review/gain_review.py')=='5c9773bd92440619f7cfc7b3d6310332cad1f62f5755e6e72dd378af0828d29d','independent_gain_source_sealed')
    ck(sha(HERE/'review/gain_review.json')=='fc737eaf8235be5a3bef0bda4fe42b961426348f087a0e38b0657ce55320a410','independent_gain_result_sealed')
    ck(gain['no_current_round_producer_read'] and not gain['Lean_acceptance_claimed'],'gain_audit_claim_boundary')
    for p,h in gain['huge_original_certificate']['dependency_sha256'].items():
        ck(sha(ROOT/p)==h,'independent_huge_gain_inputs_bound')
    for x,y in zip(a['coarse_extremizer_mismatches'],gain['huge_original_certificate']['rows'],strict=True):
        ck((x['kind']=='maximum')==y['maximum'],'same_coarse_extremizer_orientation')
        for xx,yy in [('quantitative_H','H'),('quantitative_Hfirst','H1'),('quantitative_gain_lower','mass_bound_exact'),('quantitative_first_gain_lower','first_position_bound_exact'),('actual_gain','actual_gain_exact'),('joint_gain_lower','joint_bound_exact'),('j','j'),('k','k')]:
            ck(Q(x[xx])==Q(y[yy]),'all_huge_gain_certificates_match_exactly')
    ck(sha(HERE/'review/subdivision_review.py')=='03ceabd4173dfdcdecfbe77705ec89ecdbacbe92acd6eb72ffe8e68cec8e3ff5', 'independent_source_sealed')
    ck(sha(HERE/'review/subdivision_review.json')=='d09eedce86ae0d17db950c165a36b54826be0ac9673b2c81af76e182b9b00815', 'independent_result_sealed')
    for obj in (a,b):
        ck(obj['program_sha256']==sha(HERE/('subdivide_7k2.py' if obj is a else 'review/subdivision_review.py')), 'program_matches_result')
        for p,h in obj['dependency_sha256'].items():ck(sha(ROOT/p)==h,'dependency_hash_bound')
    ck(not any(p.startswith('r770/') for p in b['dependency_sha256']), 'independent_no_current_producer_dependency')
    ck(a['cutoffs']==b['cutoffs'] and a['new_cutoffs']==b['new_cutoffs']==1 and a['new_log_grid_nodes']==b['new_log_grid_nodes']==0, 'same_eighteen_cutoffs_one_original_endpoint_no_log_grid')
    for lab,n in zip(a['labels'],a['cutoffs'],strict=True):
        for k in ('X','Z','V','W'):
            ck(Q(a['moments_exact'][k+'_'+lab])==Q(b['original_moments'][n][k]),'all_seventy_two_original_observations_exact')
    for x,y in zip(a['blocks'],b['blocks'],strict=True):
        for key,other in [('a','a'),('b','b'),('sum_exact','S'),('first_moment_exact','T'),('t','t'),('z','z'),('lower','lo'),('upper','hi')]:
            ck(Q(x[key])==Q(y[other]),'all_seventeen_block_observations_and_extrema_exact')
        ck(Q(x['zmin'])<Q(x['z'])<Q(x['zmax']), 'original_moment_interior_retained')
        ck(Q(x['lower_gain_exact'])>0 and Q(x['upper_gain_exact'])>0, 'each_source_endpoint_strict_gain')
    ck(list(map(Q,a['raw_interval_exact']))==list(map(Q,b['interval'])), 'complete_raw_interval_exact')
    ck(list(map(Q,a['intersection_bounds_exact']))==list(map(Q,b['intersection'])), 'complete_intersection_exact')
    for x,y in [('intersection_center_exact','center_exact'),('intersection_radius_exact','radius_exact')]:
        ck(Q(a[x])==Q(b[y]),'exact_complete_center_radius')
    ck(Q(a['remaining_radius_exact'])==sum(map(Q,b['complete_retained_radius_parts'].values()),Q(0)), 'full_mean_B2_B3_continuations_exact')
    phy=b['physical_consumer']
    ck(a['all_twenty_original_components']==phy['all_twenty_original_components'] and len(a['all_twenty_original_components'])==20, 'all_twenty_occurrences_same_order')
    hs,rs=a['replaced_slots']['head'],a['replaced_slots']['composite_radius']
    for i in range(20):
        if i!=hs:ck(a['all_retained_centers'][i]==phy['all_retained_centers'][i], 'nineteen_other_centers_literal')
        if i!=rs:ck(a['all_retained_radii'][i]==phy['all_retained_radii'][i], 'nineteen_other_radii_literal')
    diffs=[]
    for k,d in zip(('lower','upper'),a['complete_parent_level_bounds'],strict=True):
        safe=arb(d);direct=arb(phy['intersected_reference_F'][k])
        ck((safe<direct) if k=='lower' else (safe>direct), 'producer_outward_contains_independent_physical_endpoint')
        diff=abs(safe-direct);diffs.append(diff.upper())
        ck(diff<arb('3e-306'),'physical_aggregation_excess_kept')
    common={Q(v['v']) for v in a['anchor_rows']} & {Q(v['v']) for v in b['anchor_rows']}
    ck(set(map(Q,a['requested_band'])).issubset(common) and len(common)>=6,'both_requested_and_prior_anchors_common')
    for x in b['anchor_rows']:
        if Q(x['v']) not in common:continue
        y=next(v for v in a['anchor_rows'] if Q(v['v'])==Q(x['v']))
        ck(x['physical_denominator']==y['physical_denominator'] and x['Hphys_denominator']==y['Hphys_denominator'], 'original_full_physical_and_H_denominators')
        ck(arb(y['lower'])<arb(x['lower']) and arb(x['upper'])<arb(y['upper']), 'producer_outward_contains_independent_anchor')
    ck(a['requested_band_certified'] and b['target_certified'], 'both_requested_anchor_signs')
    ck(a['both_original_equations_retained'] and a['both_actual_roots_same_W_required'] and a['both_anchored_errors_retained'], 'original_obligations_retained')
    for k in ('Lean_acceptance_claimed','original_pair_excluded','shift61_used'):
        ck(a[k] is b[k] is False, 'no_unverified_acceptance_or_exclusion')
    ck(a['verified_milestone_delta']==b['verified_milestone_delta']==0, 'no_milestone_claim')
    prior=json.loads((ROOT/'r769/subdivide_9k4.json').read_text())
    ck(a['remaining_radius_exact']==prior['remaining_radius_exact'],'complete32K_continuation_literal')
    old=next(row for row in prior['blocks'] if row['labels']==['R','J'])
    children=[row for row in a['blocks'] if 'Scut' in row['labels']]
    ck(len(children)==2,'exactly_two_children')
    gl=sum((Q(v['lower']) for v in children),Q(0))-Q(old['lower'])
    gu=Q(old['upper'])-sum((Q(v['upper']) for v in children),Q(0))
    ck(gl>0 and gu>0,'both_subdivision_endpoint_gains_strict')
    ck(gl==Q(a['complete_lower_gain_exact']) and gu==Q(a['complete_upper_gain_exact']),'direct_exact_split_gains')
    ck(Q(a['prior_radius_exact'])-Q(a['intersection_radius_exact'])==(gl+gu)/2,'exact_split_radius_saving')
    ck(Q(a['intersection_center_exact'])-Q(a['prior_center_exact'])==(gl-gu)/2,'exact_split_signed_center_displacement')
    ck(sum((Q(v['sum_exact']) for v in children),Q(0))==Q(old['sum_exact']) and sum((Q(v['first_moment_exact']) for v in children),Q(0))==Q(old['first_moment_exact']),'both_original_child_moment_identities')
    for row in a['coarse_extremizer_mismatches']:
        ck((Q(row['coarse_left_sum']),Q(row['coarse_left_first']))!=(Q(row['actual_left_sum']),Q(row['actual_left_first'])),'both_coarse_extrema_excluded_by_actual_child_moments')
    for row in a['coarse_extremizer_mismatches']:
        ck(0<Q(row['quantitative_gain_lower'])<=Q(row['actual_gain']), 'quantitative_gain_certificate_below_actual')
        ck(0<Q(row['quantitative_first_gain_lower'])<=Q(row['actual_gain']), 'quantitative_first_moment_certificate_below_actual')
    for row in a['coarse_extremizer_mismatches']:
        ck(row['parent_crosses_cut'] and max(Q(row['quantitative_gain_lower']),Q(row['quantitative_first_gain_lower']))<=Q(row['joint_gain_lower'])<=Q(row['actual_gain']), 'joint_certificate_dominates_both_separate_and_below_actual')
    result={'scope':__doc__,'source_sha256':sha(Path(__file__)),
            'compared_sha256':{p:sha(HERE/p) for p in ('subdivide_7k2.py','subdivide_7k2.json','review/subdivision_review.py','review/subdivision_review.json','review/gain_review.py','review/gain_review.json')},
            'checks':dict(C),'total_checks':sum(C.values()),'exact_observations_matched':72,'exact_blocks_matched':17,
            'maximum_physical_aggregation_excess':out(max(diffs)),
            'new_cutoffs':1,'new_log_grid_nodes':0,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'verified_milestone_delta':0}
    (HERE/'comparison.json').write_text(json.dumps(result,indent=2)+'\n')
    print('COMPARISON_CHECKS',result['total_checks'],'MAX_PHYSICAL_AGGREGATION_EXCESS',result['maximum_physical_aggregation_excess'])

if __name__=='__main__':main()
