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
    a,b=rd('two_moment_acquisition.json'),rd('review/fourth_moment_review.json')
    ck(sha(HERE/'review/fourth_moment_review.py')=='b1290e02d5032658bc6a82524cd17bb29830669ca58fa92f0b72fdf6a0e89691', 'independent_source_sealed')
    ck(sha(HERE/'review/fourth_moment_review.json')=='789a016762052b834d026c859002d1aec1fac012ed30ccd4604d05ccc740e80c', 'independent_result_sealed')
    for obj in (a,b):
        ck(obj['program_sha256']==sha(HERE/('two_moment_acquisition.py' if obj is a else 'review/fourth_moment_review.py')), 'program_matches_result')
        for p,h in obj['dependency_sha256'].items():ck(sha(ROOT/p)==h,'dependency_hash_bound')
    ck(not any(p.startswith('r766/') for p in b['dependency_sha256']), 'independent_no_current_producer_dependency')
    ck(a['cutoffs']==b['cutoffs'] and a['new_cutoffs']==b['new_cutoffs']==a['new_log_grid_nodes']==b['new_log_grid_nodes']==0, 'same_fourteen_cutoffs_no_node_acquisition')
    for lab,n in zip(a['labels'],a['cutoffs'],strict=True):
        for k in ('X','Z','V','W'):
            ck(Q(a['moments_exact'][k+'_'+lab])==Q(b['original_moments'][n][k]),'all_fifty_six_original_observations_exact')
    for x,y in zip(a['blocks'],b['blocks'],strict=True):
        for key,other in [('a','a'),('b','b'),('sum_exact','S'),('first_moment_exact','T'),('t','t'),('z','z'),('lower','lo'),('upper','hi')]:
            ck(Q(x[key])==Q(y[other]),'all_thirteen_block_observations_and_extrema_exact')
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
    for x in b['anchor_rows']:
        y=next(v for v in a['anchor_rows'] if v['v']==x['v'])
        ck(x['physical_denominator']==y['physical_denominator'] and x['Hphys_denominator']==y['Hphys_denominator'], 'original_full_physical_and_H_denominators')
        ck(arb(y['lower'])<arb(x['lower']) and arb(x['upper'])<arb(y['upper']), 'producer_outward_contains_independent_anchor')
    ck(a['requested_band_certified'] and b['target_certified'], 'both_requested_anchor_signs')
    ck(a['both_original_equations_retained'] and a['both_actual_roots_same_W_required'] and a['both_anchored_errors_retained'], 'original_obligations_retained')
    for k in ('Lean_acceptance_claimed','original_pair_excluded','shift61_used'):
        ck(a[k] is b[k] is False, 'no_unverified_acceptance_or_exclusion')
    ck(a['verified_milestone_delta']==b['verified_milestone_delta']==0, 'no_milestone_claim')
    # Exact zero-S,zero-T model: affine moment matching removes the first
    # variation. These virtual fibers explain the gain, not orbit observations.
    import importlib.util
    sp=importlib.util.spec_from_file_location('old_two_moment',ROOT/'r765/two_moment_envelope.py')
    lp=importlib.util.module_from_spec(sp);sp.loader.exec_module(lp)
    for base in range(1,17):
        for r in (4,8,12,20):
            lo,hi=lp.envelope(base,base+r,Q(3,2),Q(0),Q(0))
            formula=Q(3,2)*(Q(1,(base+1)**2)-2*Q(1,(base+r//4+1)**2)+2*Q(1,(base+3*r//4+1)**2)-Q(1,(base+r+1)**2))
            ck(lo==-formula and hi==formula>0, 'zero_two_moment_exact_cubic_variation_model')
            q=base+1
            ck(Q(3,4)*Q(3,2)*r**3/(q+r)**5<=formula<=Q(3,4)*Q(3,2)*r**3/q**5,
               'zero_two_moment_uniform_third_divided_difference_bounds')
    result={'scope':__doc__,'source_sha256':sha(Path(__file__)),
            'compared_sha256':{p:sha(HERE/p) for p in ('degree_four_moments.py','two_moment_acquisition.py','two_moment_acquisition.json','review/fourth_moment_review.py','review/fourth_moment_review.json')},
            'checks':dict(C),'total_checks':sum(C.values()),'exact_observations_matched':56,'exact_blocks_matched':13,
            'maximum_physical_aggregation_excess':out(max(diffs)),
            'new_cutoffs':0,'new_log_grid_nodes':0,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'verified_milestone_delta':0}
    (HERE/'comparison.json').write_text(json.dumps(result,indent=2)+'\n')
    print('COMPARISON_CHECKS',result['total_checks'],'MAX_PHYSICAL_AGGREGATION_EXCESS',result['maximum_physical_aggregation_excess'])

if __name__=='__main__':main()
