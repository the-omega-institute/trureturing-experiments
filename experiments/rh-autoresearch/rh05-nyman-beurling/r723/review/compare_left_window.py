"""Compare sealed independent full-window inequalities and exact chart radius."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import hashlib
import json
import sys
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
C=Counter()
def ck(p,name):
    assert p,name
    C[name]+=1
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    ctx.prec=30000
    prod=json.loads((HERE.parent/'left_window.json').read_text())
    rev=json.loads((HERE/'left_window_review.json').read_text())
    root=HERE.parent.parent
    for obj in [prod,rev]:
        for p,d in obj['dependency_sha256'].items():
            ck(sha(root/p)==d,'pinned_historical_inputs_unchanged')
    ck(rev['independence']['R723_producer_inputs_read']==[] and
       not rev['independence']['R723_producer_code_executed'],'review_sealed_before_producer_read')
    exact=rev['exact_H']
    q=Q(int(exact['numerator']),int(exact['denominator']))
    ck(hashlib.sha256(str(q).encode()).hexdigest()==prod['exact_Hdelta_sha256'],
       'exact_full_physical_denominator_radius_equal')
    pairs={
      'Y':'Y','m':'m','modulus_ratio_at_Hdelta':'threshold',
      'slope_minus_ratio':'slope_margin','whole_window_diameter':'whole_W_diameter',
      'left_window_distance':'entire_left_reach','small_displacement_budget':'symmetric_budget',
      'uniform_upper_bound':'whole_left_uniform_upper',
      'smaller_collar_left_physical_reach':'Hsmall','center_window_coordinate':'parent_normalized_coordinate',
      'edge_window_coordinate':'right_collar_normalized_coordinate'}
    for p,r in pairs.items():
        a,b=arb(prod[p]),arb(rev['directed_bounds'][r]['arb_enclosure'])
        ck(a.overlaps(b),'directed_supporting_bounds_overlap')
        ck(abs((a-b)/a)<arb('1e-68'),'independent_relative_agreement')
    ck(arb(prod['uniform_upper_bound'])<arb(prod['displayed_outward_upper_bound'])<0,
       'producer_outward_negative_endpoint')
    ck(arb(rev['directed_bounds']['whole_left_uniform_upper']['upper_decimal'])
       <arb(prod['displayed_outward_upper_bound']), 'reviewer_outward_negative_endpoint')
    ck(arb(prod['modulus_ratio_at_Hdelta'])<6750 and arb(prod['m'])>arb('4e2631'),
       'strict_uniform_large_displacement_criterion')
    ck(not prod['gap_barrier_needed_for_side_selection'] and
       not rev['gap_barrier_used_for_side_selection'], 'side_selection_uses_no_gap_barrier')
    ck(not prod['original_pair_excluded'] and not rev['original_pair_excluded'] and
       not prod['Lean_acceptance_claimed'] and not rev['Lean_acceptance_claimed'],
       'no_original_pair_or_Lean_overclaim')
    ck(len(prod['twenty_component_names'])==20 and
       set(prod['twenty_component_names'])==set(rev['retained_all_twenty_occurrences']),
       'all_twenty_occurrence_names_match')
    out={'scope':'comparison of independently sealed conditional directed inputs',
      'producer_result_sha256':sha(HERE.parent/'left_window.json'),
      'review_result_sha256':sha(HERE/'left_window_review.json'),
      'original_pair_excluded':False,'Lean_acceptance_claimed':False,
      'checks':dict(C),'total_checks':sum(C.values()),'exit_code':0}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':
    main()
