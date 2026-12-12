"""Compare sealed independent direct endpoints with producer enclosures."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
C=Counter()
def ck(p,k):
    assert p,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((HERE/p).read_text())
def main():
    ctx.prec=60000
    main,review=read('signed_odd_tail.json'),read('review/odd_left_review.json')
    ck(sha(HERE/'review/odd_left_review.py')=='574096e19450b5042969e84303bfb5356b7363c149ef80eb12731c40cb9f42de','sealed_independent_source')
    ck(sha(HERE/'review/odd_left_review.json')=='9ba49ebd630083e633f9d34105bdb027df7de4c64b04da3ad64eb0311b083996','sealed_independent_result')
    for file,result in [('signed_odd_tail.py',main),('review/odd_left_review.py',review)]:
        ck(sha(HERE/file)==result['program_sha256'],'actual_current_program')
        for p,h in result['dependency_sha256'].items():ck(sha(HERE.parent/p)==h,'actual_dependency')
    for field in ['M0_exact','D4_exact','all_twenty_original_components','retained_twelve_signed_occurrences','retained_two_whole_components']:
        ck(main[field]==review[field],'exact_same_source_inputs')
    for x,y in [('last_acquired_j','J'),('first_strict_remaining_j','first_omitted'),('index_step','index_step'),('weight','physical_weight'),('spacing','log_spacing'),('new_node_count','new_nodes')]:
        ck(main[x]==review[y],'actual_grid_identity')
    for x,y in [('signed_complete_tail_center','center'),('complete_fourth_order_error','error'),('old_complete_odd_left_radius','old_radius'),('second_left_center_retained','second_left_center_retained'),('second_left_radius_retained','second_left_error_retained')]:
        ck(arb(main[x]).overlaps(arb(review[y])),'independent_tail_agreement')
    differences=[]
    for i,(a,b) in enumerate(zip(main['complete_parent_level_bounds'],review['complete_parent_level_bounds'],strict=True)):
        x,y=arb(a),arb(b)
        ck(x<y if i==0 else y<x,'independent_direct_parent_inside_ball')
        ck(abs(x-y)<arb('3e-305'),'parent_endpoint_precision_loss_bound')
        differences.append(abs(x-y))
    r={v['v']:v for v in review['anchor_rows']}
    for a in main['anchor_rows']:
        if a['v'] not in r:continue
        b=r[a['v']]
        ck(a['physical_denominator']==b['physical_denominator'] and a['Hphys_denominator']==b['Hphys_argument_denominator'],'full_physical_denominators')
        ck(arb(a['window_coordinate']).overlaps(arb(b['window_coordinate'])),'same_W_coordinate')
        ck(arb(a['uniform_right_lower'])<arb(b['uniform_right_lower']) and arb(b['uniform_left_upper'])<arb(a['uniform_left_upper']),'independent_direct_sign_bounds_inside_ball')
        ck(arb(a['odd_left_only_best_upper']).overlaps(arb(b['fixed_odd_left_only_best_upper'])),'fixed_complement_stopping_floor_agreement')
    for d in [main,review]:
        rows={v['v']:v for v in d['anchor_rows']}
        ck(arb(rows['101/200']['uniform_right_lower'])>0 and arb(rows['19/37']['uniform_left_upper'])<0,'requested_conditional_interval')
        ck(arb(rows['20/39']['uniform_left_upper'])>0,'next_anchor_not_certified')
        ck(not d['universal_prefix_validity_verified'] and not d['physical_source_realization_verified'] and not d['Lean_acceptance_claimed'] and not d['original_pair_excluded'],'unverified_boundaries_retained')
    ck(arb(r['20/39']['fixed_odd_left_only_best_upper'])>0,'residual_only_stopping_at_next_anchor')
    ck(Fraction(19,37)-Fraction(101,200)==Fraction(63,7400),'exact_conditional_chart_gap')
    out={'scope':'sealed independent implementation comparison, conditional diagnostics only','program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(HERE/p) for p in ['signed_odd_tail.py','signed_odd_tail.json','review/odd_left_review.py','review/odd_left_review.json']},'checks':dict(C),'total_checks':sum(C.values()),'maximum_parent_endpoint_difference':max(differences).str(180,more=True),'common_anchor_count':len(set(r)&{v['v'] for v in main['anchor_rows']}),'new_nodes':0,'all_twenty_occurrences':True,'conditional_interval':['101/200','19/37'],'conditional_gap_upper':'63/7400','Lean_acceptance_claimed':False,'original_pair_excluded':False}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print('CHECKS',out['total_checks'],'MAX_ENDPOINT_DIFFERENCE',out['maximum_parent_endpoint_difference'])
if __name__=='__main__':main()
