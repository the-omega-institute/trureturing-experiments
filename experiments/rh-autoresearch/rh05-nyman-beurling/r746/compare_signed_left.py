"""Compare sealed independent floor-moment and complete physical evidence."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;C=Counter()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(p,k):
    assert p,k
    C[k]+=1
def rd(p):return json.loads((HERE/p).read_text())
def st(v):return v.str(100,more=True)
def main():
    ctx.prec=60000
    seals={'review/signed_left_review.py':'6c00eefe68f6b8882eec008c478f7170559306fe2071b575467f267ffbe9b0fb',
      'review/signed_left_review.json':'98d40a3322f4abbc18b7a5dea254c23b2485c510cc1bbf493955a6c68b730f4b',
      'review/physical_left_review.py':'f3ed64301be296ea8039814a1059f8758c78c935a0b35089d14dda44312bf253',
      'review/physical_left_review.json':'6c879523b6e47886377d6a8c0c8c13a61cb59e89105224333ee07265ae95c0a6'}
    for p,h in seals.items():ck(sha(HERE/p)==h,'independent_source_and_result_seals')
    a,b,c=map(rd,['signed_left.json','review/signed_left_review.json','review/physical_left_review.json'])
    for doc,program in [(a,'signed_left.py'),(b,'review/signed_left_review.py'),(c,'review/physical_left_review.py')]:
        ck(sha(HERE/program)==doc['program_sha256'],'current_source_result_binding')
        for p,h in doc['dependency_sha256'].items():ck(sha(ROOT/p)==h,'current_direct_dependency')
    ck(Q(a['M0_exact'])==Q(b['M0_exact']),'exact_uncentered_M0_agreement')
    ck(Q(a['D4_exact'])==Q(b['D4']),'exact_D4_agreement')
    ck(a['new_node_count']==b['new_nodes']==c['new_nodes']==0,'no_new_nodes')
    ck(a['last_acquired_j']==b['J']==-122985 and a['first_strict_remaining_j']==b['first_omitted']==-122987
       and a['index_step']==b['index_step']==-2 and a['weight']==b['weight']=='1/360'
       and a['spacing']==b['log_spacing']=='1/180','same_complete_strict_coset')
    for k,l in [('signed_complete_tail_center','center'),('complete_fourth_order_error','error')]:
        ck(arb(a[k]).overlaps(arb(b[l])),'signed_complete_tail_numerical_agreement')
    ck(arb(a['complete_signed_source_interval'][0])<0<arb(a['complete_signed_source_interval'][1]),'tail_sign_not_certified')
    for k in ['all_twenty_original_components','retained_twelve_signed_occurrences','retained_two_whole_components',
              'LEFT448_head_retained','RIGHT96_head_retained','literal_N']:
        ck(a[k]==c[k],'complete_original_consumer_agreement')
    ck(a['retained_three_other_remainders']==c['retained_three_other_coset_remainders'],'three_other_cosets_unchanged')
    ck(a['native_RIGHT2356_head_retained']==c['native2356_head_retained'],'native2356_retained')
    ap,cp=[arb(x) for x in a['complete_parent_level_bounds']],[arb(x) for x in c['complete_parent_level_bounds']]
    ck(ap[0]<cp[0]<cp[1]<ap[1],'direct_parent_endpoints_inside_Arb_ball_enclosure')
    for u,v in zip(ap,cp,strict=True):ck(abs(u-v)<arb('3e-305'),'parent_endpoint_discrepancy_measured')
    rows={r['v']:r for r in a['anchor_rows']}
    for r in c['anchor_rows']:
        p=rows[r['v']]
        ck(arb(p['uniform_right_lower'])<arb(r['uniform_right_lower'])
           and arb(r['uniform_left_upper'])<arb(p['uniform_left_upper']),'independent_anchor_interval_inside_main')
        for k in ['uniform_right_lower','uniform_left_upper']:
            ck(abs(arb(p[k])-arb(r[k]))<arb('3e-305'),'anchor_endpoint_discrepancy_measured')
        ck(arb(p['individual_endpoint_current_upper']).overlaps(arb(r['uniform_left_upper'])),'individual_upper_exact_agreement')
        ck(arb(p['second_left_only_best_upper']).overlaps(arb(r['fixed_second_left_only_best_upper'])),'individual_stopping_floor_agreement')
        ck(p['denominator_digits']==r['denominator_digits'],'both_full_denominator_sizes')
        ck(arb(p['physical_displacement']).overlaps(arb(r['displacement']))
           and arb(p['window_coordinate']).overlaps(arb(r['window_coordinate'])),'same_anchor_in_same_W')
    ck(arb(rows['101/200']['uniform_right_lower'])>0 and arb(rows['37/72']['uniform_left_upper'])<0,'adopted_conditional_root_band')
    ck(Q(37,72)-Q(101,200)==Q(2,225),'exact_chart_gap_bound')
    ck(arb(rows['19/37']['uniform_left_upper'])>0 and arb(rows['19/37']['second_left_only_best_upper'])>0,'requested_target_and_residual_only_failure')
    for d in [a,c]:
        ck(not d['universal_prefix_validity_verified'] and not d['physical_source_realization_verified']
           and not d['Lean_acceptance_claimed'] and not d['original_pair_excluded'],'unchanged_evidence_boundary')
    out={'scope':'sealed independent comparison of exact M0, strict infinite-tail bound and all-twenty physical reconstruction',
      'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(HERE/p) for p in ['signed_left.py','signed_left.json',*seals]},
      'root_band':['101/200','37/72'],'chart_gap_upper':'2/225','requested19_37_certified':False,
      'residual_only_best19_37_upper':rows['19/37']['second_left_only_best_upper'],
      'maximum_parent_endpoint_difference':st(max(abs(u-v) for u,v in zip(ap,cp,strict=True))),
      'Lean_acceptance_claimed':False,'universal_prefix_validity_verified':False,'physical_source_realization_verified':False,
      'checks':dict(C),'total_checks':sum(C.values()),'combined_supporting_checks':a['total_checks']+b['checks']+c['total_checks']+sum(C.values())}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print('CHECKS',out['total_checks'],'TOTAL',out['combined_supporting_checks'])
    print('FLOOR',arb(out['residual_only_best19_37_upper']).str(35))
    print('MAX_PARENT_ENDPOINT_DIFFERENCE',arb(out['maximum_parent_endpoint_difference']).str(25))
if __name__=='__main__':main()
