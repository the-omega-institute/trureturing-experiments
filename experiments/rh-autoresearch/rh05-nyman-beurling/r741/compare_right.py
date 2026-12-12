"""Compare sealed independent strict-tail and complete endpoint evidence."""
from collections import Counter
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
ctx.prec=60000
HERE=Path(__file__).resolve().parent
C=Counter()
def ck(p,k):
    assert p,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
a=json.loads((HERE/'right_discrete.json').read_text())
b=json.loads((HERE/'review/right_discrete_review.json').read_text())
for p,h in [('review/right_discrete_review.py','5b2cb6ef854d2cf0e09c86bc90d58fa046158faba206d278df677d963ee6c9e1'),
            ('review/right_discrete_review.json','8b47e93e4ee5960bd12c4f7a1a729a983ec8d143e13d6bc499cfd1e95de185ce')]:
    ck(sha(HERE/p)==h,'independent_seal_before_producer_access')
for data in [a,b]:
    for p,h in data['dependency_sha256'].items():ck(sha(HERE.parent/p)==h,'all_current_direct_input_hashes')
for key,keyb in [('T','T'),('q','q'),('selected_complete_discrete_remainder','new_odd_right_cap')]:
    ck(arb(a[key]).overlaps(arb(b[keyb])),'independent_scalar_overlap')
alo,ahi=map(arb,a['complete_parent_level_bounds'])
blo,bhi=map(arb,b['complete_parent_level_bounds'])
ck(alo<blo<bhi<ahi,'direct_physical_endpoints_inside_outward_ball')
ck(blo-alo<arb('1e-302') and ahi-bhi<arb('1e-302'),'bounded_enclosing_radius_difference')
by={row['v']:row for row in b['anchor_rows']}
for row in a['anchor_rows']:
    other=by[row['v']]
    for ka,kb in [('displacement','distance'),('window_coordinate','window_coordinate'),
                  ('fixed_odd_right_only_certificate_floor','odd_right_only_floor')]:
        ck(arb(row[ka]).overlaps(arb(other[kb])),'independent_exact_distance_window_or_floor')
    lo,hi=arb(row['level_lower']),arb(row['level_upper'])
    lor,hir=arb(other['lower']),arb(other['upper'])
    ck(lo<lor<hir<hi and lor-lo<arb('1e-302') and hi-hir<arb('1e-302'),
       'independent_direct_anchor_nested')
    ck(row['denominator_digits']==other['denominator_digits'],'full_reduced_denominator_sizes')
    if row['v'] in ['11/21','12/23','13/25']:
        ck(arb(row['uniform_left_upper'])<0 and arb(other['uniform_left_upper'])<0,
           'complete_uniform_negative_original_window_region')
    if row['v']=='1/2':
        ck(arb(row['uniform_right_lower'])>arb('8.7153e-298') and
           lor-arb('1e-300')>arb('8.7153e-298'),'complete_uniform_positive_original_window_region')
        ck(arb(row['fixed_odd_right_only_certificate_floor'])>arb('1.7478e-296'),
           'negative_sign_certificate_floor_at_half')
ck(a['new_node_count']==b['new_node_count']==0,'no_node_reacquisition')
ck(a['literal_N']==b['literal_N']=='ceil(1/(2Delta))','literal_gap_cutoff')
ck(not a['Lean_acceptance_claimed'] and not b['Lean_acceptance_claimed'], 'no_Lean_acceptance')
ck(not a['original_pair_excluded'] and not b['original_pair_excluded'],'no_original_pair_exclusion')
out={'scope':'sealed independent complete strict-right supplier comparison',
     'program_sha256':sha(Path(__file__)),
     'input_sha256':{p:sha(HERE/p) for p in ['right_discrete.py','right_discrete.json',
       'review/right_discrete_review.py','review/right_discrete_review.json']},
     'checks':dict(C),'total_checks':sum(C.values()),'Lean_acceptance_claimed':False,
     'original_pair_excluded':False}
(HERE/'compare_right.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
print('NUMERIC',json.dumps({r['v']:{k:arb(r[k]).str(24) for k in
   ['level_lower','uniform_left_upper','uniform_right_lower','fixed_odd_right_only_certificate_floor']}
   for r in a['anchor_rows']}))
