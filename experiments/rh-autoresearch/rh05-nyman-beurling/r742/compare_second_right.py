"""Compare sealed independent complete-tail and physical endpoint evidence."""
from collections import Counter
from pathlib import Path
from fractions import Fraction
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
a=json.loads((HERE/'second_right_discrete.json').read_text())
b=json.loads((HERE/'review/second_right_review.json').read_text())
s=json.loads((HERE/'review/second_right_supplement.json').read_text())
seals={
'review/second_right_review.py':'02157d4005c4d4baf7c1f42f0bf7a1ec792b1db457e0eb81494a94f63fb5ffb5',
'review/second_right_review.json':'45949da7c813c3cca82490d06760634229f73734e49d939674075736165da186',
'review/second_right_supplement.py':'fb0e13ec5337d0389036b024088a93c4b34db85d20d352de0bdb63beb6b2ea33',
'review/second_right_supplement.json':'d144639724247e09d09bb8d7c67a1eaafccbbc3ef97f3a5c1d6b3b280a976095'}
for p,h in seals.items():ck(sha(HERE/p)==h,'sealed_independent_source_and_result')
for doc,source in [(a,'second_right_discrete.py'),(b,'review/second_right_review.py'),(s,'review/second_right_supplement.py')]:
    ck(sha(HERE/source)==doc['program_sha256'],'current_program_hash')
    for p,h in doc.get('dependency_sha256',{}).items():ck(sha(HERE.parent/p)==h,'all_current_direct_input_hashes')
for k in ['T','q','selected_complete_discrete_remainder','first_omitted_cap_diagnostic_only']:
    ck(arb(a[k]).overlaps(arb(b[k])),'independent_scalar_overlap')
alo,ahi=map(arb,a['complete_parent_level_bounds'])
blo,bhi=map(arb,b['complete_parent_level_bounds'])
ck(alo<blo<bhi<ahi,'independent_direct_endpoints_inside_adopted_outward_ball')
ck(blo-alo<arb('1e-302') and ahi-bhi<arb('1e-302'),'bounded_endpoint_rounding_difference')
by={row['v']:row for row in b['anchor_rows']}
extra={row['v']:row for row in s['anchor_rows']}
for row in a['anchor_rows']:
    v=row['v']
    if v in by:
        other=by[v]
        for ka,kb in [('displacement','distance'),('window_coordinate','window_coordinate'),
            ('fixed_second_odd_right_only_certificate_floor','fixed_second_right_only_certificate_floor')]:
            ck(arb(row[ka]).overlaps(arb(other[kb])),'independent_exact_distance_window_or_floor')
        lo,hi=arb(row['level_lower']),arb(row['level_upper'])
        lor,hir=arb(other['lower']),arb(other['upper'])
        ck(lo<lor<hir<hi and lor-lo<arb('1e-302') and hi-hir<arb('1e-302'),'independent_direct_anchor_nested')
        ck(row['denominator_digits']==other['denominator_digits'],'full_denominators_equal')
    if v in extra:
        o=extra[v]
        ck(arb(row['uniform_right_lower'])<arb(o['uniform_right_lower']) and
           arb(o['uniform_right_lower'])-arb(row['uniform_right_lower'])<arb('1e-302'),
           'supplement_lower_nested')
        ck(arb(row['uniform_left_upper'])>arb(o['uniform_left_upper']) and
           arb(row['uniform_left_upper'])-arb(o['uniform_left_upper'])<arb('1e-302'),
           'supplement_upper_nested')
        ck(row['denominator_digits']==o['denominator_digits'],'supplement_full_denominators')
    if v=='251/500':ck(arb(row['uniform_right_lower'])>arb('4.4384e-298'),'strong_positive_region')
    if v=='16/31':ck(arb(row['uniform_left_upper'])<arb('-5.16e-301'),'strong_negative_region')
    if v=='17/33':ck(arb(row['fixed_second_odd_right_only_certificate_floor'])>arb('6.4308e-298'),'second_right_only_stopping_floor')
ck(Fraction(16,31)-Fraction(251,500)==Fraction(219,15500),'exact_root_band_width')
ck(a['new_node_count']==b['new_node_count']==0,'no_acquired_or_readded_nodes')
ck(a['literal_N']==b['literal_N']=='ceil(1/(2Delta))','original_gap_cutoff')
for d in [a,b,s]:
    ck(not d['Lean_acceptance_claimed'] and not d['original_pair_excluded'],'no_Lean_or_pair_exclusion_claim')
    ck(not d['universal_prefix_validity_verified'] and not d['physical_source_realization_verified'],'original_evidence_boundary_retained')
paths=['second_right_discrete.py','second_right_discrete.json',*seals]
out={'scope':'sealed independent strict second-right bound and stronger original-root band',
     'program_sha256':sha(Path(__file__)),'input_sha256':{p:sha(HERE/p) for p in paths},
     'conditional_original_coordinate_band':['251/500','16/31'],'width':'219/15500',
     'uniform_positive_region_lower':'4.4384e-298','uniform_negative_region_upper':'-5.16e-301',
     'second_right_only_floor_at_17_over_33_lower':'6.4308e-298',
     'checks':dict(C),'total_checks':sum(C.values()),'Lean_acceptance_claimed':False,
     'original_pair_excluded':False}
(HERE/'compare_second_right.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
