"""Compare sealed independent cubic-tail and endpoint-floor calculations."""
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3,12)
ctx.prec=60000
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
checks=0
def ck(v):
    global checks
    assert v
    checks+=1
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
for name,digest in {
    'cutoff_review.py':'46fc99f21a7fe01e8a0e8fb315c66a317f071a63dc62b83e192794fef0440eac',
    'cutoff_review.json':'cfa50ecc7f7e4f8763721aa13ba3d442956d147660a240312d1d0ef4ff7e8b20',
    'endpoint_floor.py':'f04f90ec7051d226eb1b695537f95ecca86e908fc04d92b73ed763b4288b7eed',
    'endpoint_floor.json':'98ee03cb509645c14dd3feb72ee6ed9715f6627dc4174644a7265be034f08b8d'
}.items(): ck(sha(HERE/name)==digest)
p=json.loads((ROOT/'cubic_tail.json').read_text())
i=json.loads((HERE/'cutoff_review.json').read_text())
f=json.loads((HERE/'endpoint_floor.json').read_text())
ck(p['program_sha256']==sha(ROOT/'cubic_tail.py'))
for key in ['Dhalf','mu','C2_K','C3_K','all_twenty_original_components','retained_twelve_signed_occurrences',
            'six_untouched_components','LEFT224_head_retained','LEFT224_remainder_retained',
            'RIGHT96_head_retained','RIGHT96_remainder_retained','complete_composite_radius_retained',
            'literal_N','retained_gap_barrier']:
    ck(p[key]==i[key])
for x,y in [(p['selected_complete_cubic_remainder'],i['complete_cubic_cap']),
            (p['point_width_ratio'],i['point_width_ratio'])]:
    ck(arb(x).overlaps(arb(y)))
for x,y in zip(p['complete_parent_level_bounds'],i['complete_parent_level_bounds'],strict=True):
    ck(abs(arb(x)-arb(y))<arb('1e-470'))
for x,y in zip(p['complete_odd_tail_bounds'],i['complete_odd_left_bounds'],strict=True):
    ck(abs(arb(x)-arb(y))<arb('1e-470'))
for x,y in zip(p['anchor_rows'],i['anchor_rows'],strict=True):
    ck(x['v']==y['v'])
    ck(x['denominator_digits']==y['denominator_digits'])
    for key in ['physical_displacement','window_coordinate','level_lower','level_upper','uniform_left_upper']:
        if key=='window_coordinate': ck(arb(x[key]).overlaps(arb(y[key])))
        else: ck(abs(arb(x[key])-arb(y[key]))<arb('1e-470'))
by={r['v']:r for r in p['anchor_rows']}
for row in f['anchor_rows']:
    ck(abs(arb(row['best_possible_remaining_odd_left_certificate_lower'])-
           arb(by[row['v']]['fixed_supplier_odd_left_only_floor']))<arb('1e-470'))
ck(arb(by['7/13']['uniform_left_upper'])<arb('-3.6277e-297'))
ck(arb(by['8/15']['fixed_supplier_odd_left_only_floor'])>arb('3.47e-298'))
ck(p['new_node_count']==i['new_nodes_acquired']==0)
for obj in [p,i,f]:
    for flag in ['physical_source_realization_verified','Lean_acceptance_claimed','original_pair_excluded']:
        ck(obj[flag] is False)
print(json.dumps({'checks':checks,'producer_checks':p['total_checks'],'independent_checks':i['total_checks'],
                  'endpoint_checks':f['checks'],'total_supporting_checks':checks+p['total_checks']+i['total_checks']+f['checks'],
                  'source_and_result_seals_verified':True}))
