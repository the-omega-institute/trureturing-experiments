"""Compare sealed independent complete LEFT384 calculation and producer."""
from pathlib import Path
from fractions import Fraction as Q
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
ctx.prec=60000
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
N=0
def ck(p):
    global N
    assert p;N+=1
def sh(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads(p.read_text())
p=rd(HERE/'left384.json');r=rd(HERE/'review/left384_review.json')
seals={'review/left384_review.py':'ef1cdf03e997fcd2ec5c4d654552f0bf5da00de3f50efca9bce93162b6cda3f6',
       'review/left384_review.json':'9524ca3189c5a8368f6329ac2783e11b598b7ca1b3d45ac66765ff96a1eeb642',
       'review/anchor_supplement.py':'0b6d7790e0140bd216e4e88dc9386e188132dab84f21e540b53ede085c7bf2e2',
       'review/anchor_supplement.json':'a39439ce2938e9ca1a80b284fe21e7fc9fc7c1301812a29da48af6efbbc6a523',
       'review/inherited_bank_checks.py':'179289ece22e7b2d005b31d495f6829213856cdea077b2b87462c2c808e7b7f7',
       'review/inherited_bank_checks.json':'914188a3c377a9b93b27da0a8e140610ed12e99e9d08a89caeab5b20ff45be8d'}
for path,h in seals.items():ck(sh(HERE/path)==h)
for doc,file in [(p,'left384.py'),(r,'review/left384_review.py')]:
    ck(doc['program_sha256']==sh(HERE/file))
    for path,h in doc['dependency_sha256'].items():ck(sh(ROOT/path)==h)
ck(p['last_head_j']==r['last_head_j']==-123620 and p['first_strict_remaining_j']==r['first_strict_remaining_j']==-123621)
ck(p['cumulative_head_terms']==r['cumulative_head_terms']==384 and len(p['nodes'])==len(r['nodes'])==160)
maxerr=arb(0)
for a,b in zip(p['nodes'],r['nodes'],strict=True):
    ck(a['j']==b['j'] and a['coordinate']==b['coordinate']==str(Q(a['j'],360)) and a['weight']==b['weight']=='1/360')
    av,bv=arb(a['value']),arb(b['value']);ck(av.overlaps(bv))
    er=abs(av-bv);ck(er<arb('1e-850'))
    maxerr=max(maxerr,er.upper())
for key in ['fresh_signed_head','signed_head','selected_complete_remainder','new_composite_radius']:
    ck(arb(p[key]).overlaps(arb(r[key])))
ck(arb(p['global_finite_cubic_cap']).overlaps(arb(r['global_interval_cubic_remainder'])))
for key in ['all_twenty_original_components','retained_twelve_signed_occurrences','three_untouched_components']:
    ck(p[key]==r[key])
pl,pu=map(arb,p['complete_parent_level_bounds']);rl,ru=map(arb,r['complete_parent_level_bounds'])
ck(pl<rl<ru<pu);ck(abs(pl-rl)<arb('1e-302') and abs(pu-ru)<arb('1e-302'))
for row in p['anchor_rows']:
    v=row['v']
    if v not in {a['v'] for a in r['anchor_rows']}:continue
    b=next(a for a in r['anchor_rows'] if a['v']==v)
    ck(row['denominator_digits']==b['denominator_digits'])
    for key in ['uniform_right_lower','uniform_left_upper']:
        ck(abs(arb(row[key])-arb(b[key]))<arb('1e-302'))
    ck(abs(arb(row['fixed_LEFT_remainder_only_floor'])-arb(b['fixed_LEFT_only_floor']))<arb('1e-470'))
    if Q(v)==Q(17,33):ck(arb(row['uniform_left_upper'])>0 and arb(row['uniform_right_lower'])<0 and
                              not b['uniform_negative_certified'])
    if Q(v)==Q(503,1000):ck(arb(row['uniform_right_lower'])>0 and b['uniform_positive_certified'])
    if Q(v)==Q(19,37):ck(arb(row['fixed_LEFT_remainder_only_floor'])>0 and arb(b['fixed_LEFT_only_floor'])>0)
ck(not p['Lean_acceptance_claimed'] and not r['Lean_acceptance_claimed'] and
   not p['original_pair_excluded'] and not r['original_pair_excluded'])
ps=rd(HERE/'anchor_supplement.json');rs=rd(HERE/'review/anchor_supplement.json')
ck(ps['program_sha256']==sh(HERE/'anchor_supplement.py'))
for b in rs['anchor_rows']:
    a=next(z for z in ps['anchor_rows'] if z['v']==b['v'])
    ck(a['denominator_digits']==b['denominator_digits'])
    ck(a['positive_certified']==b['positive_certified'] and a['negative_certified']==b['negative_certified'])
    for key in ['uniform_right_lower','uniform_left_upper']:
        ck(abs(arb(a[key])-arb(b[key]))<arb('1e-302'))
ck(next(a for a in ps['anchor_rows'] if a['v']=='67/130')['negative_certified'])
ck(next(a for a in ps['anchor_rows'] if a['v']=='503/1000')['positive_certified'])
out={'program_sha256':sh(Path(__file__)),'producer_result_sha256':sh(HERE/'left384.json'),
     'independent_seals':seals,'new_node_comparisons':160,'max_node_difference':maxerr.str(100,more=True),
     'independent_endpoints_inside_producer':True,'requested_17_33_negative_certificate_failed':True,
     'checks':N,'physical_source_realization_verified':False,'Lean_acceptance_claimed':False}
(HERE/'compare_left384.json').write_text(json.dumps(out,indent=2)+'\n')
print('checks',N,'max_node_difference',maxerr.str(30))
