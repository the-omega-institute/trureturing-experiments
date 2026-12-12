"""Validate inherited LEFT384 and RIGHT96 node banks without new acquisition."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import hashlib
import json
import sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
ctx.prec=4096
C=Counter()
def ck(p,k):
    assert p,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((ROOT/p).read_text())
def grid_check(doc, expected):
    ck([v['j'] for v in doc['nodes']]==expected,'retained_exact_indices')
    for v in doc['nodes']:
        ck(Fraction(v['coordinate'])==Fraction(v['j'],360) and Fraction(v['weight'])==Fraction(1,360),'retained_literal_coordinate_weight')
    return sum((arb(v['value']) for v in doc['nodes']),arb(0))
p64,p224,p384=(rd(p) for p in ['r736/signed_composite_left.json','r737/signed_composite_left.json','r743/left384.json'])
l64=grid_check(p64,list(range(-123237,-123301,-1)))
l160=grid_check(p224,list(range(-123301,-123461,-1)))
new160=grid_check(p384,list(range(-123461,-123621,-1)))
ck(arb(p64['signed_head']).overlaps(l64),'LEFT64_head_sum')
ck(arb(p224['signed_head']).overlaps(l64+l160),'LEFT224_head_sum')
ck(arb(p384['signed_head']).overlaps(l64+l160+new160),'LEFT384_head_sum')
r32,r96=(rd(p) for p in ['r734/signed_composite_right.json','r735/signed_composite_right.json'])
rhead32=grid_check(r32,list(range(-120805,-120773)))
rhead64=grid_check(r96,list(range(-120773,-120709)))
ck(arb(r96['signed_head']).overlaps(rhead32+rhead64),'RIGHT96_head_sum')
ck(p384['RIGHT96_head_retained']==r96['signed_head'] and p384['RIGHT96_remainder_retained']==r96['selected_complete_remainder'],'RIGHT96_literal_retained')
paths=['r736/signed_composite_left.json','r737/signed_composite_left.json','r743/left384.json','r734/signed_composite_right.json','r735/signed_composite_right.json']
out={'scope':'inherited exact LEFT384 and RIGHT96 bank sums','program_sha256':sha(Path(__file__)),
 'dependency_sha256':{p:sha(ROOT/p) for p in paths},'checks':dict(C),'total_checks':sum(C.values()),
 'no_new_nodes_acquired':True,'universal_prefix_validity_verified':False,'Lean_acceptance_claimed':False}
(HERE/'retained_bank.json').write_text(json.dumps(out,indent=2)+'\n')
print('CHECKS',out['total_checks'])
print('SOURCE_SHA256',sha(Path(__file__)))
print('RESULT_SHA256',sha(HERE/'retained_bank.json'))
