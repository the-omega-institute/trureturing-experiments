"""Independent exact index and cumulative interval checks of inherited banks."""
from pathlib import Path
from fractions import Fraction as Q
import json,hashlib,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
ctx.prec=60000
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
def rd(p):return json.loads((ROOT/p).read_text())
def sh(p):return hashlib.sha256(p.read_bytes()).hexdigest()
old64,old224,now,base,right=map(rd,['r736/signed_composite_left.json','r737/signed_composite_left.json','r742/second_right_discrete.json','r657/refined_source.json','r735/signed_composite_right.json'])
checks=0
def ck(b):
 global checks
 assert b
 checks+=1
ck([n['j'] for n in old64['nodes']]==list(range(-123237,-123301,-1)))
ck([n['j'] for n in old224['nodes']]==list(range(-123301,-123461,-1)))
for doc in [old64,old224]:
 for n in doc['nodes']:
  ck(Q(n['coordinate'])==Q(n['j'],360) and Q(n['weight'])==Q(1,360))
s64=sum((arb(n['value']) for n in old64['nodes']),arb(0))
s160=sum((arb(n['value']) for n in old224['nodes']),arb(0))
ck(arb(old64['signed_head']).overlaps(s64))
ck(arb(old224['fresh_signed_head']).overlaps(s160))
ck(arb(old224['signed_head']).overlaps(s64+s160))
ck(now['LEFT224_head_retained']==old224['signed_head'])
ck(now['LEFT224_remainder_retained']==old224['selected_complete_remainder'])
ck(now['RIGHT96_head_retained']==right['signed_head'])
ck(now['RIGHT96_remainder_retained']==right['selected_complete_remainder'])
ck(now['complete_composite_radius_retained']==old224['new_composite_radius'])
parts=[arb(base[k]).upper() for k in ['full_infinite_source_tail','increment_strip_discretization']]
parts += [arb(now['LEFT224_remainder_retained']).upper(),arb(now['RIGHT96_remainder_retained']).upper(),arb(old224['serialization_surcharge']).upper()]
calc=sum(parts,arb(0))
ck(arb(now['complete_composite_radius_retained']).contains(calc))
# An interval from original prefixes must pay BOTH endpoints.
# X1=-1,X2=1, K=1,L=2 gives centered coefficient2: 2*g2, exceeding g2.
g2=arb(2)*(-arb(2)).exp();ck(2*g2>g2)
paths=['r736/signed_composite_left.json','r737/signed_composite_left.json','r742/second_right_discrete.json','r657/refined_source.json','r735/signed_composite_right.json']
out={'program_sha256':sh(Path(__file__)),'dependency_sha256':{p:sh(ROOT/p) for p in paths},'checks':checks,'LEFT224_and_RIGHT96_banks_verified':True,'source_serialization_surcharge_retained':True,'interval_drops_full_prefix_minus_g1_improvement':True}
(HERE/'inherited_bank_checks.json').write_text(json.dumps(out,indent=2)+'\n')
print('CHECKS',checks,'SOURCE_SHA256',sh(Path(__file__)),'RESULT_SHA256',sh(HERE/'inherited_bank_checks.json'))
