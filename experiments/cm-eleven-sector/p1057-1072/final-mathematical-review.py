"""Limited independent scalar/postprocessor audit; no full native/row replay."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json
B=Path(__file__).parent
read=lambda name:json.loads((B/name).read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
raw=read('r276-fourth-certificates.json')
a,p,h=map(read,['acceptance.json','paired-row.json','relative-supplier-headroom.json'])
assert raw['status']=='complete' and not raw['unresolved']
assert a['status']==p['status']==h['status']=='pass'
assert h['source_receipts_sha256']==p['source_receipts_sha256']==sha(B/'r276-fourth-certificates.json')
assert h['source_sha256']==sha(B/'relative-supplier-headroom.py')
D,P=2**20,2**28
delta=F(58443,524288)
target=F(2057305236341,409600000000)
loss=F(1435648021,344064000)
item=next(v for v in raw['receipts'] if v['carrier']==1060)
r=D*(F(item['Gamma_lower'])/2-delta-target)
assert r>0
w=h['paired']['first_rejected_row']
assert (w['carrier'],w['row'])==(1060,5625)
b,hh=item['fourth_rows'][5625],item['residue_rows'][5625]
assert (b,hh)==(w['B'],w['H'])==(439318666699,2244674585926)
spot=[]
for name,bb,hhi,section in [('paired',b,hh,h['paired']),
                           ('rectangle',max(item['fourth_rows']),max(item['residue_rows']),h['rectangle'])]:
 assert F(section['rejected_factor'])-F(section['admitted_factor'])==F(1,2**32)
 for key,want in [('admitted_factor',True),('rejected_factor',False)]:
  s=F(section[key]);q=2*r*r-s*hhi
  slack=q*q-2*P*P*s*bb
  ok=q>=0 and slack>=0
  assert ok==want
  spot.append(dict(scope=name,boundary=key,carrier=1060,row=5625 if name=='paired' else -1,
                   factor=str(s),B=bb,H=hhi,sign=str(q),quartic_slack=str(slack),admitted=ok))
 # Reproduce the producer's unreduced dyadic witness bytes from exact fractions.
 s=F(section['rejected_factor']);v=2**32;u=s*v
 assert u.denominator==1
 z=2*r.numerator**2*v-hhi*u.numerator*r.denominator**2
 slack=z*z-2*P*P*bb*u.numerator*v*r.denominator**4
 assert z>0 and slack<0
 assert str(z)==section['first_rejected_row']['sign']
 assert str(slack)==section['first_rejected_row']['quartic_slack']
assert F(h['paired']['admitted_factor'])>F(h['rectangle']['rejected_factor'])
gap=F(h['paired']['admitted_factor'])-F(h['rectangle']['rejected_factor'])
assert gap==F(h['paired_improvement_lower'])==F(5277351,536870912)
assert h['strict_factor_improvement_certified']

original=[];paired=[]
assert len(raw['receipts'])==len(p['receipts'])==16
for v,w in zip(raw['receipts'],p['receipts']):
 assert v['carrier']==w['carrier']
 gm=F(v['Gamma_lower'])/2
 co=F(v['unweighted_quartic_k'],D)+delta
 cp=F(w['paired_k'],D)+delta
 assert co==F(v['norm_upper'])==F(w['original_norm_upper'])
 assert cp==F(w['paired_norm_upper'])<=co
 mo,mp=gm-co,gm-cp
 assert mo==F(v['matching_lower'])
 assert mp==F(w['paired_matching'])
 assert mo-loss==F(v['post_crossing_floor'])
 assert mp-loss==F(w['paired_floor'])
 original.append((mo-loss,v['carrier']))
 paired.append((mp-loss,v['carrier']))
omin,op=min(original);pmin,pp=min(paired)
assert op==pp==1060
assert omin==F(a['band_floor'])==F(p['original_band_floor'])==F(283456131715243,43008000000000)
assert pmin==F(p['paired_band_floor'])==F(141775213318559,21504000000000)
assert pmin-omin==F(p['band_improvement'])==F(2299,1048576)
assert omin>F(659,100) and pmin>F(659,100)
assert F(a['prefix_floor'])==target-loss==F(7312209438161,8601600000000)>F(17,20)
assert h['no_new_native_rows'] and not h['physical_error_supplier_claimed']
assert not h['Lean_verified'] and not h['independent_full_replay']
out=dict(status='pass',round=276,reviewer='r276_source_review',
 scope='Read-only source/formula review, four scalar dyadic boundary checks at p1060, and sixteen-per-method endpoint-minimum recalculations; no independent replay of all boundary rows.',
 direct_boundary_checks=spot,bracket_width=str(F(1,2**32)),
 rectangle_admissible_set_inclusion='For every s>=1, each paired B_i,H_i is bounded by its same-carrier separate maxima, so rectangular admission implies paired admission. Both baseline gates passed in the owner run; no new global row replay was done here.',
 strict_factor_improvement_lower=str(gap),
 original_minimum_carrier=op,original_band_floor=str(omin),
 paired_minimum_carrier=pp,paired_band_floor=str(pmin),band_improvement=str(pmin-omin),
 prefix_floor=a['prefix_floor'],
 abstract_only='Sharpness holds in the abstract supplier class independently at each scale; it is not sharpness or a perturbation path for the fixed native truncation/Toeplitz matrices. No physical relative-error supplier is asserted.',
 equality='A threshold equality gives a weak norm gate. Strict actual matching still requires the separate strict Gamma supplier.',
 full_native_replay=False,all_boundary_rows_independently_replayed=False,Lean_verified=False,
 external_executables_called=False,
 input_sha256={n:sha(B/n) for n in ['r276-fourth-certificates.json','acceptance.json','paired-row.json','relative-supplier-headroom.py','relative-supplier-headroom.json']},
 source_sha256=sha(Path(__file__)))
(B/'final-mathematical-review.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k not in ['direct_boundary_checks','input_sha256']},indent=2))
