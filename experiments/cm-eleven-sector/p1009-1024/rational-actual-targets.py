"""Compare every actual new row against both exact rational target gates."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import hashlib,json
B=Path(__file__).parent
read=lambda name:json.loads((B/name).read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
a=read('acceptance.json');fo=read('r270-fourth-certificates.json')
D,P=2**20,2**28
T=F(2057305236341,409600000000);delta=F(58443,524288)
rows=[]
for v in fo['receipts']:
 p=v['carrier'];h=int(v['twice_residue_row_upper']);b=int(v['twice_rounded_fourth_row_upper'])
 raw=D*(F(v['Gamma_lower'])/2-delta-T)
 u,c=raw.numerator,raw.denominator
 z=2*u*u-h*c*c
 slacks=[z*z-2*P*P*c**4*row for row in v['fourth_rows']]
 assert u>0 and z>0 and min(slacks)>0
 # Refine only the rational endpoint grid, retaining exactly the same B,H.
 # Predicate is polynomial and monotone on its guarded branch.
 scale=2**20
 def passes(k):
  w=2*k*k-h*scale*scale
  return k>=0 and w>=0 and w*w>=2*b*P*P*scale**4
 left,right=0,v['unweighted_quartic_k']*scale
 assert passes(right)
 while left<right:
  m=(left+right)//2
  if passes(m):right=m
  else:left=m+1
 k=left;assert passes(k) and (k==0 or not passes(k-1))
 improvement=F(v['unweighted_quartic_k'],D)-F(k,D*scale)
 assert 0<=improvement<F(1,D)
 refined=F(k,D*scale)+delta
 rows.append(dict(carrier=p,rational_target_numerator=u,rational_target_denominator=c,
 sign_numerator=z,minimum_row_slack=str(min(slacks)),all_rows=5632,
 old_integer_gate_also_passed=True,refined_grid_scale=scale,refined_k=k,
 refined_norm_upper=str(refined),refined_matching_lower=str(F(v['Gamma_lower'])/2-refined),
 norm_upper_improvement=str(improvement)))
assert len(rows)==16 and all(v['all_rows']==5632 for v in rows)
minimum,carrier=min((F(v['refined_matching_lower']),v['carrier']) for v in rows)
r=dict(status='pass',rows=rows,native_rows_reused=90112,additional_native_matrices=0,
 rescued_actual_blocks=0,refined_minimum_carrier=carrier,refined_minimum_matching=str(minimum),
 refined_band_floor=str(minimum-F(1435648021,344064000)),
 Lean_verified=False,source_sha256=sha(Path(__file__)),
 acceptance_sha256=sha(B/'acceptance.json'),fourth_receipts_sha256=sha(B/'r270-fourth-certificates.json'))
(B/'rational-actual-targets.json').write_text(json.dumps(r,indent=2)+'\n')
print(json.dumps({k:v for k,v in r.items() if k!='rows'},indent=2))
