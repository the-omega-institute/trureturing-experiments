"""Reconcile actual complete native receipts with exact rational bounds; no Lean claim."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,math
import numpy as np
B=Path(__file__).parent
read=lambda n:json.loads((B/n).read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
D,E,n=2**20,4096,5632
loss=F(1435648021,344064000);target=F(2057305236341,409600000000)
delta=44*322*(F(200,2**25)+F(2,D))
assert delta==F(58443,524288)
square=read('r222-square-certificates.json');four=read('r222-fourth-certificates.json')
actual=read('r222-computation-result.json');gamma=read('r222-independent-Gamma.json');fixed=read('r222-fixed-thresholds.json')
assert actual['status']=='complete' and len(actual['steps'])==3
for row in actual['steps']:
 assert row['exit_code']==0 and sha(B/row['source'])==row['source_sha256']
 assert not (B/row['source'].replace('.py','.stderr')).read_bytes()
assert square['status']==four['status']=='complete' and square['native_exit_code']==0
assert not (B/'r222-block-square.stderr').read_bytes()
for v in [square,four]:
 for name,h in v['sources'].items():assert sha(B/name)==h,name
assert four['square_receipt_sha256']==sha(B/'r222-square-certificates.json')
assert gamma['status']=='pass' and gamma['source_sha256']==sha(B/'r222-independent-Gamma.py')
assert (gamma['head_terms'],gamma['log_terms'],gamma['fixed_tail_denominator'])==(64,50,129**2)
assert fixed['source_sha256']==sha(B/'r222-fixed-thresholds.py') and F(fixed['target'])==target
coeff=B/'r222-coefficients.npz';assert sha(coeff)==square['coefficient_file_sha256']
a=np.load(coeff);assert a['carriers'].tolist()==list(range(673,689))
assert a['qr'].shape==a['qi'].shape==(16,11,11,512)
for key,h in square['coefficient_array_sha256'].items():assert hashlib.sha256(a[key].astype('<i8').tobytes()).hexdigest()==h
assert square['unresolved']==four['refined_carriers']==list(range(673,689)) and not four['unresolved']
accepted=[]
for sq,v,g,t in zip(square['receipts'],four['receipts'],gamma['rows'],fixed['rows']):
 p=v['carrier'];assert p==sq['carrier']==g['p']==t['p']==673+len(accepted)
 assert v==read(f'r222-fourth-p{p}.json') and v['native_exit_code']==0 and v['status']=='pass'
 assert not (B/f'r222-fourth-p{p}.stderr').read_bytes()
 raw=read(f'r222-fourth-p{p}.stdout');assert all(v[k]==val for k,val in raw.items())
 assert (v['dimension'],v['rounded_square_denominator'])==(n,E)
 assert (v['independent_rounded_square_entries'],v['independent_fourth_entries'])==(605,5)
 L=F(v['Gamma_lower']);assert g['verified'] and L==F(sq['Gamma_lower'])==F(g['Gamma_lower'])==F(t['Gamma_lower'])
 assert F(g['strict_lower_margin'])>0 and F(t['required_arithmetic_upper_strictly_below'])==L/2-target
 rt=int(v['rounded_square_norm_root']);bb=int(v['twice_rounded_fourth_row_upper'])
 assert 2*(rt-1)**2<bb<=2*rt**2<2**61
 maxq=int(sq['max_coefficient_component']);maxr=int(v['max_rounded_square_component'])
 assert 512**2*11*maxq**2<2**62 and 99*6*512*11*maxq**2<2**63
 assert 8*n*n*maxr**2<2**61
 x=F(rt+2*n,E)*D*D;k=math.isqrt(x.numerator//x.denominator)
 if k*k<x:k+=1
 assert (k-1)**2<x<=k*k
 C=F(k,D)+delta;matching=L/2-C
 assert C==F(v['complete_arithmetic_norm_upper']) and matching==F(v['matching_lower'])>target
 assert F(v['strict_margin'])==matching-target
 accepted.append(dict(carrier=p,Gamma_lower=str(L),norm_upper=str(C),matching_lower=str(matching),B=bb,r=rt))
assert len(accepted)==16
w=min(accepted,key=lambda v:F(v['matching_lower']));mixed=F(w['matching_lower'])-loss
assert w['carrier']==675 and mixed==F(265237876873771,43008000000000)>6
assert mixed-6==F(7189876873771,43008000000000)
assert target-loss==F(7312209438161,8601600000000)>F(17,20)
report=dict(status='pass',accepted=accepted,weakest=w,band_mixed_floor=str(mixed),band_floor_margin=str(mixed-6),prefix_floor=str(target-loss),crossing_loss=str(loss),prefix_dimension=2*687*n,remaining_positive_blocks=149311,complete_rows=16*n,complete_fourth_entries=16*n*(n+1)//2,source_sha256=sha(Path(__file__)),source_hashes={p.name:sha(p) for p in sorted(B.iterdir()) if p.suffix in ['.py','.cpp']},receipt_hashes={p.name:sha(p) for p in sorted(B.iterdir()) if p.suffix in ['.json','.stdout','.stderr'] and p.name!='r222-acceptance.json'},lean_verification=False,independent_full_audit=False)
(B/'r222-acceptance.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k not in ['accepted','source_hashes','receipt_hashes']},indent=2))
