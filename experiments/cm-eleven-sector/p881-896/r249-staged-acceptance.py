"""Exact complete-source acceptance, preserving all four matching norm consumers."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,math
import numpy as np
B=Path(__file__).parent
read=lambda name:json.loads((B/name).read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
D,E,n=2**20,4096,5632;W=D*D//E
TARGET=F(2057305236341,409600000000);DELTA=F(58443,524288);LOSS=F(1435648021,344064000)
assert LOSS==F(45056021,172032000)/2+F(97,24)
def leastroot(x):
 k=math.isqrt(x.numerator//x.denominator)
 if k*k<x:k+=1
 assert (k-1)**2<x<=k*k
 return k
base=read('r249-baseline-endpoints.json');assert base['status']=='pass' and (base['positive_carriers'],base['all_prior_subbands_checked'])==(879,60)
sq=read('r249-square-certificates.json');fo=read('r249-fourth-certificates.json');run=read('r249-computation-result.json');gr=read('r249-independent-Gamma.json');direct=read('r249-direct-residue.json');fixed=read('r249-fixed-thresholds.json');diag=read('r249-radical-diagnostics.json')
assert run['status']=='complete' and [v['exit_code'] for v in run['steps']]==[0,0,0]
for step in run['steps']:
 assert sha(B/step['source'])==step['source_sha256']
 assert not (B/step['source'].replace('.py','.stderr')).read_bytes()
assert sq['status']==fo['status']=='complete' and sq['native_exit_code']==0
assert sq['unresolved']==fo['refined_carriers']==list(range(881,897)) and not fo['unresolved']
assert fo['square_receipt_sha256']==sha(B/'r249-square-certificates.json')
for v in [sq,fo]:
 for name,digest in v['sources'].items():assert sha(B/name)==digest,name
assert gr['status']==direct['status']==diag['status']=='pass'
assert gr['source_sha256']==sha(B/'r249-independent-Gamma.py')
assert (gr['head_terms'],gr['log_terms'],gr['fixed_tail_denominator'])==(64,50,129**2)
assert fixed['source_sha256']==sha(B/'r249-fixed-thresholds.py')
assert F(fixed['target'])==TARGET and fixed['remaining_if_all_pass']==149103
assert sq['coefficient_file_sha256']==direct['coefficient_sha256']==sha(B/'r249-coefficients.npz')
a=np.load(B/'r249-coefficients.npz');assert a['carriers'].tolist()==list(range(881,897))
for key,digest in sq['coefficient_array_sha256'].items():assert hashlib.sha256(a[key].astype('<i8').tobytes()).hexdigest()==digest
for name,digest in direct['source_sha256'].items():assert sha(B/name)==digest
assert diag['assertions']==110269 and diag['source_sha256']==sha(B/'r249-radical-diagnostics.py')
accepted=[]
for p,s,v,g,rr,th in zip(range(881,897),sq['receipts'],fo['receipts'],gr['rows'],direct['receipts'],fixed['rows']):
 assert p==s['carrier']==v['carrier']==g['p']==rr['carrier']==th['p']
 assert v==read(f'r249-fourth-p{p}.json') and v['status']=='pass' and v['native_exit_code']==0
 raw=read(f'r249-fourth-p{p}.stdout');assert all(v[k]==w for k,w in raw.items())
 assert not (B/f'r249-fourth-p{p}.stderr').read_bytes()
 assert (v['dimension'],v['rounded_square_denominator'],v['independent_rounded_square_entries'],v['independent_fourth_entries'])==(n,E,605,5)
 maxq=int(s['max_coefficient_component']);maxr=int(v['max_rounded_square_component'])
 assert 512**2*11*maxq**2<2**62 and 99*6*512*11*maxq**2<2**63 and 8*n*n*maxr**2<2**61
 r=int(v['rounded_square_norm_root']);twice=int(v['twice_rounded_fourth_row_upper']);H=int(v['twice_radical_residue_row_upper']);Hc=int(v['twice_residue_row_upper'])
 assert 2*(r-1)**2<twice<=2*r*r<2**61
 assert H==max(v['radical_rows'])<Hc==max(v['chord_rows'])<3*n*W<2**63
 assert all(0<=x<=y for x,y in zip(v['radical_rows'],v['chord_rows']))
 selected={0,n-1,rr['radical_maximizing_row'],rr['chord_maximizing_row']};assert selected=={x['row'] for x in rr['direct_rows']}
 for row in rr['direct_rows']:
  assert row['radical_sum']==v['radical_rows'][row['row']] and row['chord_sum']==v['chord_rows'][row['row']]
 alpha=F(H,2*D*D);chord=F(Hc,2*D*D);uniform=F(99*n-29,70*E);conservative=F(2*n,E)
 assert F(v['residue_allowance'])==alpha<chord==F(v['chord_allowance'])<uniform==F(v['uniform_allowance'])<conservative
 bounds=[F(r,E)+b for b in [alpha,chord,uniform,conservative]]
 assert F(v['Q_squared_norm_upper'])==bounds[0] and F(v['chord_Q_squared_norm_upper'])==bounds[1]
 roots=[leastroot(b*D*D) for b in bounds];k,kc,ku,ko=roots
 assert 2*(k-1)**2<2*W*r+H<=2*k*k
 assert k<kc<ku<ko
 C,Cc,Cu,Co=[F(k,D)+DELTA for k in roots]
 assert C==F(v['complete_arithmetic_norm_upper'])
 L=F(s['Gamma_lower']);assert L==F(v['Gamma_lower'])==F(g['Gamma_lower'])==F(th['Gamma_lower'])
 assert g['verified'] and F(g['strict_lower_margin'])>0 and F(th['required_arithmetic_upper_strictly_below'])==L/2-TARGET
 assert L/2-C==F(v['matching_lower'])>TARGET and L/2-Co>TARGET
 accepted.append(dict(carrier=p,Gamma_lower=str(L),norm_upper=str(C),matching_lower=str(L/2-C),B=twice,r=r,H=H,chord_H=Hc,maximizing_row=rr['radical_maximizing_row'],chord_maximizing_row=rr['chord_maximizing_row'],k=k,chord_k=kc,uniform_k=ku,conservative_k=ko,radical_allowance=str(alpha),chord_allowance=str(chord),uniform_allowance=str(uniform),chord_norm_upper=str(Cc),chord_matching_lower=str(L/2-Cc),uniform_norm_upper=str(Cu),uniform_matching_lower=str(L/2-Cu),conservative_norm_upper=str(Co),conservative_matching_lower=str(L/2-Co),exact_matching_gain_over_chord=str(Cc-C),exact_matching_gain_over_uniform=str(Cu-C)))
weakest=min(accepted,key=lambda v:F(v['matching_lower']));chord_weakest=min(accepted,key=lambda v:F(v['chord_matching_lower']));uniform_weakest=min(accepted,key=lambda v:F(v['uniform_matching_lower']));mixed=F(weakest['matching_lower'])-LOSS
full={int(p):v for p,v in base['original_endpoint_rows'].items()};full.update({v['carrier']:v for v in accepted})
assert sorted(full)==list(range(2,897)) and min(full,key=lambda p:F(full[p]['matching_lower']))==3
prefix=TARGET-LOSS;assert prefix==F(7312209438161,8601600000000)>F(17,20)
floor=F((mixed*20)//1,20)
if floor==mixed:floor-=F(1,20)
report=dict(status='pass',accepted=accepted,weakest=weakest,chord_weakest=chord_weakest,uniform_weakest=uniform_weakest,band_mixed_floor=str(mixed),chord_band_mixed_floor=str(F(chord_weakest['chord_matching_lower'])-LOSS),uniform_band_mixed_floor=str(F(uniform_weakest['uniform_matching_lower'])-LOSS),display_floor=str(floor),display_grid_denominator=20,display_floor_margin=str(mixed-floor),prefix_floor=str(prefix),crossing_loss=str(LOSS),positive_matching_blocks=len(full),prefix_dimension=2*895*n,remaining_positive_blocks=149103,complete_rows=16*n,complete_fourth_entries=16*n*(n+1)//2,first_square_direct_entries=9680,fourth_power_direct_entries=80,complete_radical_rows=16*n,complete_chord_rows=16*n,direct_complete_residue_rows=direct['direct_complete_rows'],direct_residue_entries=direct['direct_scalar_entries'],scientific_diagnostic_assertions=diag['assertions'],source_sha256=sha(Path(__file__)),source_hashes={p.name:sha(p) for p in B.iterdir() if p.suffix in ['.py','.cpp']},lean_verification=False,independent_full_audit=False)
(B/'r249-staged-acceptance.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:v for k,v in report.items() if k not in ['accepted','source_hashes']},indent=2))
