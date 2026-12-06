"""Exact complete-band acceptance, preserving all three same-source norm consumers."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,math
import numpy as np
B=Path(__file__).parent
read=lambda name:json.loads((B/name).read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
D,E,n=2**20,4096,5632;W=D*D//E
TARGET=F(2057305236341,409600000000);DELTA=F(58443,524288)
LOSS=F(1435648021,344064000);assert LOSS==F(45056021,172032000)/2+F(97,24)
def leastroot(x):
 k=math.isqrt(x.numerator//x.denominator)
 if k*k<x:k+=1
 assert (k-1)**2<x<=k*k
 return k
base=read('r245-baseline-endpoints.json');assert base['status']=='pass' and (base['positive_carriers'],base['all_prior_subbands_checked'])==(847,56)
sq=read('r245-square-certificates.json');fo=read('r245-fourth-certificates.json');run=read('r245-computation-result.json');gr=read('r245-independent-Gamma.json');res=read('r245-residue-certificates.json');fixed=read('r245-fixed-thresholds.json')
assert run['status']=='complete' and [v['exit_code'] for v in run['steps']]==[0,0,0]
for step in run['steps']:
 assert sha(B/step['source'])==step['source_sha256']
 assert not (B/step['source'].replace('.py','.stderr')).read_bytes()
assert sq['status']==fo['status']=='complete' and sq['native_exit_code']==0
assert sq['unresolved']==fo['refined_carriers']==list(range(849,865)) and not fo['unresolved']
assert fo['square_receipt_sha256']==sha(B/'r245-square-certificates.json')
for v in [sq,fo]:
 for name,digest in v['sources'].items():assert sha(B/name)==digest,name
assert gr['status']==res['status']=='pass' and res['native_exit_code']==0
assert (res['complete_rows'],res['direct_complete_rows'],res['direct_scalar_entries'])==(90112,48,270336)
assert gr['source_sha256']==sha(B/'r245-independent-Gamma.py')
assert (gr['head_terms'],gr['log_terms'],gr['fixed_tail_denominator'])==(64,50,129**2)
assert fixed['source_sha256']==sha(B/'r245-fixed-thresholds.py')
assert F(fixed['target'])==TARGET and fixed['remaining_if_all_pass']==149135
assert sq['coefficient_file_sha256']==res['coefficient_sha256']==sha(B/'r245-coefficients.npz')
a=np.load(B/'r245-coefficients.npz');assert a['carriers'].tolist()==list(range(849,865))
for key,digest in sq['coefficient_array_sha256'].items():assert hashlib.sha256(a[key].astype('<i8').tobytes()).hexdigest()==digest
for name,digest in res['source_sha256'].items():assert sha(B/name)==digest
accepted=[]
for p,s,v,g,rr,th in zip(range(849,865),sq['receipts'],fo['receipts'],gr['rows'],res['receipts'],fixed['rows']):
 assert p==s['carrier']==v['carrier']==g['p']==rr['carrier']==th['p']
 assert v==read(f'r245-fourth-p{p}.json') and v['status']=='pass' and v['native_exit_code']==0
 raw=read(f'r245-fourth-p{p}.stdout');assert all(v[k]==w for k,w in raw.items())
 assert not (B/f'r245-fourth-p{p}.stderr').read_bytes()
 assert (v['dimension'],v['rounded_square_denominator'],v['independent_rounded_square_entries'],v['independent_fourth_entries'])==(n,E,605,5)
 maxq=int(s['max_coefficient_component']);maxr=int(v['max_rounded_square_component'])
 assert 512**2*11*maxq**2<2**62 and 99*6*512*11*maxq**2<2**63 and 8*n*n*maxr**2<2**61
 r=int(v['rounded_square_norm_root']);twice=int(v['twice_rounded_fourth_row_upper']);u=int(v['twice_residue_row_upper'])
 assert 2*(r-1)**2<twice<=2*r*r<2**61
 assert u==int(rr['twice_residue_row_upper'])==max(rr['rows'])<3*n*W<2**63
 assert rr['rows'][rr['maximizing_row']]==u
 for check in rr['direct_rows']:assert check['twice_residue_sum']==rr['rows'][check['row']]
 assert {0,n-1,rr['maximizing_row']}=={x['row'] for x in rr['direct_rows']}
 alpha=F(u,2*D*D);uniform=F(99*n-29,70*E)
 assert F(v['residue_allowance'])==alpha and 1<alpha<F(107,100)<uniform==F(v['uniform_allowance'])
 exact=F(r,E)+alpha;old=F(r,E)+uniform;conservative=F(r+2*n,E)
 assert F(v['Q_squared_norm_upper'])==exact<old<conservative
 k=leastroot(exact*D*D);ku=leastroot(old*D*D);kc=leastroot(conservative*D*D)
 assert 2*(k-1)**2<2*W*r+u<=2*k*k
 C=F(k,D)+DELTA;Cu=F(ku,D)+DELTA;Cc=F(kc,D)+DELTA
 assert C==F(v['complete_arithmetic_norm_upper'])<Cu<Cc
 L=F(s['Gamma_lower']);assert L==F(v['Gamma_lower'])==F(g['Gamma_lower'])==F(th['Gamma_lower'])
 assert g['verified'] and F(g['strict_lower_margin'])>0 and F(th['required_arithmetic_upper_strictly_below'])==L/2-TARGET
 assert L/2-C==F(v['matching_lower'])>TARGET and L/2-Cc>TARGET
 accepted.append(dict(carrier=p,Gamma_lower=str(L),norm_upper=str(C),matching_lower=str(L/2-C),B=twice,r=r,H=u,maximizing_row=rr['maximizing_row'],k=k,uniform_k=ku,conservative_k=kc,residue_allowance=str(alpha),uniform_allowance=str(uniform),uniform_norm_upper=str(Cu),uniform_matching_lower=str(L/2-Cu),conservative_norm_upper=str(Cc),conservative_matching_lower=str(L/2-Cc),exact_matching_gain_over_uniform=str(Cu-C)))
weakest=min(accepted,key=lambda v:F(v['matching_lower']));uniform_weakest=min(accepted,key=lambda v:F(v['uniform_matching_lower']));mixed=F(weakest['matching_lower'])-LOSS
full={int(p):v for p,v in base['original_endpoint_rows'].items()};full.update({v['carrier']:v for v in accepted})
assert sorted(full)==list(range(2,865)) and min(full,key=lambda p:F(full[p]['matching_lower']))==3
prefix=TARGET-LOSS;assert prefix==F(7312209438161,8601600000000)>F(17,20)
floor=F((mixed*20)//1,20)
if floor==mixed:floor-=F(1,20)
report=dict(status='pass',accepted=accepted,weakest=weakest,uniform_weakest=uniform_weakest,band_mixed_floor=str(mixed),uniform_band_mixed_floor=str(F(uniform_weakest['uniform_matching_lower'])-LOSS),display_floor=str(floor),display_grid_denominator=20,display_floor_margin=str(mixed-floor),uniform_display_deficit=str(floor-(F(uniform_weakest['uniform_matching_lower'])-LOSS)),prefix_floor=str(prefix),crossing_loss=str(LOSS),positive_matching_blocks=len(full),prefix_dimension=2*863*n,remaining_positive_blocks=149135,complete_rows=16*n,complete_fourth_entries=16*n*(n+1)//2,first_square_direct_entries=9680,fourth_power_direct_entries=80,complete_residue_rows=res['complete_rows'],direct_complete_residue_rows=48,direct_residue_entries=270336,source_sha256=sha(Path(__file__)),source_hashes={p.name:sha(p) for p in B.iterdir() if p.suffix in ['.py','.cpp']},lean_verification=False,independent_full_audit=False)
(B/'r245-acceptance.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k not in ['accepted','source_hashes']},indent=2))
