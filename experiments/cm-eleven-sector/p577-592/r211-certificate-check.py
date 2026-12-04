"""Reconcile complete original receipts and exact Gamma/norm arithmetic; no native rerun."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,math
B=Path(__file__).parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(n):return json.loads((B/n).read_text())
g=read('r210-arithmetic-guard.json'); prior=read('r209-certificate-check.json')
assert g['status']==prior['status']=='pass'
for group in ['sources','receipts']:
 for n,h in g[group].items():assert sha(B/n)==h,n
for row in read('r210-source-delta.json'):
 current=B/('r210-'+row['name']);parent=B/('r208-'+row['name'])
 assert sha(current)==row['source_sha256'] and sha(parent)==row['parent_sha256']
 expected=parent.read_text()
 for old,new in row['transforms']:expected=expected.replace(old,new)
 assert current.read_text()==expected
accepted=list(prior['accepted']);assert [v['carrier'] for v in accepted]==list(range(2,577))
D,E,n=2**20,4096,5632
loss=F(45056021,172032000)/2+F(97,24); delta=44*322*(F(200,2**25)+F(2,D))
assert delta==F(58443,524288) and loss==F(1435648021,344064000)
square=read('r210-square-certificates.json');fourth=read('r210-fourth-certificates.json')
assert square['status']==fourth['status']=='complete' and square['native_exit_code']==0 and not fourth['unresolved']
assert fourth['square_receipt_sha256']==sha(B/'r210-square-certificates.json')
raw=[json.loads(s) for s in (B/'r210-block-square.stdout').read_text().splitlines()];assert len(raw)==16
# A fresh rational logarithm enclosure with an explicit geometric remainder.
def core(y):
 z=(y-1)/(y+1); lo=2*sum((z**(2*k+1)/F(2*k+1) for k in range(50)),F())
 return lo,lo+2*z**101/(101*(1-z*z))
def gamma(p,L):
 t2=(327680*p)**2
 head=sum((F(16*t2,(2*j+1)*((2*j+1)**2+4*t2)) for j in range(64)),F())
 y=1+F(4*t2,129**2);e=0
 while y>=2:y/=2;e+=1
 a,b=core(y);c,d=core(F(2));assert L<head+a+e*c<head+b+e*d<L+F(1,10**6)
for p,v,w,z,rv in zip(range(577,593),square['receipts'],fourth['receipts'],g['accepted'],raw):
 assert p==v['carrier']==w['carrier']==z['carrier']==rv['carrier']
 assert all(v[k]==x for k,x in rv.items())
 assert w==read(f'r210-fourth-p{p}.json') and all(w[k]==x for k,x in read(f'r210-fourth-p{p}.stdout').items())
 assert w['status']=='pass' and w['native_exit_code']==0 and not (B/f'r210-fourth-p{p}.stderr').read_bytes()
 assert not v['squared_row_pass']
 q=int(v['max_coefficient_component']);assert 512**2*11*q*q<2**62 and 99*6*512*11*q*q<2**63
 assert 8*n*n*int(w['max_rounded_square_component'])**2<2**61
 r,bp=int(w['rounded_square_norm_root']),int(w['twice_rounded_fourth_row_upper'])
 assert 2*(r-1)**2<bp<=2*r*r
 x=F(r+2*n,E)*D*D; k=math.isqrt(x.numerator//x.denominator)
 if k*k<x:k+=1
 assert (k-1)**2<x<=k*k
 L,C=F(v['Gamma_lower']),F(k,D)+delta
 assert C==F(w['complete_arithmetic_norm_upper'])==F(z['norm_upper'])
 assert L==F(w['Gamma_lower'])==F(z['Gamma_lower'])
 assert L/2-C==F(z['matching_lower'])>F(2057305236341,409600000000)
 gamma(p,L);accepted.append(z)
assert [v['carrier'] for v in accepted]==list(range(2,593))
assert all(F(v['Gamma_lower'])/2-F(v['norm_upper'])==F(v['matching_lower']) for v in accepted)
bm,bp=min((F(v['matching_lower']),v['carrier']) for v in g['accepted'])
assert bp==585 and bm==F(10346768740319,1024000000000)
assert bm-loss==F(127554142234199,21504000000000)>F(23,4)
m,p=min((F(v['matching_lower']),v['carrier']) for v in accepted)
assert p==3 and m-loss==F(7312209438161,8601600000000)>F(17,20)
actual=read('r210-computation-result.json');assert actual['status']=='complete' and len(actual['steps'])==3
for v in actual['steps']:assert v['exit_code']==0 and sha(B/v['source'])==v['source_sha256']
for v in read('r210-native-compile.json'):assert v['exit_code']==0 and not v['stderr']
assert not g['lean_verification'] and not g['independent_full_audit']
for k in ['all_carrier_positivity','full_continuous_tail','corrected_Schur_gap']:assert g[k]=='UNPROVED'
report=dict(status='pass',scope='original complete receipts reconciled; manual, no Lean or native rerun',accepted=accepted,
 new_band_bottleneck=bp,new_band_matching=str(bm),new_band_mixed=str(bm-loss),new_band_margin=str(bm-loss-F(23,4)),
 signed_prefix_floor=str(m-loss),strict_margin=str(m-loss-F(17,20)),combined_fourth_rows=591*n,
 combined_fourth_entries=591*n*(n+1)//2,combined_square_samples=591*605,combined_fourth_samples=591*5,
 signed_prefix_dimension=2*591*n,signed_prefix_with_unit_dimension=2*592*n,remaining_positive_low_blocks=149999-592,
 original_arithmetic_guard_sha256=sha(B/'r210-arithmetic-guard.json'),guard_sha256=sha(Path(__file__)))
(B/'r211-certificate-check.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k!='accepted'},indent=2))
