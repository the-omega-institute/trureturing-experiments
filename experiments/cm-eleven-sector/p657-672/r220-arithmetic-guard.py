"""Exact acceptance of the complete p=657..672 band; manual evidence, not Lean."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,math,re
import numpy as np
B=Path(__file__).parent
D,E,N=2**20,4096,5632
TARGET=F(2057305236341,409600000000)
DELTA=44*322*(F(200,2**25)+F(2,D))
LOSS=F(45056021,172032000)/2+F(97,24)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(n):return json.loads((B/n).read_text())
def bound_hashes(v,groups=('sources','receipts')):
    for group in groups:
        for n,h in v[group].items():assert sha(B/n)==h,n
# Parent recipes are fixed data; only this round's candidate is executed.
for row in read('r220-source-delta.json'):
    name=row['name'];current=B/('r220-'+name);parent=B/('r218-'+name)
    assert sha(current)==row['source_sha256'] and sha(parent)==row['parent_sha256']
    expected=parent.read_text()
    for old,new in row['transforms']:expected=expected.replace(old,new)
    assert current.read_text()==expected,name
counter=read('r212-truncation-countermodel.json')
assert counter['status']=='pass' and counter['denominator']==4096
assert counter['source_sha256']==sha(B/'r212-truncation-countermodel.py')
assert counter['Q_squared_positive_definite'] and counter['R_hermitian'] and not counter['R_positive_semidefinite']
assert F(counter['negative_quadratic'])==-4
assert DELTA==F(58443,524288) and LOSS==F(1435648021,344064000)
chords=[(F(2),F(2,5),F(96,25),F(0),F(5,12)),(F(7,4),F(1),F(3),F(5,12),F(3,4)),(F(53,35),F(46,35),F(2784,1225),F(3,4),F(697,696))]
for a,b,k,l,u in chords:
    assert (a*a-4,2*a*b,b*b-4)==(-k*l*u,k*(l+u),-k)
    assert a>0 and b>=0 and k>0 and 0<=l<u
assert chords[0][4]==chords[1][3] and chords[1][4]==chords[2][3] and chords[2][4]>1
square,fourth=read('r220-square-certificates.json'),read('r220-fourth-certificates.json')
assert square['status']==fourth['status']=='complete'
assert square['native_exit_code']==0 and not (B/'r220-block-square.stderr').read_bytes()
assert square['dimension']==N and F(square['coefficient_error'])==DELTA
for v in [square,fourth]:
    for n,h in v['sources'].items():assert sha(B/n)==h,n
assert fourth['square_receipt_sha256']==sha(B/'r220-square-certificates.json')
assert sha(B/'r220-coefficients.npz')==square['coefficient_file_sha256']
a=np.load(B/'r220-coefficients.npz')
assert a['carriers'].tolist()==list(range(657,673))
assert a['qr'].shape==a['qi'].shape==(16,11,11,512)
for key,h in square['coefficient_array_sha256'].items():assert hashlib.sha256(a[key].astype('<i8').tobytes()).hexdigest()==h
raw=[json.loads(v) for v in (B/'r220-block-square.stdout').read_text().splitlines()]
assert len(raw)==len(square['receipts'])==16
assert [v['carrier'] for v in raw]==list(range(657,673))
for v,w in zip(raw,square['receipts']):assert all(w[k]==x for k,x in v.items())
assert fourth['refined_carriers']==square['unresolved']==[v['carrier'] for v in fourth['receipts']]
assert not fourth['unresolved']
refined={v['carrier']:v for v in fourth['receipts']}
gamma=read('r220-independent-Gamma.json')
assert gamma['status']=='pass' and gamma['source_sha256']==sha(B/'r220-independent-Gamma.py')
assert (gamma['head_terms'],gamma['log_terms'],gamma['fixed_tail_denominator'])==(64,50,129**2)
fixed=read('r220-fixed-thresholds.json')
assert F(fixed['target'])==TARGET and fixed['remaining_if_all_pass']==149327
accepted=[]
for ix,(v,g,t) in enumerate(zip(square['receipts'],gamma['rows'],fixed['rows'])):
    p=v['carrier'];assert p==g['p']==t['p']==657+ix
    L=F(v['Gamma_lower']);assert g['verified'] and L==F(g['Gamma_lower'])==F(t['Gamma_lower'])
    assert F(t['required_arithmetic_upper_strictly_below'])==L/2-TARGET
    maxq=max(int(abs(a['qr'][ix]).max()),int(abs(a['qi'][ix]).max()))
    assert maxq==int(v['max_coefficient_component'])<2*D
    assert 512**2*11*maxq**2<2**62
    assert 99*6*512*11*maxq**2<2**63
    r,u=int(v['candidate_norm_root']),int(v['twice_square_row_upper'])
    assert 2*(r-1)**2<u<=2*r*r<2**63
    C=F(r,D)+DELTA
    assert C==F(v['complete_arithmetic_norm_upper']) and L/2-C==F(v['matching_lower'])
    assert v['squared_row_pass']==(L/2-C>TARGET) and v['independent_square_entries']==605
    method='squared rows'
    if not v['squared_row_pass']:
        w=refined[p];assert w==read(f'r220-fourth-p{p}.json')
        assert w['status']=='pass' and w['native_exit_code']==0
        assert not (B/f'r220-fourth-p{p}.stderr').read_bytes()
        assert all(w[k]==x for k,x in read(f'r220-fourth-p{p}.stdout').items())
        assert (w['dimension'],w['rounded_square_denominator'])==(N,E)
        assert (w['independent_rounded_square_entries'],w['independent_fourth_entries'])==(605,5)
        r,u=int(w['rounded_square_norm_root']),int(w['twice_rounded_fourth_row_upper'])
        assert 2*(r-1)**2<u<=2*r*r<2**61
        assert 8*N*N*int(w['max_rounded_square_component'])**2<2**61
        S=F(r+2*N,E);assert S==F(w['Q_squared_norm_upper'])
        x=S*D*D;k=math.isqrt(x.numerator//x.denominator)
        if k*k<x:k+=1
        assert (k-1)**2<x<=k*k
        C=F(k,D)+DELTA
        assert C==F(w['complete_arithmetic_norm_upper']) and L==F(w['Gamma_lower'])
        assert L/2-C==F(w['matching_lower']) and F(w['target'])==TARGET
        assert F(w['strict_margin'])==L/2-C-TARGET>0
        method='rounded fourth power'
    assert L/2-C>TARGET
    accepted.append(dict(carrier=p,Gamma_lower=str(L),norm_upper=str(C),matching_lower=str(L/2-C),margin=str(L/2-C-TARGET),method=method))
assert len(accepted)==len(gamma['rows'])==len(fixed['rows'])==16
# Original sharper p=2,3 and every inherited endpoint are immutable data.
prior=read('r178-arithmetic-guard.json')
assert prior['status']=='pass';bound_hashes(prior,('sources','receipts','inherited'))
assert [v['carrier'] for v in prior['accepted']]==list(range(2,337))
for v in prior['accepted']:assert F(v['Gamma_lower'])/2-F(v['norm_upper'])==F(v['matching_lower'])
matching,pmin=min((F(v['matching_lower']),v['carrier']) for v in prior['accepted'])
assert pmin==3 and matching==TARGET and F(prior['complete_crossing_loss'])==LOSS
assert matching-LOSS==F(7312209438161,8601600000000)>F(17,20)
inherited=list(prior['accepted'])
for round_id,lo,hi in [(180,337,353),(182,353,369),(184,369,385),(186,385,401),(188,401,417),(190,417,433),(192,433,449),(194,449,465),(196,465,481),(198,481,497),(200,497,513),(202,513,529),(204,529,545),(206,545,561),(208,561,577),(210,577,593),(212,593,609),(214,609,625),(216,625,641),(218,641,657)]:
    previous=read(f'r{round_id}-arithmetic-guard.json')
    assert previous['status']=='pass';bound_hashes(previous,('sources','receipts'))
    assert [v['carrier'] for v in previous['accepted']]==list(range(lo,hi))
    for v in previous['accepted']:
        assert F(v['Gamma_lower'])/2-F(v['norm_upper'])==F(v['matching_lower'])>matching
    inherited+=previous['accepted']
assert [v['carrier'] for v in inherited]==list(range(2,657))
assert all(F(v['matching_lower'])>matching for v in accepted)
weakest=min(accepted,key=lambda v:F(v['matching_lower']))
mixed=F(weakest['matching_lower'])-LOSS
simple=F((4*mixed).numerator//(4*mixed).denominator,4)
if simple==mixed:simple-=F(1,4)
assert simple<mixed<=simple+F(1,4)
compiled=read('r220-native-compile.json');assert len(compiled)==2
for v in compiled:
    assert v['exit_code']==0 and not v['stderr']
    assert sha(Path(v['command'][-3]))==v['source_sha256']
    assert sha(Path(v['command'][-1]))==v['binary_sha256']
actual=read('r220-computation-result.json')
assert actual['status']=='complete' and len(actual['steps'])==3
for v in actual['steps']:
    assert v['exit_code']==0 and sha(B/v['source'])==v['source_sha256']
    assert not (B/v['source'].replace('.py','.stderr')).read_bytes()
assert not list(B.glob('r220-rounded-square-p*.bin'))
inv=read('r220-invariants.json')
assert inv['status']=='pass' and inv['prior_pairs']==len(inherited)==655
assert inv['extended_prefix_dimension']==2*671*N
assert inv['remaining_if_all_pass']==149327
assert F(inv['prefix_floor'])==matching-LOSS

inherited_full=read('r176-research-guard.json')
unit=F(8230247902357,2048000000000)
high=F(149240179,125000000)
assert TARGET>unit>high>0
assert F(inherited_full['signed_band_1_through_336_mixed_lower'])==unit-LOSS
assert F(inherited_full['signed_band_union_high_carriers_mixed_lower'])==high-LOSS
assert F(inherited_full['signed_band_1_through_336_mixed_lower'])>F(-4,25)
assert F(inherited_full['signed_band_union_high_carriers_mixed_lower'])>F(-3)
sources={'r220-'+v['name']:sha(B/('r220-'+v['name'])) for v in read('r220-source-delta.json')}
sources['r220-arithmetic-guard.py']=sha(Path(__file__))
sources['r212-truncation-countermodel.py']=sha(B/'r212-truncation-countermodel.py')
sources['r220-native-build.py']=sha(B/'r220-native-build.py')
sources['r220-fixed-thresholds.py']=sha(B/'r220-fixed-thresholds.py')
receipts=['r220-invariants.json','r220-source-delta.json','r220-square-certificates.json','r220-fourth-certificates.json','r220-independent-Gamma.json','r220-fixed-thresholds.json','r220-native-compile.json','r220-computation-result.json','r220-block-square.stdout','r212-truncation-countermodel.json','r178-arithmetic-guard.json','r178-certificate-p2.json','r178-certificate-p3.json','r180-arithmetic-guard.json','r182-arithmetic-guard.json','r184-arithmetic-guard.json','r186-arithmetic-guard.json','r188-arithmetic-guard.json','r190-arithmetic-guard.json','r192-arithmetic-guard.json','r194-arithmetic-guard.json','r196-arithmetic-guard.json','r198-arithmetic-guard.json','r200-arithmetic-guard.json','r202-arithmetic-guard.json','r204-arithmetic-guard.json','r206-arithmetic-guard.json','r208-arithmetic-guard.json','r210-arithmetic-guard.json','r212-arithmetic-guard.json','r214-arithmetic-guard.json','r216-arithmetic-guard.json','r218-arithmetic-guard.json','r176-research-guard.json']
receipts += [f'r220-fourth-p{p}.{ext}' for p in refined for ext in ['json','stdout','stderr']]
report=dict(status='pass',scope='manual complete eleven-sector p=657..672; not Lean',accepted=accepted,accepted_positive_carriers=list(range(657,673)),weakest_new_matching=weakest,target=str(TARGET),coefficient_error=str(DELTA),complete_crossing_loss=str(LOSS),dimension=N,new_band_simple_floor=str(simple),new_band_simple_floor_margin=str(mixed-simple),new_band_mixed_lower=str(mixed),new_signed_band_dimension=2*16*N,signed_prefix_floor=str(matching-LOSS),signed_prefix_dimension=2*671*N,minimizing_prefix_carrier=pmin,strict_margin_above_17_20=str(matching-LOSS-F(17,20)),remaining_positive_low_blocks=149327,remaining_low_interval=[673,149999],remaining_phase_sectors=1013,signed_band_1_through_672_mixed_lower=inherited_full['signed_band_1_through_336_mixed_lower'],signed_band_union_high_carriers_mixed_lower=inherited_full['signed_band_union_high_carriers_mixed_lower'],complete_square_rows=16*N,complete_fourth_rows=len(refined)*N,complete_fourth_upper_triangle_entries=len(refined)*N*(N+1)//2,independent_square_entries=16*605,independent_fourth_entries=5*len(refined),computation_steps=actual['steps'],max_child_rss_bytes=actual['max_child_rss_bytes'],rounded_square_positivity_not_assumed=True,all_carrier_positivity='UNPROVED',full_continuous_tail='UNPROVED',corrected_Schur_gap='UNPROVED',lean_verification=False,independent_full_audit=False,sources=sources,receipts={n:sha(B/n) for n in receipts})
(B/'r220-arithmetic-guard.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k not in ['accepted','sources','receipts']},indent=2))
