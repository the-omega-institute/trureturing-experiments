"""Accept exact new quartic certificates and all four retained same-source bounds."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,importlib.util,json,subprocess,sys
B=Path(__file__).parent
read=lambda name:json.loads((B/name).read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
r=subprocess.run([sys.executable,str(B/'r249-staged-acceptance.py')],capture_output=True,text=True)
(B/'r249-staged-acceptance.stdout').write_text(r.stdout);(B/'r249-staged-acceptance.stderr').write_text(r.stderr)
assert r.returncode==0,r.stderr
s=read('r249-staged-acceptance.json');assert s['status']=='pass'
spec=importlib.util.spec_from_file_location('quartic',B/'r249-quartic.py');q=importlib.util.module_from_spec(spec);spec.loader.exec_module(q)
diag=read('r249-quartic-diagnostics.json');assert diag['status']=='pass' and diag['cases']==4601
for name,digest in diag['source_sha256'].items():assert sha(B/name)==digest
D=2**20;W=2**28;DELTA=F(58443,524288);LOSS=F(1435648021,344064000);TARGET=F(2057305236341,409600000000)
accepted=[]
for row in s['accepted']:
 v=dict(row);k=q.least_quartic(v['B'],v['H'],W);assert k==q.independent_nested_integer(v['B'],v['H'],W)
 oldk=v['k'];assert k<=oldk
 d=2*k*k-v['H'];assert d>=0 and d*d>=2*v['B']*W*W
 prev=2*(k-1)**2-v['H'];assert k==0 or prev<0 or prev*prev<2*v['B']*W*W
 C=F(k,D)+DELTA;L=F(v['Gamma_lower'])
 assert C<=F(v['norm_upper']) and L/2-C>=F(v['matching_lower'])>TARGET
 v.update(staged_k=oldk,staged_norm_upper=v['norm_upper'],staged_matching_lower=v['matching_lower'],k=k,norm_upper=str(C),matching_lower=str(L/2-C),quartic_nonnegative_gap=d,quartic_square=d*d,quartic_threshold=2*v['B']*W*W,predecessor_gap=prev,predecessor_rejected_by='negative gap' if prev<0 else 'strict square inequality',gain_over_staged=str(F(oldk-k,D)),exact_matching_gain_over_chord=str(F(v['chord_norm_upper'])-C),exact_matching_gain_over_uniform=str(F(v['uniform_norm_upper'])-C))
 accepted.append(v)
base=read('r249-baseline-endpoints.json');full={int(p):v for p,v in base['original_endpoint_rows'].items()};full.update({v['carrier']:v for v in accepted})
assert sorted(full)==list(range(2,897)) and min((F(v['matching_lower']),p) for p,v in full.items())==(TARGET,3)
weak=min(accepted,key=lambda v:F(v['matching_lower']));mixed=F(weak['matching_lower'])-LOSS
floor=F((mixed*20)//1,20)
if mixed==floor:floor-=F(1,20)
report=dict(s);report.update(accepted=accepted,weakest=weak,band_mixed_floor=str(mixed),display_floor=str(floor),display_floor_margin=str(mixed-floor),staged_band_mixed_floor=s['band_mixed_floor'],strict_quartic_improvements=sum(v['k']<v['staged_k'] for v in accepted),integer_gains=[v['staged_k']-v['k'] for v in accepted],five_same_source_bounds=True,quartic_diagnostic_cases=diag['cases'],source_sha256=sha(Path(__file__)),source_hashes={p.name:sha(p) for p in B.iterdir() if p.suffix in ['.py','.cpp']})
assert report['positive_matching_blocks']==895 and report['remaining_positive_blocks']==149103 and report['prefix_dimension']==2*895*5632
assert F(report['prefix_floor'])==TARGET-LOSS>F(17,20)
(B/'r249-acceptance.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:v for k,v in report.items() if k not in ['accepted','source_hashes']},indent=2))
