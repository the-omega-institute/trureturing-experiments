"""Consume a real completed original run; never polls or reruns native kernels."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,os,subprocess,sys,time
B=Path(__file__).parent;sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
original=json.loads((B/'science-terminal.json').read_text())
assert original['status']=='complete' and original['exit_code']==0
native=B/'r307-fourth-certificates.json';square=B/'r307-square-certificates.json'
v=json.loads(native.read_text());q=json.loads(square.read_text())
assert v['status']=='complete' and not v['unresolved']
assert v['carriers']==list(range(1217,1233))
assert [x['carrier'] for x in q['receipts']]==v['carriers']
assert v['square_receipt_sha256']==sha(square)
assert v['target']==str(F(2057305236341,409600000000))
assert v['crossing_debit']==str(F(1435648021,344064000))
steps=[]
commands=[['paired-row-certificate.py',native.name,'paired-row.json'],
          ['weighted-paired-certificate.py',native.name,'weighted-paired.json'],
          ['affine-weight-certificate.py',native.name,'weighted-paired.json','affine-weight.json'],
          ['audit-native-affine.py',native.name,'affine-weight.json','affine-weight-audit.json']]
for args in commands:
 cmd=[sys.executable,*[str(B/p) for p in args]];t=time.monotonic()
 p=subprocess.run(cmd,capture_output=True,text=True,env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1'))
 stem=Path(args[0]).stem;(B/(stem+'.stdout')).write_text(p.stdout);(B/(stem+'.stderr')).write_text(p.stderr)
 row=dict(command=cmd,exit_code=p.returncode,source_sha256=sha(B/args[0]),seconds=time.monotonic()-t);steps.append(row)
 print(json.dumps(row),flush=True)
 if p.returncode:print(p.stdout[-2000:],p.stderr[-2000:]);raise SystemExit(p.returncode)
affine=json.loads((B/'affine-weight.json').read_text());weighted=json.loads((B/'weighted-paired.json').read_text());paired=json.loads((B/'paired-row.json').read_text())
assert F(affine['band_floor'])>=F(weighted['band_floor'])>=F(paired['paired_band_floor'])>=F(v['band_floor'])
rows=[]
for x,w,a in zip(v['receipts'],weighted['receipts'],affine['receipts']):
 assert x['carrier']==w['carrier']==a['carrier']
 assert x['native_exit_code']==0 and x['target_rows_checked']==5632
 assert F(x['matching_lower'])>F(v['target'])
 rows.append(dict(carrier=x['carrier'],Gamma_lower=x['Gamma_lower'],original_norm_upper=x['norm_upper'],
                  original_k=x['unweighted_quartic_k'],unit_paired_k=w['unit_paired_k'],weighted_paired_k=w['weighted_paired_k'],
                  affine_k=a['affine_k'],affine_floor=a['floor']))
report=dict(status='pass',steps=steps,carriers=rows,complete_rows=90112,
 first_square_independent_samples=sum(x['independent_square_entries'] for x in q['receipts']),
 fourth_independent_samples=sum(x['independent_fourth_entries'] for x in v['receipts']),
 original_band_floor=v['band_floor'],original_minimum=v['minimum_carrier'],
 unit_paired_band_floor=paired['paired_band_floor'],unit_paired_minimum=paired['paired_minimum_carrier'],
 weighted_paired_band_floor=weighted['band_floor'],weighted_paired_minimum=weighted['minimum_carrier'],
 affine_band_floor=affine['band_floor'],affine_minimum=affine['minimum_carrier'],
 upper_triangle_entries_generated=len(rows)*5632*5633//2,
 affine_gain_over_weighted=affine['band_improvement'],
 maximum_affine_weight_bits=max(x['maximum_weight_bits'] for x in affine['receipts']),
 maximum_affine_action_bits=max(x['maximum_action_bits'] for x in affine['receipts']),
 prospective_original_pairs=1231,prospective_interval_conclusions=104,
 historical_pairs_preserved=1215,historical_conclusions_preserved=102,
 target=v['target'],crossing_debit=v['crossing_debit'],coefficient_error=v['coefficient_error'],
 no_new_native_action_for_affine=True,Lean_verified=False,independent_full_native_replay=False)
(B/'acceptance.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:z for k,z in report.items() if k not in ['steps','carriers']},indent=2))
