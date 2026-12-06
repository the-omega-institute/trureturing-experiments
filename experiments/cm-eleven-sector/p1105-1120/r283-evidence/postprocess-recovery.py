"""Reconcile the recovered full native batch without rerunning any matrix action."""
from pathlib import Path
import hashlib,json,subprocess,sys,time
B=Path(__file__).parent;E=B.parent/'r282-evidence';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
t=json.loads((B/'native-resume-terminal.json').read_text());assert t['exit_code']==0 and t['old_receipts_unchanged']
assert t['resumed_carriers']==list(range(1116,1121)) and t['old_carriers_reused']==list(range(1105,1116))
assert t['runner_source_sha256']==sha(B/'resume-native.py') and t['recovery_source_sha256']==sha(B/'recovered-fourth-check.py')
for name in ['stdout','stderr']:assert t[name+'_sha256']==sha(B/('native-resume.'+name))
fo=B/'recovered-fourth-certificates.json';native=json.loads(fo.read_text());assert native['status']=='complete' and not native['unresolved']
assert [v['carrier'] for v in native['receipts']]==list(range(1105,1121))
steps=[]
for name,out in [('paired-row-certificate.py','recovered-paired-row.json'),('weighted-paired-certificate.py','recovered-weighted-paired.json')]:
 cmd=[sys.executable,str(E/name),str(fo),str(B/out)];start=time.monotonic();p=subprocess.run(cmd,capture_output=True,text=True)
 steps.append(dict(command=cmd,exit_code=p.returncode,source_sha256=sha(E/name),seconds=time.monotonic()-start,stdout=p.stdout,stderr=p.stderr))
 assert p.returncode==0,(name,p.stderr)
source=(E/'reconcile-certificates.py').read_text()
source=source.replace("B=Path(__file__).parent;R=B/'book-snapshot'",f"B=Path({str(E)!r});R=B/'book-snapshot'")
source=source.replace("read=lambda n:json.loads((B/n).read_text())",f"RECOVERY=Path({str(B)!r})\nRECOVERED={{'r282-fourth-certificates.json':'recovered-fourth-certificates.json','paired-row.json':'recovered-paired-row.json','weighted-paired.json':'recovered-weighted-paired.json'}}\nread=lambda n:json.loads(((RECOVERY/RECOVERED[n]) if n in RECOVERED else (B/n)).read_text())")
source=source.replace("assert sq['status']==fo['status']==run['status']=='complete'", "assert sq['status']==fo['status']=='complete' and run['status']=='running'\nassert json.loads((RECOVERY/'native-resume-terminal.json').read_text())['exit_code']==0")
source=source.replace("assert len(run['steps'])==3", "assert len(run['steps'])==2 # Original interrupted runner had no whole-batch terminal receipt.")
source=source.replace("sha(B/'r282-fourth-certificates.json')", "sha(RECOVERY/'recovered-fourth-certificates.json')")
source=source.replace("(B/'acceptance.json').write_text", "(RECOVERY/'recovered-acceptance.json').write_text")
reconcile=B/'reconcile-recovery.py';reconcile.write_text(source)
cmd=[sys.executable,str(reconcile)];start=time.monotonic();p=subprocess.run(cmd,capture_output=True,text=True)
steps.append(dict(command=cmd,exit_code=p.returncode,source_sha256=sha(reconcile),seconds=time.monotonic()-start,stdout=p.stdout,stderr=p.stderr))
(B/'recovery-postprocessing-terminal.json').write_text(json.dumps(steps,indent=2)+'\n');assert p.returncode==0,p.stderr
# Preserve a distinct recovery receipt; never hand-fill the original failed or
# missing R282 terminal records as success.
a=json.loads((B/'recovered-acceptance.json').read_text())
report=dict(status='pass',original_whole_runner_exit='unavailable; not claimed successful',original_completed_stages_reused=['coefficient generation','all sixteen first-square checks','eleven complete fourth-power carriers'],resumed_native_exit=0,resumed_carriers=t['resumed_carriers'],complete_native_carriers=list(range(1105,1121)),prior_pairs_preserved=a['prior_pairs_preserved'],prepared_pairs=a['prepared_pairs'],prior_conclusions_preserved=a['prior_conclusions_preserved'],prepared_conclusions=a['prepared_conclusions'],original_band_floor=a['original_band_floor'],weighted_band_floor=a['weighted_band_floor'],prefix_floor=a['prefix_floor'],source_sha256=sha(Path(__file__)),Lean_verified=False,independent_full_native_replay=False,published_new_endpoints=False)
(B/'recovery-guard.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
