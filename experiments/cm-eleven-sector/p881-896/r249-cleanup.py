"""Retire owned regenerable numerical carriers only after scientific acceptance."""
from pathlib import Path
import hashlib,json,subprocess
B=Path(__file__).parent
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
a=json.loads((B/'r249-acceptance.json').read_text());run=json.loads((B/'r249-computation-result.json').read_text());direct=json.loads((B/'r249-direct-residue.json').read_text())
assert a['status']==direct['status']=='pass' and run['status']=='complete' and all(v['exit_code']==0 for v in run['steps'])
assert not list(B.glob('r249-rounded-square-*.bin'))
# Drivers publish final states only after their subprocesses have ended.
processes=subprocess.check_output(['ps','-axo','pid,command'],text=True)
for name in ['r249-fourth-power','r249-block-square']:
 for line in processes.splitlines():
  command=line.strip().split(' ',1)[-1]
  assert not command.startswith(str(B/name)+' ') and command!=str(B/name),(name,line)
removed=[]
for name in ['r249-coefficients.npz','r249-block-square','r249-fourth-power']:
 p=B/name;assert p.exists();removed.append(dict(name=name,bytes=p.stat().st_size,sha256=sha(p)));p.unlink();assert not p.exists()
assert not (B/'__pycache__').exists()
report=dict(status='pass',removed=removed,rounded_matrices_already_removed=True,source_receipts_preserved=True,physical_release_not_inferred_from_apparent_size=True)
(B/'r249-cleanup.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
