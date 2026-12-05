"""Resume only affected scientific stages after a diagnosed native input-range error."""
from pathlib import Path
import hashlib,json,os,resource,subprocess,sys,time
import numpy as np
B=Path(__file__).parent
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
old=json.loads((B/'first-attempt/r239-computation-result.json').read_text())
assert old['status']=='failed' and old['steps'][0]['exit_code']==0 and old['steps'][1]['exit_code']==1
steps=[old['steps'][0]]
assert sha(B/steps[0]['source'])==steps[0]['source_sha256']
coefficient_digest=sha(B/'r239-coefficients.npz');a=np.load(B/'r239-coefficients.npz')
assert a['carriers'].tolist()==list(range(801,817)) and a['qr'].shape==a['qi'].shape==(16,11,11,512)
compiled=json.loads((B/'first-attempt/r239-native-compile.json').read_text())
assert sha(B/'r239-fourth-power')==compiled[1]['binary_sha256'] and sha(B/'r239-fourth-power.cpp')==compiled[1]['source_sha256']
command=compiled[0]['command'];start=time.monotonic();v=subprocess.run(command,capture_output=True,text=True,env=env)
row=dict(command=command,exit_code=v.returncode,stdout=v.stdout,stderr=v.stderr,seconds=time.monotonic()-start,source_sha256=sha(B/'r239-block-square.cpp'))
if v.returncode==0:row['binary_sha256']=sha(B/'r239-block-square')
compiled[0]=row;(B/'r239-native-compile.json').write_text(json.dumps(compiled,indent=2)+'\n')
assert v.returncode==0 and not v.stderr,row
started=time.monotonic()
for stage in ['square-check','fourth-check']:
 name='r239-'+stage+'.py';print('Starting',name,flush=True);start=time.monotonic()
 with (B/('r239-'+stage+'.log')).open('w') as out,(B/('r239-'+stage+'.stderr')).open('w') as err:
  p=subprocess.run([sys.executable,'-u',str(B/name)],env=env,stdout=out,stderr=err)
 row=dict(source=name,source_sha256=sha(B/name),exit_code=p.returncode,seconds=time.monotonic()-start);steps.append(row)
 report=dict(status='complete' if len(steps)==3 and all(v['exit_code']==0 for v in steps) else 'running' if p.returncode==0 else 'failed',steps=steps,seconds=time.monotonic()-started+steps[0]['seconds'],max_child_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,coefficient_array_reused=True,coefficient_sha256=coefficient_digest,first_failure='first-attempt/r239-computation-result.json')
 (B/'r239-computation-result.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(row),flush=True)
 if p.returncode:print((B/('r239-'+stage+'.stderr')).read_text(),flush=True);raise SystemExit(p.returncode)
 print('unresolved:',json.loads((B/('r239-'+stage.replace('-check','-certificates')+'.json')).read_text())['unresolved'],flush=True)
assert sha(B/'r239-coefficients.npz')==coefficient_digest
