"""Resume only stages affected by the exact carrier-admission error; keep original evidence."""
from pathlib import Path
import hashlib,json,os,resource,subprocess,sys,time
import numpy as np
B=Path(__file__).parent
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
original=json.loads((B/'initial-failure-r247-computation-result.json').read_text())
step=original['steps'][0];assert step['exit_code']==0 and sha(B/step['source'])==step['source_sha256']
a=np.load(B/'r247-coefficients.npz');assert a['carriers'].tolist()==list(range(865,881))
steps=[step];started=time.monotonic()
source=B/'r247-block-square.cpp';binary=source.with_suffix('')
command=['xcrun','clang++','-O3','-std=c++17','-isysroot','/Library/Developer/CommandLineTools/SDKs/MacOSX26.5.sdk',str(source),'-o',str(binary)]
r=subprocess.run(command,capture_output=True,text=True,env=env)
row=dict(command=command,exit_code=r.returncode,stdout=r.stdout,stderr=r.stderr,source_sha256=sha(source))
assert r.returncode==0 and not r.stderr,row
row['binary_sha256']=sha(binary)
compile_records=json.loads((B/'r247-native-compile.json').read_text());compile_records[0]=row
(B/'r247-native-compile.json').write_text(json.dumps(compile_records,indent=2)+'\n')
for stage in ['square-check','fourth-check']:
 name='r247-'+stage+'.py';print('Starting corrected',name,flush=True);start=time.monotonic()
 with (B/('r247-'+stage+'.log')).open('w') as out,(B/('r247-'+stage+'.stderr')).open('w') as err:
  r=subprocess.run([sys.executable,'-u',str(B/name)],env=env,stdout=out,stderr=err)
 steps.append(dict(source=name,source_sha256=sha(B/name),exit_code=r.returncode,seconds=time.monotonic()-start))
 report=dict(status='complete' if len(steps)==3 and all(v['exit_code']==0 for v in steps) else 'running' if r.returncode==0 else 'failed',steps=steps,seconds=time.monotonic()-started,max_child_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,initial_failure_preserved=True,coefficients_reused=True)
 (B/'r247-computation-result.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(steps[-1]),flush=True)
 if r.returncode:print((B/('r247-'+stage+'.stderr')).read_text(),flush=True);raise SystemExit(r.returncode)
 print('unresolved:',json.loads((B/('r247-'+stage.replace('-check','-certificates')+'.json')).read_text())['unresolved'],flush=True)
