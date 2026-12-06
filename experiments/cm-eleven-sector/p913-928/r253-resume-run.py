"""Resume after the old range guard rejected untouched new input; preserve original failure."""
from pathlib import Path
import hashlib,json,os,resource,subprocess,sys,time
B=Path(__file__).parent
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
failed=json.loads((B/'attempt1-r253-computation-result.json').read_text())
assert failed['status']=='failed' and [v['exit_code'] for v in failed['steps']]==[0,1]
assert not (B/'attempt1-r253-block-square.stdout').read_bytes()
assert not (B/'attempt1-r253-block-square.stderr').read_bytes()
steps=failed['steps'][:1]
coefficient_sha=sha(B/'r253-coefficients.npz')
compiled=json.loads((B/'attempt1-r253-native-compile.json').read_text())
source=B/'r253-block-square.cpp';binary=source.with_suffix('')
command=['xcrun','clang++','-O3','-std=c++17','-isysroot','/Library/Developer/CommandLineTools/SDKs/MacOSX26.5.sdk',str(source),'-o',str(binary)]
start=time.monotonic();v=subprocess.run(command,capture_output=True,text=True,env=env)
compiled[0]=dict(command=command,exit_code=v.returncode,stdout=v.stdout,stderr=v.stderr,seconds=time.monotonic()-start,source_sha256=sha(source))
assert v.returncode==0 and not v.stderr
compiled[0]['binary_sha256']=sha(binary)
(B/'r253-native-compile.json').write_text(json.dumps(compiled,indent=2)+'\n')
started=time.monotonic()
for stage in ['square-check','fourth-check']:
 name='r253-'+stage+'.py';print('Resuming',name,flush=True);start=time.monotonic()
 with (B/('r253-'+stage+'.log')).open('w') as out,(B/('r253-'+stage+'.stderr')).open('w') as err:
  p=subprocess.run([sys.executable,'-u',str(B/name)],env=env,stdout=out,stderr=err)
 row={'source':name,'source_sha256':sha(B/name),'exit_code':p.returncode,'seconds':time.monotonic()-start};steps.append(row)
 report=dict(status='complete' if len(steps)==3 and all(v['exit_code']==0 for v in steps) else 'running' if p.returncode==0 else 'failed',steps=steps,seconds=time.monotonic()-started,max_child_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,first_failure='attempt1-r253-computation-result.json',resumed_coefficient_sha256=coefficient_sha)
 (B/'r253-computation-result.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(row),flush=True)
 assert sha(B/'r253-coefficients.npz')==coefficient_sha
 if p.returncode:print((B/('r253-'+stage+'.stderr')).read_text(),flush=True);raise SystemExit(p.returncode)
 print('unresolved:',json.loads((B/('r253-'+stage.replace('-check','-certificates')+'.json')).read_text())['unresolved'],flush=True)
