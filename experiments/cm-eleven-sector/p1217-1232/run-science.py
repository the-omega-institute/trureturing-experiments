"""Own the original sequential computation and preserve its real terminal receipt."""
from pathlib import Path
import hashlib,json,os,resource,subprocess,sys,time
B=Path(__file__).parent
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
start=time.monotonic();steps=[]
(B/'science-handle.json').write_text(json.dumps(dict(pid=os.getpid(),command=[sys.executable,str(Path(__file__))],started_unix=time.time(),source_sha256=sha(Path(__file__))),indent=2)+'\n')
for stem in ['block-square','fourth-power']:
 source=B/('r307-'+stem+'.cpp');binary=source.with_suffix('')
 cmd=['xcrun','clang++','-O3','-std=c++17','-isysroot','/Library/Developer/CommandLineTools/SDKs/MacOSX26.5.sdk',str(source),'-o',str(binary)]
 t=time.monotonic();p=subprocess.run(cmd,capture_output=True,text=True,env=env)
 row=dict(command=cmd,exit_code=p.returncode,stdout=p.stdout,stderr=p.stderr,seconds=time.monotonic()-t,source_sha256=sha(source))
 if p.returncode==0:row['binary_sha256']=sha(binary)
 steps.append(row);(B/'native-compile.json').write_text(json.dumps(steps,indent=2)+'\n')
 if p.returncode:raise SystemExit(p.returncode)
reuse=json.loads((B/'coefficient-reuse.json').read_text())
assert reuse['producer_exit_code']==0 and sha(B/'r307-coefficients.py')==reuse['producer_sha256']
assert sha(B/'r307-coefficients.npz')==reuse['coefficient_sha256']
for stage in ['square-check','fourth-check']:
 source=B/('r307-'+stage+'.py');t=time.monotonic()
 print('Starting',stage,flush=True)
 with (B/(stage+'.stdout')).open('w') as out,(B/(stage+'.stderr')).open('w') as err:
  p=subprocess.run([sys.executable,'-u',str(source)],env=env,stdout=out,stderr=err)
 row=dict(source=source.name,source_sha256=sha(source),exit_code=p.returncode,seconds=time.monotonic()-t,stdout_sha256=sha(B/(stage+'.stdout')),stderr_sha256=sha(B/(stage+'.stderr')))
 steps.append(row)
 report=dict(status='complete' if stage=='fourth-check' and p.returncode==0 else 'running' if p.returncode==0 else 'failed',steps=steps,seconds=time.monotonic()-start,max_child_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
 (B/'science-progress.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(row),flush=True)
 if p.returncode:
  (B/'science-terminal.json').write_text(json.dumps(dict(report,exit_code=p.returncode),indent=2)+'\n');print((B/(stage+'.stderr')).read_text()[-2000:]);raise SystemExit(p.returncode)
(B/'science-terminal.json').write_text(json.dumps(dict(report,exit_code=0),indent=2)+'\n')
