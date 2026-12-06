"""Run the unchanged scientific kernels and preserve native terminal results."""
from pathlib import Path
import hashlib,json,os,resource,subprocess,sys,time
B=Path(__file__).parent;sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
compiled=[]
for stem in ['block-square','fourth-power']:
 source=B/('r282-'+stem+'.cpp');binary=source.with_suffix('')
 cmd=['xcrun','clang++','-O3','-std=c++17','-isysroot','/Library/Developer/CommandLineTools/SDKs/MacOSX26.5.sdk',str(source),'-o',str(binary)]
 start=time.monotonic();p=subprocess.run(cmd,capture_output=True,text=True,env=env)
 row=dict(command=cmd,exit_code=p.returncode,stdout=p.stdout,stderr=p.stderr,seconds=time.monotonic()-start,source_sha256=sha(source))
 if p.returncode==0:row['binary_sha256']=sha(binary)
 compiled.append(row);(B/'r282-native-compile.json').write_text(json.dumps(compiled,indent=2)+'\n')
 assert p.returncode==0 and not p.stderr,row
assert sha(B/'r282-coefficients.npz')=='f1040504faa3d5744479ab4d096d0d710b3274b8643fb21012a6acc069e8f869'
previous=json.loads((B/'failed-dispatch-r282-computation-result.json').read_text())
steps=[previous['steps'][0]];started=time.monotonic()
for stage in ['square-check','fourth-check']:
 name='r282-'+stage+'.py';print('Starting',name,flush=True);start=time.monotonic()
 with (B/('r282-'+stage+'.log')).open('w') as out,(B/('r282-'+stage+'.stderr')).open('w') as err:
  p=subprocess.run([sys.executable,'-u',str(B/name)],env=env,stdout=out,stderr=err)
 row=dict(source=name,source_sha256=sha(B/name),exit_code=p.returncode,seconds=time.monotonic()-start)
 steps.append(row)
 report=dict(status='complete' if len(steps)==3 and all(v['exit_code']==0 for v in steps) else 'running' if p.returncode==0 else 'failed',steps=steps,seconds=time.monotonic()-started,max_child_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
 (B/'r282-computation-result.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(row),flush=True)
 if p.returncode:print((B/('r282-'+stage+'.stderr')).read_text(),flush=True);raise SystemExit(p.returncode)
