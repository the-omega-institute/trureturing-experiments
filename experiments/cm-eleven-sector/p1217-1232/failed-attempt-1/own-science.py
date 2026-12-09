"""Join this round's original producers once and retain their actual exit results."""
from pathlib import Path
import hashlib,json,os,resource,subprocess,sys,time
B=Path(__file__).parent
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
start=time.monotonic();steps=[]
(B/'owner-handle.json').write_text(json.dumps(dict(pid=os.getpid(),started_unix=time.time(),command=[sys.executable,str(Path(__file__))]),indent=2)+'\n')
for name in ['run-science.py','postprocess-science.py']:
 pth=B/name;before=sha(pth);t=time.monotonic()
 with (B/(pth.stem+'.stdout')).open('w') as out,(B/(pth.stem+'.stderr')).open('w') as err:
  p=subprocess.run([sys.executable,'-u',str(pth)],stdout=out,stderr=err,env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1'))
 steps.append(dict(source=name,sha256=before,source_unchanged=sha(pth)==before,exit_code=p.returncode,seconds=time.monotonic()-t,stdout_sha256=sha(B/(pth.stem+'.stdout')),stderr_sha256=sha(B/(pth.stem+'.stderr'))))
 print(json.dumps(steps[-1]),flush=True)
 report=dict(status='complete' if name=='postprocess-science.py' and not p.returncode else 'failed' if p.returncode else 'running',steps=steps,exit_code=p.returncode,seconds=time.monotonic()-start,max_child_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
 (B/'all-science-terminal.json').write_text(json.dumps(report,indent=2)+'\n')
 if p.returncode:raise SystemExit(p.returncode)
print('Original science and postprocessing completed',flush=True)
