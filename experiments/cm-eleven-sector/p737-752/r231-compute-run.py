"""Run and wait for the three exact certificate stages, retaining terminal exits."""
from pathlib import Path
import hashlib,json,os,resource,subprocess,sys,time
B=Path(__file__).parent
env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
initial=json.loads((B/'r231-initial-computation-result.json').read_text())
steps=[initial['steps'][0]]
assert steps[0]['exit_code']==0 and hashlib.sha256((B/steps[0]['source']).read_bytes()).hexdigest()==steps[0]['source_sha256']
started=time.monotonic()
for stage in ['square-check','fourth-check']:
    name='r231-'+stage+'.py'
    print('Starting', name, flush=True)
    start=time.monotonic()
    with (B/('r231-'+stage+'.log')).open('w') as out,(B/('r231-'+stage+'.stderr')).open('w') as err:
        p=subprocess.run([sys.executable,'-u',str(B/name)],env=env,stdout=out,stderr=err)
    row={'source':name,'source_sha256':hashlib.sha256((B/name).read_bytes()).hexdigest(),'exit_code':p.returncode,'seconds':time.monotonic()-start}
    steps.append(row)
    report={'status':'complete' if len(steps)==3 and all(v['exit_code']==0 for v in steps) else 'running' if p.returncode==0 else 'failed','steps':steps,'seconds':steps[0]['seconds']+time.monotonic()-started,'max_child_rss_bytes':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss}
    (B/'r231-computation-result.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(row),flush=True)
    if p.returncode:
        print((B/('r231-'+stage+'.stderr')).read_text(),flush=True)
        raise SystemExit(p.returncode)
    if stage=='square-check':
        print('Squared-row unresolved:',json.loads((B/'r231-square-certificates.json').read_text())['unresolved'],flush=True)
    if stage=='fourth-check':
        print('Fourth-power unresolved:',json.loads((B/'r231-fourth-certificates.json').read_text())['unresolved'],flush=True)
