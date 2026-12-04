"""Resume only failed/dependent numerical stages after correcting the native carrier-admission ranges."""
from pathlib import Path
import hashlib,json,os,resource,subprocess,sys,time
B=Path(__file__).parent
env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
compiled=json.loads((B/'r204-native-compile.json').read_text())
assert len(compiled)==2 and all(v['exit_code']==0 and not v['stderr'] for v in compiled)
for v in compiled:assert hashlib.sha256(Path(v['command'][-1]).read_bytes()).hexdigest()==v['binary_sha256']
old=json.loads((B/'r204-first-computation-result.json').read_text())
assert old['status']=='failed' and old['steps'][0]['exit_code']==0 and old['steps'][1]['exit_code']!=0
steps=[old['steps'][0]]
assert hashlib.sha256((B/steps[0]['source']).read_bytes()).hexdigest()==steps[0]['source_sha256']
assert (B/'r204-coefficients.npz').exists()
started=time.monotonic()
for stage in ['square-check','fourth-check']:
    name='r204-'+stage+'.py';print('Starting',name,flush=True);start=time.monotonic()
    with (B/('r204-'+stage+'.log')).open('w') as out,(B/('r204-'+stage+'.stderr')).open('w') as err:
        p=subprocess.run([sys.executable,'-u',str(B/name)],env=env,stdout=out,stderr=err)
    row={'source':name,'source_sha256':hashlib.sha256((B/name).read_bytes()).hexdigest(),'exit_code':p.returncode,'seconds':time.monotonic()-start};steps.append(row)
    report={'status':'complete' if len(steps)==3 and all(v['exit_code']==0 for v in steps) else 'running' if p.returncode==0 else 'failed','steps':steps,'seconds':time.monotonic()-started,'max_child_rss_bytes':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,'resumed_after':'r204-first-computation-result.json','resume_source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (B/'r204-computation-result.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(row),flush=True)
    if p.returncode:print((B/('r204-'+stage+'.stderr')).read_text(),flush=True);raise SystemExit(p.returncode)
    suffix='square' if stage=='square-check' else 'fourth'
    print(suffix+' unresolved:',json.loads((B/('r204-'+suffix+'-certificates.json')).read_text())['unresolved'],flush=True)
