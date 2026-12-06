"""Enumerate complete residue rows, then independently check max/both endpoints by convolution."""
from pathlib import Path
import hashlib,importlib.util,json,os,struct,subprocess,time
import numpy as np
B=Path(__file__).parent
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
spec=importlib.util.spec_from_file_location('direct',B/'review-direct-row.py')
direct=importlib.util.module_from_spec(spec);spec.loader.exec_module(direct)
start=time.monotonic();path=B/'r245-coefficients.npz';initial=sha(path);a=np.load(path)
carriers=a['carriers'].tolist();assert carriers==list(range(849,865))
payload=bytearray(struct.pack('<qq',16,512))
for ix,p in enumerate(carriers):
 payload.extend(struct.pack('<q',p));payload.extend(a['qr'][ix].astype('<i8').tobytes());payload.extend(a['qi'][ix].astype('<i8').tobytes())
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
r=subprocess.run([str(B/'r245-residue-rows')],input=payload,capture_output=True,env=env)
(B/'r245-residue-rows.stdout').write_bytes(r.stdout);(B/'r245-residue-rows.stderr').write_bytes(r.stderr)
assert r.returncode==0 and not r.stderr,(r.returncode,r.stderr)
rows=[json.loads(v) for v in r.stdout.splitlines()];assert [v['carrier'] for v in rows]==carriers
for ix,v in enumerate(rows):
 totals=v['rows'];assert len(totals)==5632 and min(totals)>=0
 H=max(totals);assert H==int(v['twice_residue_row_upper'])<3*5632*2**28<2**63
 maximum=totals.index(H);selected=sorted(set([0,5631,maximum]));checks=[]
 for row in selected:
  actual=direct.verify_row(a['qr'][ix],a['qi'][ix],row)
  assert actual==totals[row],(v['carrier'],row,actual,totals[row])
  checks.append({'row':row,'twice_residue_sum':actual})
 v.update(maximizing_row=maximum,direct_rows=checks)
 print(json.dumps({k:w for k,w in v.items() if k!='rows'}),flush=True)
assert sha(path)==initial
report={'status':'pass','native_exit_code':r.returncode,'receipts':rows,'complete_rows':16*5632,'direct_complete_rows':sum(len(v['direct_rows']) for v in rows),'direct_scalar_entries':sum(len(v['direct_rows'])*5632 for v in rows),'coefficient_sha256':initial,'source_sha256':{p.name:sha(p) for p in [Path(__file__),B/'r245-residue-rows.cpp',B/'review-direct-row.py']},'seconds':time.monotonic()-start,'independent_full_audit':False}
(B/'r245-residue-certificates.json').write_text(json.dumps(report,indent=2)+'\n')
print('All complete residual rows and direct max/both-endpoint rows passed.',flush=True)
