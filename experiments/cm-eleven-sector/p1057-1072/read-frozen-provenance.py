"""Read fixed dev and lock frozen records through the existing authenticated gh API."""
from pathlib import Path
import subprocess,json,hashlib,concurrent.futures,re
B=Path(__file__).parent
sha=lambda x:hashlib.sha256(x).hexdigest()
run=lambda *cmd:subprocess.check_output(cmd)
c=json.loads((B/'context.json').read_text())
dev=run('gh','api','repos/the-omega-institute/trureturing/commits/dev','--jq','.sha').decode().strip()
mods=['D5/S3/Zeros/GRH','D5/S3/Weil/ProjectiveRayleigh/ScaledComplexQuadraticRowBound']
refs={'current':dev,'lock':c['lock']}
previous=json.loads((B.parent/'r274-evidence/frozen-provenance.json').read_text())
wanted={'riemannHypothesis','LFunction_eq_zero_re','LFunction_ne_zero_of_half_lt_re','norm_complex_quadratic_le_scaled_rows'}

def fetch(job):
 tag,ref,mod=job
 data=run('gh','api',f'repos/the-omega-institute/trureturing/contents/Golden/Frozen/state/{mod}.lean.json?ref={ref}','-H','Accept: application/vnd.github.raw+json')
 name=tag+'-'+mod.split('/')[-1]+'.lean.json';(B/name).write_bytes(data)
 obj=json.loads(data);assert obj['declarations']
 return tag,mod,name,data,obj

rows=[];records={}
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
 for tag,mod,name,data,obj in pool.map(fetch,[(t,r,m) for t,r in refs.items() for m in mods]):
  before=(B.parent/'r274-evidence'/('current-'+mod.split('/')[-1]+'.lean.json')).read_bytes()
  assert data==before,mod
  rows.append(dict(saved_as=name,sha256=sha(data),previous_frozen_state_unchanged=True,ref=refs[tag]))
  for d in obj['declarations']:
   key=d['declaration_name_key'];name_match=re.search(r',\d+:([^(),]+)\)$',key);assert name_match,key
   n=name_match[1]
   if n not in wanted:continue
   gid=mod+'.'+n;assert d['kind']=='theorem'
   prior=previous['records'][gid];assert prior['statement_id']==obj['statement_id'] and prior['kind']==d['kind']
   if 'axioms' in prior:assert prior['axioms']==d['axioms']
   records[gid]=dict(prior,declaration_name_key=key)
assert len(records)==4
report=dict(status='pass',lock=c['lock'],current_dev=dev,records=records,readbacks=rows,source_sha256=sha(Path(__file__).read_bytes()))
(B/'frozen-provenance.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(dict(status='pass',lock=c['lock'],current_dev=dev,frozen_theorems=len(records),readbacks=len(rows)),indent=2))
