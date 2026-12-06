from pathlib import Path
import base64,hashlib,json,subprocess,time
B=Path(__file__).parent;R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
ctx=json.loads((B/'context.json').read_text());receipt=[]
def fetch(endpoint,dest,decode=False):
 t=time.monotonic()
 if (B/dest).exists():
  content=(B/dest).read_bytes();receipt.append(dict(endpoint=endpoint,reused_immutable_bytes=True,sha256=sha(B/dest)));return json.loads(content) if not decode else None
 p=subprocess.run(['gh','api',endpoint],capture_output=True)
 row=dict(endpoint=endpoint,exit_code=p.returncode,seconds=time.monotonic()-t,stderr=p.stderr.decode());receipt.append(row)
 assert p.returncode==0,row
 content=json.loads(p.stdout)
 if decode:(B/dest).write_bytes(base64.b64decode(content['content']))
 else:(B/dest).write_bytes(p.stdout)
 row['sha256']=sha(B/dest)
 return json.loads((B/dest).read_text()) if not decode else None
fixed='9cf594d150190e0c3985c3f0fa1b1817298c6b08'
for lang in ['zh','en']:
 for name in ['appendix-b-cm-five-sector.md','appendix-b-cm-endpoints.md']:
  fetch(f'repos/the-omega-institute/trureturing-books/contents/books/omega-unification/{lang}/{name}?ref={fixed}',f'predecessor-{lang}-{name}.snapshot',True)
fetch(f'repos/the-omega-institute/trureturing/contents/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json?ref={ctx["lock"]}','frozen-raw.json',True)
raw=json.loads((B/'frozen-raw.json').read_text());old=json.loads((B.parent/'r265-evidence/frozen-raw.json').read_text())
want=['D5/S3/Zeros/GRH.riemannHypothesis','D5/S3/Zeros/GRH.LFunction_eq_zero_re','D5/S3/Zeros/GRH.LFunction_ne_zero_of_half_lt_re']
assert raw==old
records=[]
for gid in want:
 def find(data):
  name=gid.rsplit('.',1)[1];key=f'ns(n0,{len(name)}:{name})';ds=[d for d in data['declarations'] if d.get('declaration_name_key')==key];assert len(ds)==1;return ds[0]
 d=find(raw);assert d['kind']=='theorem' and d==find(old),(gid,d)
 records.append(dict(gid=gid,**d))
(B/'frozen-provenance.json').write_text(json.dumps(dict(status='pass',exit_code=0,commit=ctx['lock'],raw_sha256=sha(B/'frozen-raw.json'),three_records_unchanged=True,complete_frozen_state_unchanged=True,statement_id=raw['statement_id'],declarations=records),indent=2)+'\n')
(B/'immutable-readbacks.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(dict(status='pass',lock=ctx['lock'],three_frozen_records_unchanged=True,predecessor=fixed,readbacks=len(receipt)),indent=2))
