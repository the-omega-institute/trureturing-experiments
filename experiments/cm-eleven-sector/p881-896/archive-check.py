"""Read back the fixed R247 archive without creating a second checkout."""
from pathlib import Path
import hashlib,json,subprocess
B=Path(__file__).parent;L=B.parent
v=json.loads((B/'archive-896-state.json').read_text());head=v['headRefOid']
manifest=json.loads((L/'r248-evidence/archive-manifest.json').read_text())
r=subprocess.run(['gh','api','repos/the-omega-institute/trureturing-experiments/git/trees/'+head+'?recursive=1'],capture_output=True,text=True);assert r.returncode==0,r.stderr
alltree=json.loads(r.stdout);assert not alltree['truncated'];root='experiments/cm-eleven-sector/p865-880/'
remote={x['path'][len(root):]:x['sha'] for x in alltree['tree'] if x['path'].startswith(root) and x['type']=='blob'}
expected=dict(manifest['files']);expected['archive-manifest.json']=hashlib.sha256((L/'r248-evidence/archive-manifest.json').read_bytes()).hexdigest()
checked=0
for name,digest in expected.items():
 candidates=[L/name,L/'r247-evidence'/name,L/'r248-evidence'/name];p=next((p for p in candidates if p.exists()),None);assert p,name
 data=p.read_bytes();assert hashlib.sha256(data).hexdigest()==digest,name
 blob=hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest();assert remote[name]==blob,name;checked+=1
assert len(remote)==checked==97
(B/'archive-original-readback.json').write_text(json.dumps(dict(status='pass',head=head,checked_original_blobs=checked,originals_unchanged=True,first_lookup_failure='notes-r247.md lives at lane root; correct exact file found, no data changed'),indent=2)+'\n')
print('97 original archived blobs verified against immutable head')
