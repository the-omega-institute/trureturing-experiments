"""Verify the actual cited archive subtree after normal concurrent landing."""
from pathlib import Path
import hashlib,json,subprocess
B=Path(__file__).parent;L=B.parent
v=json.loads((B/'archive-landed-state.json').read_text());assert v['state']=='MERGED';merge=v['mergeCommit']['oid']
manifest=json.loads((L/'r248-evidence/archive-manifest.json').read_text());expected=dict(manifest['files']);expected['archive-manifest.json']=hashlib.sha256((L/'r248-evidence/archive-manifest.json').read_bytes()).hexdigest()
path='experiments/cm-eleven-sector/p865-880'
r=subprocess.run(['gh','api',f'repos/the-omega-institute/trureturing-experiments/contents/{path}?ref={merge}'],capture_output=True,text=True);assert r.returncode==0,r.stderr
remote={x['name']:x['sha'] for x in json.loads(r.stdout) if x['type']=='file'}
assert sorted(remote)==sorted(expected)
for name,digest in expected.items():
 p=next(p for p in [L/name,L/'r247-evidence'/name,L/'r248-evidence'/name] if p.exists());data=p.read_bytes();assert hashlib.sha256(data).hexdigest()==digest
 blob=hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest();assert remote[name]==blob,name
assert len(remote)==97
report=dict(status='pass',merge=merge,head=v['headRefOid'],matched_original_blobs=97,all_cited_archive_paths_preserved=True,whole_tree_identity_not_required='Landing includes concurrent unrelated archive changes; only the actual cited 97-file subtree has this preservation contract.')
(B/'archive-content-landing.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
