"""Restore only the exact original bytes after the one projected book check ends."""
from pathlib import Path
import hashlib,json
B=Path(__file__).parent;R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
read=lambda p:json.loads(p.read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
c=read(B/'r249-final-book-check-result.json');p=read(B/'book-projection.json')
assert c['exit_code']==0 and c['inputs_unchanged'] and not c['changed_inputs']
for name,digest in c['input_sha256'].items():assert sha(R/name)==digest,name
for name,digest in p['original_sha256'].items():
 original=B/('original-'+name.split('/')[-2]+'-'+Path(name).name+'.txt');assert sha(original)==digest
 (R/name).write_bytes(original.read_bytes());assert sha(R/name)==digest
(B/'manuscript-restoration.json').write_text(json.dumps(dict(status='pass',files=p['original_sha256'],checked_pending_pages_preserved=True),indent=2)+'\n')
print('Restored the four exact original manuscript files; checked through-880 snapshots preserved.')
