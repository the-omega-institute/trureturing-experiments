from pathlib import Path
import hashlib,json
b=Path(__file__).parent
m=json.loads((b/'archive-manifest.json').read_text())
d=json.loads((b/'r262-fourth-metadata.json').read_text())
d['receipts']=[json.loads((b/f'r262-fourth-p{p}.json').read_text()) for p in range(961,977)]
(b/'r262-fourth-certificates.json').write_text(json.dumps(d,indent=2)+'\n')
for n,h in m['original_files'].items():assert hashlib.sha256((b/n).read_bytes()).hexdigest()==h,n
print('Every original byte restored and verified. Absolute paths and original SDK remain historical.')
