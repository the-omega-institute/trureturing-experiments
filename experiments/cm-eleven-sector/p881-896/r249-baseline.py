"""Reconcile all original pairs and interval floors before new scientific results."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,re,subprocess
B=Path(__file__).parent;L=B.parent;R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
read=lambda p:json.loads(p.read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
old=read(L/'r247-evidence/r247-baseline-endpoints.json');last=read(L/'r247-evidence/r247-acceptance.json');guard=read(L/'r248-evidence/r248-publication-guard.json')
assert old['status']==last['status']==guard['status']=='pass'
full={int(p):{k:v[k] for k in ['Gamma_lower','norm_upper','matching_lower']} for p,v in old['original_endpoint_rows'].items()}
for v in last['accepted']:
 assert v['carrier'] not in full
 full[v['carrier']]={k:v[k] for k in ['Gamma_lower','norm_upper','matching_lower']}
assert sorted(full)==list(range(2,881))
head='eec0f25e524f2bbd7e266602bb969f4bd36024c7';snapshot=B/'predecessor-publication';snapshot.mkdir(exist_ok=True)
def endpoints(s):
 out={}
 for line in s.splitlines():
  if not line.startswith('|'):continue
  c=[v.strip().strip('$') for v in line.strip('|').split('|')]
  if len(c)!=6:continue
  for i in [0,3]:
   if c[i].isdigit():
    p=int(c[i]);assert p not in out
    out[p]=dict(Gamma_lower=c[i+1],norm_upper=c[i+2],matching_lower=str(F(c[i+1])/2-F(c[i+2])))
 return out
pattern=r'^\| \$([0-9]+)\\le p\\le([0-9]+)\$ \| \$([0-9]+)\$ \| \$\(([0-9]+),([0-9]+)\)\$ \| \$([0-9]+/[0-9]+)\$ \| \$([0-9]+/[0-9]+)>([0-9]+(?:/[0-9]+)?)\$ \|$'
loss=F(1435648021,344064000);subbands=None;copies={};current={}
for rel,digest in guard['files'].items():
 v=subprocess.run(['git','show',head+':'+rel],cwd=R,capture_output=True);assert v.returncode==0,v.stderr
 assert hashlib.sha256(v.stdout).hexdigest()==digest,rel
 p=snapshot/(rel.split('/')[-2]+'-'+Path(rel).name+'.txt');p.write_bytes(v.stdout);copies[str(p.relative_to(B))]=sha(p)
 q=B/('original-'+rel.split('/')[-2]+'-'+Path(rel).name+'.txt');q.write_bytes((R/rel).read_bytes());current[rel]=sha(q)
 s=v.stdout.decode();assert len(s.splitlines())<=1000
 if 'endpoints' in rel:
  assert endpoints(s)==full
  local=endpoints(q.read_text());assert sorted(local)==list(range(2,801))
  assert all(full[k]==v for k,v in local.items())
 else:
  rows=re.findall(pattern,s,re.M);assert len(rows)==60,len(rows)
  for lo,hi,p,bb,rr,matching,mixed,display in rows:
   assert min((F(v['matching_lower']),q) for q,v in full.items() if int(lo)<=q<=int(hi))==(F(matching),int(p))
   assert F(matching)-loss==F(mixed)>F(display)
  if subbands is None:subbands=rows
  else:assert rows==subbands
assert min((F(v['matching_lower']),p) for p,v in full.items())==(F(2057305236341,409600000000),3)
report=dict(status='pass',original_endpoint_rows=full,positive_carriers=len(full),all_prior_subbands_checked=len(subbands),all_prior_subbands=subbands,manuscript_positive_carriers=799,predecessor_head=head,predecessor_landed=False,source_sha256=current,predecessor_publication_sha256=copies,inherited_receipt_sha256={str(p):sha(p) for p in [L/'r247-evidence/r247-baseline-endpoints.json',L/'r247-evidence/r247-acceptance.json',L/'r248-evidence/r248-publication-guard.json']})
(B/'r249-baseline-endpoints.json').write_text(json.dumps(report,indent=2)+'\n')
anchor=read(L/'r248-evidence/frozen-SOTA-anchor.json');assert sha(R/'trureturing.lock.json')==anchor['lock_sha256']
for p,digest in anchor['SOTA']['files'].items():assert sha(Path(p))==digest,p
for p,v in anchor['additional_reuse'].items():assert sha(Path(p))==v['sha256'],p
assert sha(Path(anchor['raw_source']))==anchor['raw_sha256']
(B/'frozen-SOTA-anchor.json').write_text(json.dumps(anchor,indent=2)+'\n')
# Project the fixed pending four pages only for the scoped production check.
for rel in current:
 p=snapshot/(rel.split('/')[-2]+'-'+Path(rel).name+'.txt');(R/rel).write_bytes(p.read_bytes())
(B/'book-projection.json').write_text(json.dumps(dict(files=list(current),original_sha256=current,initial_head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=R,text=True).strip(),restoration_required=True),indent=2)+'\n')
print('879 predecessor pairs and 60 interval-specific conclusions preserved; pending through-880 pages projected for one book check.')
