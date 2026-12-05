"""Preserve exact pending publication bytes, all predecessor endpoints and SOTA/frozen sources."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,re,subprocess
B=Path(__file__).parent;L=B.parent;R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
read=lambda p:json.loads(p.read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
old=read(L/'r245-evidence/r245-baseline-endpoints.json');last=read(L/'r245-evidence/r245-acceptance.json');guard=read(L/'r246-evidence/r246-publication-guard.json')
assert old['status']==last['status']==guard['status']=='pass'
full={int(p):{k:v[k] for k in ['Gamma_lower','norm_upper','matching_lower']} for p,v in old['original_endpoint_rows'].items()}
for v in last['accepted']:
 assert v['carrier'] not in full
 full[v['carrier']]={k:v[k] for k in ['Gamma_lower','norm_upper','matching_lower']}
assert sorted(full)==list(range(2,865))
head='115b5b619d41f22d391b8a2525f78ced2019a282';snapshot=B/'predecessor-publication';snapshot.mkdir(exist_ok=True)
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
 v=subprocess.run(['gh','api',f'repos/the-omega-institute/trureturing-books/contents/{rel}?ref={head}','-H','Accept: application/vnd.github.raw+json'],capture_output=True)
 assert v.returncode==0,v.stderr
 assert hashlib.sha256(v.stdout).hexdigest()==digest,rel
 p=snapshot/(rel.split('/')[-2]+'-'+Path(rel).name+'.txt');p.write_bytes(v.stdout);copies[str(p.relative_to(B))]=sha(p)
 s=v.stdout.decode();assert len(s.splitlines())<=1000
 current[rel]=sha(B/('original-'+rel.split('/')[-2]+'-'+Path(rel).name+'.txt'))
 if 'endpoints' in rel:
  assert endpoints(s)==full
  local=endpoints((B/('original-'+rel.split('/')[-2]+'-'+Path(rel).name+'.txt')).read_text());assert sorted(local)==list(range(2,801))
  assert all(full[k]==v for k,v in local.items())
 else:
  rows=re.findall(pattern,s,re.M);assert len(rows)==58
  for lo,hi,p,bb,rr,matching,mixed,display in rows:
   assert min((F(v['matching_lower']),q) for q,v in full.items() if int(lo)<=q<=int(hi))==(F(matching),int(p))
   assert F(matching)-loss==F(mixed)>F(display)
  if subbands is None:subbands=rows
  else:assert rows==subbands
assert min((F(v['matching_lower']),p) for p,v in full.items())==(F(2057305236341,409600000000),3)
report=dict(status='pass',original_endpoint_rows=full,positive_carriers=len(full),all_prior_subbands_checked=len(subbands),all_prior_subbands=subbands,manuscript_positive_carriers=799,predecessor_head=head,predecessor_landed=False,source_sha256=current,predecessor_publication_sha256=copies,inherited_receipt_sha256={str(p):sha(p) for p in [L/'r245-evidence/r245-baseline-endpoints.json',L/'r245-evidence/r245-acceptance.json',L/'r246-evidence/r246-publication-guard.json']})
(B/'r247-baseline-endpoints.json').write_text(json.dumps(report,indent=2)+'\n')
lock=read(R/'trureturing.lock.json');raw=read(B/'frozen-raw.json');frozen={}
assert lock['commit']=='20ffe8acecd2a25648a105961c5f1fd781c6adc3'
for gid in ['D5/S3/Zeros/GRH.riemannHypothesis','D5/S3/Zeros/GRH.LFunction_ne_zero_of_half_lt_re','D5/S3/Zeros/GRH.LFunction_eq_zero_re']:
 m=lock['declarations'][gid];name=m['name'];rows=[v for v in raw['declarations'] if v['declaration_name_key']==f'ns(n0,{len(name)}:{name})'];assert len(rows)==1
 v=rows[0];assert v['kind']==m['kind']=='theorem' and set(v['axioms'])==set(m['axioms'])=={'Classical.choice','Quot.sound','propext'};frozen[gid]=v
lib=read(L/'r243-evidence/library-search.json')
for path,digest in lib['files'].items():assert sha(Path(path))==digest,path
anchor=dict(status='pass',commit=lock['commit'],lock_sha256=sha(R/'trureturing.lock.json'),raw_source=str(B/'frozen-raw.json'),raw_sha256=sha(B/'frozen-raw.json'),declarations=frozen,SOTA=lib,kernel_replay=False)
(B/'frozen-SOTA-anchor.json').write_text(json.dumps(anchor,indent=2)+'\n')
print('Preserved 863 exact predecessor pairs and 58 conclusions; verified current frozen metadata and inspected SOTA source hashes.')
