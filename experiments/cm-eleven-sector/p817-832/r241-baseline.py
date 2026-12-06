"""Read exact predecessor publication bytes and preserve all prior endpoints."""
from pathlib import Path
from fractions import Fraction as F
from concurrent.futures import ThreadPoolExecutor
import hashlib,json,re,subprocess

B=Path(__file__).parent;L=B.parent
R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
read=lambda p:json.loads(p.read_text())
def api(path):
    v=subprocess.run(['gh','api',path,'-H','Accept: application/vnd.github.raw+json'],capture_output=True)
    assert v.returncode==0,v.stderr
    return v.stdout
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
prior=read(L/'r239-baseline-endpoints.json')
accepted=read(L/'r239-evidence/r239-acceptance.json')
assert prior['status']==accepted['status']=='pass'
full={int(k):v for k,v in prior['original_endpoint_rows'].items()}
for v in accepted['accepted']:
    assert v['carrier'] not in full
    full[v['carrier']]={k:v[k] for k in ['Gamma_lower','norm_upper','matching_lower']}
assert sorted(full)==list(range(2,817))
guard=read(L/'r240-evidence/r240-publication-guard.json')
head='9e6d514c6e78563b143fdbadf08f332a764ab35e'
snapshot=B/'predecessor-publication';snapshot.mkdir(exist_ok=True)
def fetch(rel):
    data=api(f'repos/the-omega-institute/trureturing-books/contents/{rel}?ref={head}')
    assert hashlib.sha256(data).hexdigest()==guard['files'][rel],rel
    out=snapshot/(rel.split('/')[-2]+'-'+Path(rel).name+'.txt');out.write_bytes(data)
    return rel,data.decode(),out
with ThreadPoolExecutor(max_workers=4) as pool:copies=list(pool.map(fetch,guard['files']))
pattern=r'^\| \$([0-9]+)\\le p\\le([0-9]+)\$ \| \$([0-9]+)\$ \| \$\(([0-9]+),([0-9]+)\)\$ \| \$([0-9]+/[0-9]+)\$ \| \$([0-9]+/[0-9]+)>([0-9]+(?:/[0-9]+)?)\$ \|$'
loss=F(1435648021,344064000);subbands=None
for rel,s,out in copies:
    assert len(s.splitlines())<=1000
    if 'endpoints' in rel:
        actual=endpoints(s);assert actual==full
        local=endpoints((R/rel).read_text());assert sorted(local)==list(range(2,801))
        assert all(full[k]==v for k,v in local.items())
    else:
        rows=re.findall(pattern,s,re.M);assert len(rows)==52
        for lo,hi,p,bb,rr,matching,mixed,display in rows:
            assert min((F(v['matching_lower']),q) for q,v in full.items() if int(lo)<=q<=int(hi))==(F(matching),int(p))
            assert F(matching)-loss==F(mixed)>F(display)
        if subbands is None:subbands=rows
        else:assert subbands==rows
minimum=min((F(v['matching_lower']),p) for p,v in full.items())
assert minimum==(F(2057305236341,409600000000),3)
report=dict(status='pass',positive_carriers=len(full),minimum_carrier=3,manuscript_positive_carriers=799,
    predecessor_head=head,predecessor_landed=False,
    source_sha256={rel:sha(R/rel) for rel in guard['files']},
    predecessor_publication_sha256={str(out.relative_to(B)):sha(out) for _,_,out in copies},
    inherited_receipt_sha256={str(p):sha(p) for p in [L/'r239-baseline-endpoints.json',L/'r239-evidence/r239-acceptance.json',L/'r240-evidence/r240-publication-guard.json']},
    original_endpoint_rows=full,all_prior_subbands_checked=len(subbands),all_prior_subbands=subbands)
(L/'r241-baseline-endpoints.json').write_text(json.dumps(report,indent=2)+'\n')
lock=read(R/'trureturing.lock.json');raw=read(B/'frozen-raw.json');declarations={}
for gid in ['D5/S3/Zeros/GRH.riemannHypothesis','D5/S3/Zeros/GRH.LFunction_ne_zero_of_half_lt_re','D5/S3/Zeros/GRH.LFunction_eq_zero_re']:
    meta=lock['declarations'][gid];name=meta['name'];key=f'ns(n0,{len(name)}:{name})'
    rows=[v for v in raw['declarations'] if v['declaration_name_key']==key];assert len(rows)==1
    v=rows[0];assert v['kind']==meta['kind']=='theorem'
    assert set(v['axioms'])==set(meta['axioms'])=={'Classical.choice','Quot.sound','propext'}
    declarations[gid]=v
anchor=dict(status='pass',commit=lock['commit'],lock_sha256=sha(R/'trureturing.lock.json'),frozen_sha256=sha(B/'frozen-raw.json'),declarations=declarations,kernel_replay=False)
(B/'frozen-anchor.json').write_text(json.dumps(anchor,indent=2)+'\n')
print('Preserved 815 exact predecessor endpoint pairs and all 52 subband/prefix conclusions; current local manuscript through 800 only.')
print('Three frozen theorem rows and standard axioms verified at actual lock',lock['commit'])
