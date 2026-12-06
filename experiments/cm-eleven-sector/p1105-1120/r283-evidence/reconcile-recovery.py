"""Reconcile original rows, combined witnesses, full Gamma tails and predecessor pairs."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,math,re
B=Path('/Users/macstudio/omega/research/rh-autoresearch/lanes/rh11-books-unification-rh/r282-evidence');R=B/'book-snapshot'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
RECOVERY=Path('/Users/macstudio/omega/research/rh-autoresearch/lanes/rh11-books-unification-rh/r283-evidence')
RECOVERED={'r282-fourth-certificates.json':'recovered-fourth-certificates.json','paired-row.json':'recovered-paired-row.json','weighted-paired.json':'recovered-weighted-paired.json'}
read=lambda n:json.loads(((RECOVERY/RECOVERED[n]) if n in RECOVERED else (B/n)).read_text())
D,P,n=2**20,2**28,5632
delta=F(58443,524288);target=F(2057305236341,409600000000);loss=F(1435648021,344064000)
def endpoints(s):
    out={}
    for line in s.splitlines():
        cells=[v.strip().strip('$') for v in line.strip('|').split('|')]
        if not line.startswith('|') or len(cells)!=6:continue
        for i in [0,3]:
            if cells[i].isdigit():
                p=int(cells[i]);assert p not in out;out[p]=(F(cells[i+1]),F(cells[i+2]))
    return out

def ell(z,N):
    w=(z-1)/(z+1);lo=2*sum((w**(2*j+1)/(2*j+1) for j in range(N)),F())
    return lo,lo+2*w**(2*N+1)/((2*N+1)*(1-w*w))

def gamma(p):
    ss=(327680*p)**2;head=sum((F(16*ss,(2*j+1)*((2*j+1)**2+4*ss)) for j in range(64)),F())
    y=1+F(4*ss,129**2);e=0
    while y>=2:y/=2;e+=1
    lo,hi=ell(y,50);l2,h2=ell(F(2),50)
    return head+e*l2+lo,head+e*h2+hi

sq=read('r282-square-certificates.json');fo=read('r282-fourth-certificates.json')
run=read('r282-computation-result.json');wp=read('weighted-paired.json');pa=read('paired-row.json')
assert sq['status']==fo['status']=='complete' and run['status']=='running'
assert json.loads((RECOVERY/'native-resume-terminal.json').read_text())['exit_code']==0
assert sq['native_exit_code']==0 and not fo['unresolved'] and fo['refined_weights_computed']
assert fo['carriers']==list(range(1105,1121)) and fo['target_rows_checked']==16*n
assert fo['square_receipt_sha256']==sha(B/'r282-square-certificates.json')
for d in [sq,fo]:
    for name,digest in d['sources'].items():assert sha(B/name)==digest
for v in run['steps']:assert v['exit_code']==0 and sha(B/v['source'])==v['source_sha256']
assert len(run['steps'])==2 # Original interrupted runner had no whole-batch terminal receipt.
for v in read('r282-native-compile.json'):
    assert v['exit_code']==0 and not v['stderr'] and sha(Path(v['command'][-3]))==v['source_sha256']
assert wp['status']==pa['status']=='pass'
assert wp['source_receipts_sha256']==pa['source_receipts_sha256']==sha(RECOVERY/'recovered-fourth-certificates.json')
assert wp['source_sha256']==sha(B/'weighted-paired-certificate.py')
assert pa['source_sha256']==sha(B/'paired-row-certificate.py')
native_sq=[json.loads(s) for s in (B/'r282-block-square.stdout').read_text().splitlines()]
assert not (B/'r282-block-square.stderr').read_bytes()
accepted=[]
for p,s,v,a,q,raw in zip(range(1105,1121),sq['receipts'],fo['receipts'],wp['receipts'],pa['receipts'],native_sq):
    assert p==s['carrier']==v['carrier']==a['carrier']==q['carrier']==raw['carrier']
    assert all(s[k]==x for k,x in raw.items())
    assert v==read(f'r282-fourth-p{p}.json')
    raw=read(f'r282-fourth-p{p}.stdout');assert all(v[k]==x for k,x in raw.items())
    assert v['native_exit_code']==0 and not (B/f'r282-fourth-p{p}.stderr').read_bytes()
    assert v['dimension']==n and v['rounded_square_denominator']==4096
    bs=v['fourth_rows'];hs=v['residue_rows'];ws=v['weights'];ns=list(map(int,v['weighted_row_numerators']))
    assert len(bs)==len(hs)==len(ws)==len(ns)==n
    assert max(bs)==int(v['twice_rounded_fourth_row_upper']) and max(hs)==int(v['twice_residue_row_upper'])
    assert min(bs)>=0 and min(hs)>=0 and min(ws)>0 and min(ns)>=0
    # Native complete-row width bounds are checked again in unbounded Python integers.
    maxr=int(v['max_rounded_square_component']);maxq=int(s['max_coefficient_component'])
    assert 8*n*n*maxr**2<2**61 and 99*6*n*maxr**2<2**63
    assert 512**2*11*maxq**2<2**62 and 99*6*512*11*maxq**2<2**63
    assert 6*n*n*maxr**2*max(ws)<2**126 and max(ns)<2**126
    assert all(lo*min(ws)<=a0<=lo*max(ws) for lo,a0 in zip(bs,ns))
    assert 0<int(v['twice_residue_row_upper'])<3*n*P
    ko=v['unweighted_quartic_k'];kp=a['unit_paired_k'];kw=a['weighted_paired_k'];k=a['selected_k']
    assert k==min(kp,kw)<=kp<=ko and kp==q['paired_k'] and ko==a['original_k']
    # Direct independent rational boundary checks, including rejection at k-1
    # for each FIXED witness. No claim about the optimum over arbitrary weights.
    for root,nums,weights,residues in [(ko,[max(bs)],[1],[max(hs)]),(kp,bs,[1]*n,hs),(kw,ns,ws,hs)]:
        def gate(x):
            return x>=0 and all(F(h,2)<=x*x and F(P*P*z,2*w)<=(x*x-F(h,2))**2
                                for z,w,h in zip(nums,weights,residues))
        assert gate(root) and (root==0 or not gate(root-1))
    signs=[2*k*k-h for h in hs]
    seln,selw=(ns,ws) if kw<=kp else (bs,[1]*n)
    slacks=[d*d*w-2*P*P*z for d,w,z in zip(signs,selw,seln)]
    assert min(signs)>=0 and min(slacks)>=0 and str(min(signs))==a['min_sign']
    assert str(min(slacks))==a['min_integer_slack']
    L=F(v['Gamma_lower']);gl,gu=gamma(p);assert L<gl<=gu<L+F(1,10**6)
    assert L==F(s['Gamma_lower'])==F(a['Gamma_lower'])
    C0=F(ko,D)+delta;C=F(k,D)+delta
    assert C0==F(v['norm_upper'])==F(a['original_norm_upper'])
    assert C==F(a['weighted_paired_norm_upper'])
    assert L/2-C0==F(v['matching_lower'])>target
    assert L/2-C==F(a['matching']) and L/2-C-loss==F(a['floor'])
    assert L/2-C0-loss==F(v['post_crossing_floor'])
    assert v['independent_rounded_square_entries']==605 and v['independent_fourth_entries']==5
    accepted.append(dict(carrier=p,Gamma_lower=str(L),original_norm_upper=str(C0),
                         original_k=ko,unit_paired_k=kp,weighted_paired_k=kw,selected_k=k,
                         weighted_norm_upper=str(C),weighted_floor=str(L/2-C-loss)))

pending=read('pending-manuscript.json');ctx=read('context.json')
pat=(r'^\| \$([0-9]+)\\le p\\le([0-9]+)\$ \| \$([0-9]+)\$ \| '
     r'\$\(([0-9]+),([0-9]+)\)\$ \| \$([0-9]+/[0-9]+)\$ \| '
     r'\$([0-9]+/[0-9]+)>([0-9]+(?:/[0-9]+)?)\$ \|$')
all_pairs={};previous_rows={};page_lines={}
for lang in ['zh','en']:
    saved={Path(name).name:B/v['saved_as'] for name,v in pending['files'].items() if '/'+lang+'/' in name}
    for name,row in pending['files'].items():assert sha(B/row['saved_as'])==row['sha256']
    previous=endpoints(saved['appendix-b-cm-endpoints.md'].read_text())
    assert set(previous)==set(range(2,1105))
    live=endpoints((R/f'books/omega-unification/{lang}/appendix-b-cm-endpoints.md').read_text())
    assert all(previous[p]==v for p,v in live.items())
    rows=re.findall(pat,saved['appendix-b-cm-five-sector.md'].read_text(),re.M)
    assert len(rows)==88
    for lo,hi,p,b,root,match,mixed,display in rows:
        assert min((L/2-C,q) for q,(L,C) in previous.items() if int(lo)<=q<=int(hi))==(F(match),int(p))
        assert F(match)-loss==F(mixed)>F(display)
    previous_rows[lang]=rows
    merged=dict(previous)
    for v in accepted:merged[v['carrier']]=(F(v['Gamma_lower']),F(v['original_norm_upper']))
    assert len(merged)==1119 and all(merged[p]==v for p,v in previous.items())
    assert min((L/2-C,p) for p,(L,C) in merged.items())==(target,3)
    all_pairs[lang]=merged
assert all_pairs['en']==all_pairs['zh'] and previous_rows['en']==previous_rows['zh']
for name,digest in ctx['manuscripts'].items():
    path=R/name;assert sha(path)==digest
    page_lines[name]=len(path.read_text().splitlines())
    if path.name in ['appendix-b-cm-endpoints.md','appendix-b-cm-five-sector.md']:assert page_lines[name]<=1000
assert sha(R/'trureturing.lock.json')==ctx['lock_sha256']
prefix=target-loss;assert prefix==F(7312209438161,8601600000000)>F(17,20)
report=dict(status='pass',accepted=accepted,prior_pairs_preserved=1103,prepared_pairs=1119,
            prior_conclusions_preserved=88,prepared_conclusions=90,pending_head=pending['head'],
            original_band_minimum=fo['minimum_carrier'],original_band_floor=fo['band_floor'],
            unit_paired_band_minimum=pa['paired_minimum_carrier'],unit_paired_band_floor=pa['paired_band_floor'],
            weighted_band_minimum=wp['minimum_carrier'],weighted_band_floor=wp['band_floor'],
            weighted_gain_over_unit=wp['improvement_over_unit_band'],weighted_gain_over_original=wp['improvement_over_original_band'],
            prefix_floor=str(prefix),remaining_positive_blocks=149999-1120,
            native_rows=90112,native_upper_triangle_entries=253800448,
            independent_first_square_entries=9680,independent_fourth_entries=80,
            all_prior_historical_table_rows_preserved=True,book_inputs_unchanged=True,
            no_Lean_verification=True,no_full_independent_native_replay=True,
            source_sha256=sha(Path(__file__)))
(RECOVERY/'recovered-acceptance.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k!='accepted'},indent=2))
