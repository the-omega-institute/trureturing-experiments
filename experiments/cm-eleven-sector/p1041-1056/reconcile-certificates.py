"""Reconcile exact scientific receipts and all preserved bilingual endpoints."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,math,re
B=Path(__file__).parent;R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
read=lambda p:json.loads(p.read_text())
D,E,P,n=2**20,4096,2**28,5632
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
sq=read(B/'r274-square-certificates.json');fo=read(B/'r274-fourth-certificates.json');run=read(B/'r274-computation-result.json')
assert sq['status']==fo['status']==run['status']=='complete'
assert sq['native_exit_code']==0
assert fo['unresolved']==[] and not fo['refined_weights_computed']
assert fo['carriers']==list(range(1041,1057)) and fo['target_rows_checked']==16*n
assert fo['square_receipt_sha256']==sha(B/'r274-square-certificates.json')
for d in [sq,fo]:
 for name,h in d['sources'].items():assert sha(B/name)==h
for d in run['steps']:assert d['exit_code']==0 and sha(B/d['source'])==d['source_sha256']
for d in read(B/'r274-native-compile.json'):
 assert d['exit_code']==0 and not d['stderr'] and sha(Path(d['command'][-3]))==d['source_sha256']
raw=[json.loads(line) for line in (B/'r274-block-square.stdout').read_text().splitlines()]
assert not (B/'r274-block-square.stderr').read_bytes()
accepted=[]
for p,s,v,r in zip(range(1041,1057),sq['receipts'],fo['receipts'],raw):
 assert p==s['carrier']==v['carrier']==r['carrier'] and all(s[k]==x for k,x in r.items())
 assert v==read(B/f'r274-fourth-p{p}.json') and not (B/f'r274-fourth-p{p}.stderr').read_bytes()
 native=read(B/f'r274-fourth-p{p}.stdout');assert all(v[k]==x for k,x in native.items())
 assert v['native_exit_code']==0 and v['dimension']==n and v['rounded_square_denominator']==E
 assert v['independent_rounded_square_entries']==605 and v['independent_fourth_entries']==5
 b,h,rt=map(int,[v['twice_rounded_fourth_row_upper'],v['twice_residue_row_upper'],v['rounded_square_norm_root']])
 assert len(v['fourth_rows'])==len(v['residue_rows'])==n and max(v['fourth_rows'])==b and max(v['residue_rows'])==h
 assert min(v['fourth_rows'])>=0 and min(v['residue_rows'])>=0
 k=v['unweighted_quartic_k'];d=2*k*k-h
 assert k>=0 and d>=0 and d*d>=2*b*P*P
 if k:
  e=2*(k-1)**2-h;assert e<0 or e*e<2*b*P*P
 assert 2*(rt-1)**2<b<=2*rt*rt
 staged=math.isqrt(rt*P+(h+1)//2)
 staged+=2*staged*staged<2*rt*P+h
 assert staged==v['staged_chord_k'] and k<=staged
 maxq,maxr=int(s['max_coefficient_component']),int(v['max_rounded_square_component'])
 assert 512**2*11*maxq**2<2**62 and 99*6*512*11*maxq**2<2**63
 assert 8*n*n*maxr**2<2**61 and 99*6*n*maxr**2<2**63 and 0<h<3*n*P
 L=F(v['Gamma_lower']);gl,gu=gamma(p);assert L<gl<=gu<L+F(1,10**6)
 assert L==F(s['Gamma_lower'])
 C=F(k,D)+delta;M=L/2-C
 assert C==F(v['norm_upper']) and M==F(v['matching_lower'])>target
 assert M-target==F(v['strict_margin']) and M-loss==F(v['post_crossing_floor'])
 rawtarget=D*(L/2-delta-target);kt=-((-rawtarget.numerator)//rawtarget.denominator)-1
 assert kt==v['target_k'] and kt<rawtarget<=kt+1 and k<=kt
 dt=2*kt*kt-h;theta=F(dt*dt,2*P*P)
 assert dt>=0 and dt==v['target_d'] and theta==F(v['theta']) and b<=theta
 slacks=[dt*dt-2*P*P*x for x in v['fourth_rows']]
 assert min(slacks)>=0 and str(min(slacks))==v['minimum_target_row_slack']
 assert v['target_rows_checked']==n and v['Neumann_m_one']
 accepted.append(dict(carrier=p,B0=b,H=h,k=k,target_k=kt,theta=str(theta),minimum_target_row_slack=str(min(slacks)),Gamma_lower=str(L),norm_upper=str(C),matching=str(M),floor=str(M-loss)))
ctx=read(B/'context.json');pending=read(B/'pending-manuscript.json')
pat=(r'^\| \$([0-9]+)\\le p\\le([0-9]+)\$ \| \$([0-9]+)\$ \| '
 r'\$\(([0-9]+),([0-9]+)\)\$ \| \$([0-9]+/[0-9]+)\$ \| '
 r'\$([0-9]+/[0-9]+)>([0-9]+(?:/[0-9]+)?)\$ \|$')
linecounts={};live={};pp={};live_rows={};pending_rows={}
for name,hsh in ctx['book_files'].items():
 path=R/name;assert sha(path)==hsh
 linecounts[name]=len(path.read_text().splitlines());assert linecounts[name]<=1000
for lang in ['zh','en']:
 ep=R/f'books/omega-unification/{lang}/appendix-b-cm-endpoints.md'
 fp=R/f'books/omega-unification/{lang}/appendix-b-cm-five-sector.md'
 live[lang]=endpoints(ep.read_text());assert set(live[lang])==set(range(2,1025))
 live_rows[lang]=re.findall(pat,fp.read_text(),re.M);assert len(live_rows[lang])==78
 paths={}
 for path,row in pending['files'].items():
  if '/'+lang+'/' in path:
   saved=B/row['saved_as'];assert sha(saved)==row['sha256']
   assert len(saved.read_text().splitlines())<=1000
   paths[Path(path).name]=saved
 pp[lang]=endpoints(paths['appendix-b-cm-endpoints.md'].read_text())
 pending_rows[lang]=re.findall(pat,paths['appendix-b-cm-five-sector.md'].read_text(),re.M)
 assert set(pp[lang])==set(range(2,1041)) and len(pending_rows[lang])==80
 assert all(pp[lang][p]==x for p,x in live[lang].items())
 assert all(row in pending_rows[lang] for row in live_rows[lang])
 for rows,pairs in [(live_rows[lang],live[lang]),(pending_rows[lang],pp[lang])]:
  for lo,hi,p,b,r,match,mixed,display in rows:
   assert min((l/2-c,q) for q,(l,c) in pairs.items() if int(lo)<=q<=int(hi))==(F(match),int(p))
   assert F(match)-loss==F(mixed)>F(display)
assert live['zh']==live['en'] and live_rows['zh']==live_rows['en']
assert pp['zh']==pp['en'] and pending_rows['zh']==pending_rows['en']
pairs=dict(pp['en']);prior=dict(pairs)
for v in accepted:pairs[v['carrier']]=(F(v['Gamma_lower']),F(v['norm_upper']))
assert len(pairs)==1055 and all(pairs[p]==x for p,x in prior.items())
assert min((l/2-c,p) for p,(l,c) in pairs.items())==(target,3)
minimum,carrier=min((F(v['matching']),v['carrier']) for v in accepted)
assert fo['minimum_carrier']==carrier and F(fo['band_floor'])==minimum-loss
report=dict(status='pass',accepted=accepted,minimum_carrier=carrier,band_matching=str(minimum),band_floor=str(minimum-loss),prefix_floor=str(target-loss),
 prior_pairs_preserved=1039,all_pairs=1055,prior_conclusions_preserved=80,prepared_conclusions=82,live_base_pairs=1023,live_base_conclusions=78,pending_head=pending['head'],remaining_positive_blocks=149999-1056,
 native_target_rows=16*n,native_upper_triangle_entries=16*n*(n+1)//2,
 independent_first_square_entries=16*605,independent_fourth_entries=16*5,
 no_refined_weights_computed=True,Lean_verified=False,independent_full_replay=False,
 squared_row_passes=[v['carrier'] for v in sq['receipts'] if v['squared_row_pass']],
 page_lines=linecounts,source_sha256=sha(Path(__file__)))
assert F(report['prefix_floor'])==F(7312209438161,8601600000000)>F(17,20)
for s,t in [(F(42512122945331,5376000000000),F(79,10)),(F(69788267720557,10752000000000),F(649,100)),(F(283825460613643,43008000000000),F(659,100)),(F(266857150701271,43008000000000),F(31,5)),(F(11390836796977,1720320000000),F(331,50))]:assert s>t
(B/'acceptance.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k!='accepted'},indent=2))
