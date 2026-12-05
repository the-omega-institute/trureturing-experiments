"""Reconstruct full maximizing and both endpoint residue rows by direct finite convolution."""
from pathlib import Path
import hashlib,importlib.util,json,math,time
import numpy as np
B=Path(__file__).parent
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
spec=importlib.util.spec_from_file_location('direct',B/'review-direct-row.py');d=importlib.util.module_from_spec(spec);spec.loader.exec_module(d)
start=time.monotonic();path=B/'r249-coefficients.npz';initial=sha(path);a=np.load(path)
assert a['carriers'].tolist()==list(range(881,897))
receipts=[];complete=0
for ix,p in enumerate(a['carriers'].tolist()):
 v=json.loads((B/f'r249-fourth-p{p}.json').read_text());rr=v['radical_rows'];cc=v['chord_rows']
 assert len(rr)==len(cc)==5632 and max(rr)==int(v['twice_radical_residue_row_upper']) and max(cc)==int(v['twice_residue_row_upper'])
 selected=sorted({0,5631,rr.index(max(rr)),cc.index(max(cc))});checks=[]
 for row in selected:
  sr,si=d.direct_square_row(a['qr'][ix],a['qi'][ix],row)
  radical=chord=0
  for re,im in zip(sr.flat,si.flat):
   re,im=int(re),int(im);W=2**28
   ur=re-W*d._trunc(re,W);ui=im-W*d._trunc(im,W)
   assert abs(ur)<W and abs(ui)<W
   aa=4*(ur*ur+ui*ui);h=0 if aa==0 else math.isqrt(aa-1)+1
   assert aa==0 if h==0 else (h-1)**2<aa<=h*h
   chi=d._chord2(ur,ui);assert h<=chi
   radical+=h;chord+=chi
  assert radical==rr[row] and chord==cc[row],(p,row,radical,rr[row],chord,cc[row])
  checks.append(dict(row=row,radical_sum=radical,chord_sum=chord));complete+=1
 receipts.append(dict(carrier=p,radical_maximizing_row=rr.index(max(rr)),chord_maximizing_row=cc.index(max(cc)),direct_rows=checks))
 print(p,'complete independent rows:',len(checks),flush=True)
assert sha(path)==initial
report=dict(status='pass',receipts=receipts,direct_complete_rows=complete,direct_scalar_entries=complete*5632,coefficient_sha256=initial,source_sha256={p.name:sha(p) for p in [Path(__file__),B/'review-direct-row.py']},seconds=time.monotonic()-start,independent_full_audit=False,scope='every entry of selected full rows by direct convolution, independent of native endpoint recurrence; same-source integer radical and chord comparison')
(B/'r249-direct-residue.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:v for k,v in report.items() if k!='receipts'},indent=2))
