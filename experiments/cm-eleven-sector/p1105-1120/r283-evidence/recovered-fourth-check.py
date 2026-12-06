"""Complete original unweighted fourth-power target test; manual, not Lean.

The exact native producer visits every row. Python integers independently check
605 rounded-square entries, five fourth entries, and every fixed-target row.
Positive diagonal weights supplement the original unweighted certificate; no floating FFT or eigenvalue is used.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib,importlib.util,json,math,struct,subprocess,time
import numpy as np
B=Path('/Users/macstudio/omega/research/rh-autoresearch/lanes/rh11-books-unification-rh/r282-evidence')
spec=importlib.util.spec_from_file_location('sq282',B/'r282-square-check.py')
sqmod=importlib.util.module_from_spec(spec);spec.loader.exec_module(sqmod)
D,TARGET,DELTA,gamma_lower=sqmod.D,sqmod.TARGET,sqmod.DELTA,sqmod.gamma_lower
E,P,n=4096,2**28,5632
LOSS=F(1435648021,344064000)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def trunc(x):return (1 if x>=0 else -1)*(abs(x)//P)
def ceilroot(x):
 k=math.isqrt(x.numerator//x.denominator)
 return k+(k*k<x)
def quartic(b,h):
 k=ceilroot(F(h+ceilroot(F(2*b*P*P)),2))
 d=2*k*k-h
 assert d>=0 and d*d>=2*b*P*P
 if k:
  old=2*(k-1)**2-h
  assert old<0 or old*old<2*b*P*P
 return k

def main():
 start=time.monotonic();sp=B/'r282-square-certificates.json';cp=B/'r282-coefficients.npz'
 ssha,csha=sha(sp),sha(cp);sq=json.loads(sp.read_text())
 assert sq['status']=='complete' and sq['coefficient_file_sha256']==csha
 a=np.load(cp);carriers=a['carriers'].tolist();assert carriers==list(range(1105,1121))
 receipts=[]
 for ix,p in enumerate(carriers):
  saved=B/f'r282-fourth-p{p}.json'
  if p<=1115:
   v=json.loads(saved.read_text());assert v['native_exit_code']==0 and v['status']=='pass' and v['carrier']==p
   receipts.append(v);continue
  then=time.monotonic();s=sq['receipts'][ix];assert s['carrier']==p
  qr,qi=a['qr'][ix],a['qi'][ix]
  payload=bytearray(struct.pack('<qqq',1,512,p));payload.extend(qr.astype('<i8').tobytes());payload.extend(qi.astype('<i8').tobytes())
  mp=B/f'r282-rounded-square-p{p}.bin';assert not mp.exists()
  cmd=[str(B/'r282-fourth-power'),str(mp)]
  r=subprocess.run(cmd,input=payload,capture_output=True)
  (B/f'r282-fourth-p{p}.stdout').write_bytes(r.stdout);(B/f'r282-fourth-p{p}.stderr').write_bytes(r.stderr)
  assert r.returncode==0 and not r.stderr,(p,r.returncode)
  v=json.loads(r.stdout);assert v['carrier']==p and v['dimension']==n and v['rounded_square_denominator']==E
  assert mp.stat().st_size==2*n*n*4
  msha=sha(mp);R=np.memmap(mp,dtype='<i4',mode='r',shape=(2,n,n))
  for z,(i,j) in enumerate([(0,0),(0,511),(1,7),(173,410),(511,511)]):
   for u in range(11):
    for t in range(11):
     re,im=map(int,s['square_entries'][z][11*u+t])
     assert int(R[0,11*i+u,11*j+t])==trunc(re)
     assert int(R[1,11*i+u,11*j+t])==trunc(im)
  for z,(i,j) in enumerate([(0,0),(0,5631),(511,1001),(1408,2000),(5631,5631)]):
   re=im=0
   for k in range(n):
    ar,ai,br,bi=map(int,[R[0,i,k],R[1,i,k],R[0,j,k],R[1,j,k]])
    re+=ar*br+ai*bi;im+=ai*br-ar*bi
   assert [str(re),str(im)]==v['square_entries'][z]
  weights=v['weights'];wn=list(map(int,v['weighted_row_numerators']))
  assert len(weights)==len(wn)==n and min(weights)>0 and min(wn)>=0
  maxr_check=int(v['max_rounded_square_component'])
  assert 8*n*n*maxr_check**2<2**61
  diagonal=np.einsum('ij,ij->i',R[0],R[0],dtype=np.int64)+np.einsum('ij,ij->i',R[1],R[1],dtype=np.int64)
  expected=[max(1,math.isqrt(int(x))+(math.isqrt(int(x))**2<int(x))) for x in diagonal]
  assert weights==expected
  assert 6*n*n*maxr_check**2*max(weights)<2**126
  rows=v['fourth_rows'];hr=v['residue_rows'];b=int(v['twice_rounded_fourth_row_upper']);h=int(v['twice_residue_row_upper'])
  assert len(rows)==len(hr)==n and min(rows)>=0 and max(rows)==b and min(hr)>=0 and max(hr)==h
  assert b>0 and 0<=h<3*n*P<2**63
  rt=int(v['rounded_square_norm_root']);assert 2*(rt-1)**2<b<=2*rt*rt<2**63
  maxq=int(s['max_coefficient_component']);maxr=int(v['max_rounded_square_component'])
  assert 512**2*11*maxq**2<2**62 and 99*6*512*11*maxq**2<2**63
  assert 8*n*n*maxr**2<2**61 and 99*6*n*maxr**2<2**63
  lower=gamma_lower(p);assert lower==F(s['Gamma_lower'])
  raw=D*(lower/2-DELTA-TARGET);k_target=-((-raw.numerator)//raw.denominator)-1
  assert k_target>=0 and F(k_target)<raw<=k_target+1
  d_target=2*k_target*k_target-h;assert d_target>=0
  row_slacks=[d_target*d_target-2*P*P*x for x in rows]
  target_pass=min(row_slacks)>=0
  k=quartic(b,h);staged=ceilroot(F(rt*P)+F(h,2))
  assert k<=staged
  C=F(k,D)+DELTA;matching=lower/2-C
  assert (matching>TARGET)==target_pass
  v.update(status='pass' if target_pass else 'unresolved',native_exit_code=r.returncode,
   Gamma_lower=str(lower),coefficient_error=str(DELTA),norm_upper=str(C),matching_lower=str(matching),
   target=str(TARGET),strict_margin=str(matching-TARGET),post_crossing_floor=str(matching-LOSS),
   target_k=k_target,target_d=d_target,theta=str(F(d_target*d_target,2*P*P)),
   minimum_target_row_slack=str(min(row_slacks)),target_rows_checked=n,Neumann_m_one=target_pass,
   unweighted_quartic_k=k,staged_chord_k=staged,
   independent_rounded_square_entries=605,independent_fourth_entries=5,
   rounded_square_sha256=msha,seconds=time.monotonic()-then)
  (B/f'r282-fourth-p{p}.json').write_text(json.dumps(v,indent=2)+'\n')
  print(json.dumps({k:x for k,x in v.items() if k not in ['square_entries','fourth_rows','residue_rows']}),flush=True)
  receipts.append(v)
  assert sha(mp)==msha
  del R
  mp.unlink()
  assert not mp.exists()
 assert sha(sp)==ssha and sha(cp)==csha
 minimum,carrier=min((F(v['matching_lower']),v['carrier']) for v in receipts)
 report=dict(status='complete',carriers=carriers,receipts=receipts,square_receipt_sha256=ssha,
  sources={name:sha(B/name) for name in ['r282-fourth-power.cpp','r282-fourth-check.py']},
  unresolved=[v['carrier'] for v in receipts if v['status']!='pass'],
  minimum_carrier=carrier,minimum_matching=str(minimum),band_floor=str(minimum-LOSS),
  coefficient_error=str(DELTA),crossing_debit=str(LOSS),target=str(TARGET),
  target_rows_checked=n*len(receipts),refined_weights_computed=True,seconds=time.monotonic()-start)
 (Path('/Users/macstudio/omega/research/rh-autoresearch/lanes/rh11-books-unification-rh/r283-evidence')/'recovered-fourth-certificates.json').write_text(json.dumps(report,indent=2)+'\n')
 print('Unweighted target test complete; unresolved:',report['unresolved'],flush=True)
if __name__=='__main__':main()
