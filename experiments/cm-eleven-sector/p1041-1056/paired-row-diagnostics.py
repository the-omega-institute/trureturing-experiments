"""Pure exact-arithmetic diagnostics for the new paired-row consumer."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,importlib.util,json,math
B=Path(__file__).parent
spec=importlib.util.spec_from_file_location('paired',B/'paired-row-certificate.py')
p=importlib.util.module_from_spec(spec);spec.loader.exec_module(p)
checks=0
def ceilroot(q):
 q=F(q);k=math.isqrt(q.numerator//q.denominator)
 return k+(k*k<q)
def closed(b,h,scale):
 return ceilroot(F(h+ceilroot(2*b*scale*scale),2))
for scale in [1,2,7]:
 for b in range(17):
  for h in range(17):
   k=closed(b,h,scale)
   assert p.least([b],[h],k+3,scale)==k;checks+=1
   assert p.admitted(k,[b],[h],scale);checks+=1
   assert k==0 or not p.admitted(k-1,[b],[h],scale);checks+=1
for a in range(9):
 for b in range(9):
  bs,hs=[a,b],[b,a]
  k=max(closed(x,y,1) for x,y in zip(bs,hs))
  assert p.least(bs,hs,k+2,1)==k;checks+=1
  assert p.least(list(reversed(bs)),list(reversed(hs)),k+2,1)==k;checks+=1
assert p.least([0,2],[2,0],2,1)==1;checks+=1
assert p.least([0,2],[0,2],2,1)==2;checks+=1
assert p.least([0,0],[0,0],0,1)==0;checks+=1
assert not p.admitted(-1,[0],[0],1);checks+=1
p.diagnostics()
r=dict(status='pass',checks=checks,method='independent exact nested-root formula and paired-row permutation boundary cases',
 external_executables_called=False,Lean_verified=False,native_rows_replayed=False,
 consumer_sha256=hashlib.sha256((B/'paired-row-certificate.py').read_bytes()).hexdigest(),
 source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(B/'paired-row-diagnostics.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
