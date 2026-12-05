"""Independent exact arithmetic review of sign-guarded quartic norm admission.

No carrier receipts are opened. This is finite mathematical evidence supporting
an uncompiled general proof, not a full operator-matrix replay or Lean proof.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib,json,math,random,time
B=Path(__file__).parent
started=time.monotonic();checks=0;strict=0;first=None

def ceil_sqrt(x):
 assert x>=0
 r=math.isqrt(x)
 return r+(r*r<x)

def accepts(b,h,w,k):
 d=2*k*k-h
 return d>=0 and d*d>=2*b*w*w

def old_root(b,h,w):
 r=ceil_sqrt((b+1)//2)
 return ceil_sqrt((2*w*r+h+1)//2),r

def binary_gate(b,h,w,upper):
 lo,hi=0,upper
 assert accepts(b,h,w,upper)
 while lo<hi:
  m=(lo+hi)//2
  if accepts(b,h,w,m):hi=m
  else:lo=m+1
 return lo

def independent_root(b,h,w):
 # Integer d>=0,d^2>=C iff d>=ceil_sqrt(C); no sign-discarding squaring.
 j=ceil_sqrt(2*b*w*w)
 return ceil_sqrt((h+j+1)//2)

for b in range(64):
 for h in range(32):
  for w in range(1,17):
   old,r=old_root(b,h,w)
   new=binary_gate(b,h,w,old)
   assert new==independent_root(b,h,w)
   assert accepts(b,h,w,new)
   assert new==0 or not accepts(b,h,w,new-1)
   assert all(not accepts(b,h,w,j) for j in range(new))
   assert new<=old
   d=2*old*old-h
   assert d>=2*w*r>=0 and d*d>=4*w*w*r*r>=2*b*w*w
   checks+=6
   if new<old:
    strict+=1
    if first is None:first=dict(B=b,H=h,W=w,quartic_root=new,staged_root=old,intermediate_r=r)
rng=random.Random(249771)
large=12000
for _ in range(large):
 b=rng.randrange(2**50);h=rng.randrange(3*5632*2**28);w=2**28
 old,r=old_root(b,h,w);new=binary_gate(b,h,w,old)
 assert new==independent_root(b,h,w)
 assert accepts(b,h,w,new) and (new==0 or not accepts(b,h,w,new-1))
 assert new<=old
 checks+=3
# Exact one-dimensional positive Hermitian example retaining a genuine remainder.
D=F(2);E=F(1);W=D*D/E;Q=F(1,2);R=F(0);U=F(1);H=F(2);Bb=F(0);k=F(0)
assert Q*Q==R/E+U/(D*D) and abs(U)<=H/2 and abs(R)**2<=Bb/2
assert 0<=U<W and D>0 and E>0
side=2*k*k-H
assert side<0 and side*side>=2*Bb*W*W and abs(Q)>k/D
checks+=4
assert independent_root(0,0,2**28)==old_root(0,0,2**28)[0]==0
checks+=1
files=[Path('/Users/macstudio/omega/trureturing/.lake/packages/mathlib')/p for p in [
 'Mathlib/Analysis/CStarAlgebra/Matrix.lean',
 'Mathlib/Analysis/InnerProductSpace/LinearMap.lean',
 'Mathlib/Algebra/Order/GroupWithZero/Basic.lean',
 'Mathlib/LinearAlgebra/Matrix/Hermitian.lean']]
report=dict(status='pass',assertions=checks,small_cases=64*32*16,large_cases=large,
 strict_small_improvements=strict,first_strict_improvement=first,
 sign_counterexample=dict(D='2',E='1',W='4',Q='1/2',R='0',U='1',H='2',B='0',k='0'),
 zero_case='B=H=0 gives least k=0; handle predecessor only when k>0',
 source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 source_inspection={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
 independent_of_carrier_receipts=True,lean_compiled=False,seconds=time.monotonic()-started)
(B/'review-quartic-diagnostics.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
