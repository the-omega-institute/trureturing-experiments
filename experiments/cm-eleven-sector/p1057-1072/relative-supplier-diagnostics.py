from fractions import Fraction as F
from pathlib import Path
import json
checks=0
for P in [1,3]:
 for n in range(1,5):
  for d in range(1,4):
   r=F(n,d)
   for B in range(5):
    for H in range(5):
     for v in range(1,5):
      for u in range(v,9):
       s=F(u,v);q=2*r*r-H*s
       direct=q>=0 and q*q>=2*P*P*B*s
       z=2*n*n*v-H*u*d*d
       cleared=z>=0 and z*z>=2*P*P*B*u*v*d**4
       assert direct==cleared
       checks+=1
       # Nonreduced target/scale representations preserve the exact result.
       nn,dd,uu,vv=2*n,2*d,3*u,3*v
       zz=2*nn*nn*vv-H*uu*dd*dd
       assert direct==(zz>=0 and zz*zz>=2*P*P*B*uu*vv*dd**4)
       checks+=1
# Paired and rectangular admissible-set inclusion; no baseline assumption needed.
def gate(r,P,bs,hs,s):
 return all((q:=2*r*r-s*h)>=0 and q*q>=2*P*P*s*b for b,h in zip(bs,hs))
for r in [F(1),F(3,2),F(2),F(3)]:
 for b0 in range(5):
  for b1 in range(5):
   bs=[b0,b1];hs=[b1,b0]
   seen=False
   for i in range(32,129):
    s=F(i,32);paired=gate(r,1,bs,hs,s)
    rectangle=gate(r,1,[max(bs)],[max(hs)],s)
    assert not rectangle or paired
    if seen:assert not paired
    if not paired:seen=True
    checks+=2
assert gate(F(2),1,[0,2],[2,0],F(4))
assert not gate(F(2),1,[0,2],[2,0],F(401,100))
assert gate(F(2),1,[0,2],[2,0],F(3))
assert not gate(F(2),1,[2],[2],F(3))
assert gate(F(2),1,[2],[2],F(2))
assert not gate(F(2),1,[2],[2],F(5,2))
assert gate(F(1),1,[0,2],[2,0],F(1))
assert not gate(F(1),1,[2],[2],F(1))
assert gate(F(1),1,[0],[0],F(10**20))
checks+=9
out=dict(status='pass',round=276,kind='optional dimensionless relative supplier inflation',
 formula='r=n/d>0,s=u/v>=1,z_i=2*n^2*v-H_i*u*d^2; z_i>=0 and z_i^2>=2*P^2*B_i*u*v*d^4',
 quantifiers='finite nonempty paired row family; B_i,H_i>=0; D,P>0; n,d,u,v positive integers for target/scale; B_i,H_i,P integers for literal integer tests (otherwise clear their positive rational denominators)',
 interval='At a baseline accepted at s=1, admissible scales are [1,smax]. If some B_i or H_i is positive, smax is finite; if all zero, it is unbounded. Monotonicity follows from s*H_i/2+P*sqrt(s*B_i/2)<=r^2.',
 bisection='Exact rational bisection is sound after an accepted lower and rejected upper bracket; doubling finds an upper bracket in the finite case. Every midpoint checks both guards.',
 comparison='For every s>=1 rectangular admission implies paired admission. If rectangular baseline at s=1 is admitted, both robust factors exist and paired smax>=rectangular smax. Otherwise retain set inclusion instead of assigning an undefined rectangular factor.',
 sharpness='For each fixed s separately, diagonal R_ii=sqrt(s*B_i/2), U_ii=s*H_i/2, Q_ii=sqrt(P*R_ii+U_ii)/D attains the paired scalar certificate. This proves abstract supplier-class sharpness, not a perturbation path or sharpness for fixed native Toeplitz/truncation matrices.',
 equality='s=smax gives a weak norm gate. A strict actual matching margin requires the separate strict Gamma supplier; no strict displayed rational margin follows merely from equality.',
 uncertainty='No physical or numerical relative-error supplier is asserted.',
 exact_rational_diagnostics=checks,external_executables_called_by_diagnostics=False,
 producer_outputs_read=False,Lean_verified=False,independent_full_native_replay=False,
 reviewer='r276_source_review')
p=Path('/Users/macstudio/omega/research/rh-autoresearch/lanes/rh11-books-unification-rh/r276-evidence/relative-supplier-review.json')
p.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
