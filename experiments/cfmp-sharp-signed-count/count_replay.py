from fractions import Fraction as Q
from itertools import product
pcounts=0;segments=0;absorb=0;exceptions=0;sharp=0
for N in range(3,101):
 for E in range(2,N):
  d=N-E
  for b in range(1,E):
   P=N-b;assert P>=2
   z0=min(Q(b,2),E-b)
   a=Q(d+z0,P)
   assert 0<a<=1 and Q(z0,b)<=Q(1,2)
   assert 1-a==max(0,Q(2*E-3*b,2*P))
   pcounts+=1;sharp+=1
   if E-b<=Q(b,2):continue
   zend=min(b,E-b)
   assert (2*zend-b).denominator==1 if hasattr(2*zend-b,'denominator') else True
   for k in range(2*zend-b+1):
    z=Q(b+k,2);assert z<=zend and k<=b and k<=2*E-3*b
    bp=b+k;Pp=N-bp
    assert bp<=E
    if bp==E:
     assert b==k and 2*b==E and d+z==P
     exceptions+=1
    else:
     ap=Q(d+z,Pp) if d+z<=Pp else Q(1)
     a=Q(d+z,P)
     assert ap>=a
     assert ap==1-max(0,Q(2*E-3*bp,2*Pp))
     absorb+=1
    if k<2*zend-b:
     A=Q(2*E-3*b-k-1,2)
     assert A>=0 and P-A>=2
     if A: assert A>=Q(1,2)
     segments+=1
# Concave endpoint filling proof combinatorics on representative exact concave discrete costs.
alloc=0
for Qn in range(1,6):
 buckets={}
 for xs in product(range(5),repeat=Qn):
  z=sum(xs)
  # normalized area xs/4; 0 if ≤1/2, then concave positive quadratic.
  def psi(x):
   u=max(0,x-2);return u*(4-u)
  cost=sum(map(psi,xs))
  buckets[z]=min(buckets.get(z,cost),cost)
  alloc+=1
 for z,v in buckets.items():
  extra=max(0,z-2*Qn);k,x=divmod(extra,2)
  assert v==4*k+x*(4-x)
# actual published carrier strict comparison exact rational conditions
N,E=175,147
P=N-1
assert Q(2*E-3,2*P)>Q(1,2)
assert Q(3,40)>Q(4,P)
assert E>3
print('PASS exact count candidates',pcounts,'segments',segments,'absorption',absorb,'equality exceptions',exceptions,'relaxed area attainments',sharp,'bounded allocation controls',alloc)
