# Exact signed parity repair and actual observer distance controls.
from fractions import Fraction as F
from itertools import product
from random import Random
r=Random(2026122820)
panels=violated=obs=0
for n in range(3,13):
 odds=[u for u in product((0,1),repeat=n) if sum(u)%2]
 D=n if n%2 else n-1
 for _ in range(200):
  d=[F(r.randrange(13),12) for _ in range(n)]
  bad=[(u,1-sum(abs(x-y) for x,y in zip(d,u)))for u in odds]
  bad=[(u,de)for u,de in bad if de>0];assert len(bad)<=1
  panels+=1
  if not bad:continue
  u,de=bad[0];z=[abs(x-y) for x,y in zip(d,u)];t=de/(D-1)
  q=(1,)*D+(0,)*(n-D)
  law={tuple(int(i==j) for i in range(n)):z[j]+t*q[j] for j in range(n)}
  law[q]=-t
  assert sum(law.values())==1 and sum(max(-p,0)for p in law.values())==t
  assert all(sum(p*v[i]for v,p in law.items())==z[i] for i in range(n))
  assert all(sum(v)%2==1 for v in law)
  assert sum(z)==1-de and sum(x+de/n for x in z)==1
  violated+=1
for n in range(4,26,2):
 # inconsistent target all + except final -, exactly one error.
 rows=[]
 for e in range(1,n+1):
  g=(-1)**e
  rows.append(tuple(g if i<=e else -g for i in range(1,n+1)))
 for i in range(n):
  targets=(1 if i<n-1 else -1)
  vals=[(x,y)for x,y in product((-1,1),repeat=2)]
  q=[F(sum((row[i],row[(i+1)%n])==v for row in rows),n) for v in vals]
  p=[F(1,2) if x*y==targets else F(0) for x,y in vals]
  assert sorted(q)==[0,F(1,n),F(1,2)-F(1,n),F(1,2)]
  for k in range(1,9):
   a=[x**k for x in p];b=[x**k for x in q];a.append(1-sum(a));b.append(1-sum(b))
   tv=sum(abs(x-y)for x,y in zip(a,b))/2
   assert tv==F(1,2)**k-(F(1,2)-F(1,n))**k;obs+=1
print('negative repair and actual cycle TV PASS',panels,violated,obs)
