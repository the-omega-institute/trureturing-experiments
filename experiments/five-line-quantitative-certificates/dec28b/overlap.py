from fractions import Fraction as Q
from itertools import product
from collections import Counter
import random
rng=random.Random(282)
panels=arrays=checks=0
for b in range(2,6):
  mask=(1<<b)-1;V=[x for x in range(1<<b) if x.bit_count()%2==0];H=[[x for x in range(1<<b) if x.bit_count()%2==e] for e in (0,1)]
  for rep in range(150):
    m=rng.randrange(0,4 if b<=4 else 3); A=rng.randrange(1<<b); B=rng.randrange(1<<b); F=[rng.randrange(1<<b) for _ in range(m)]
    counts=[]
    for e in (0,1):
      c=Counter((x[0]&A,x[-1]&B,tuple(int((x[j]^x[j+1])&f==0) for j,f in enumerate(F))) for x in product(H[e],repeat=m+1));counts.append(c);arrays+=len(V)**(m+1)
    if A|B!=mask:
      assert counts[0]==counts[1]
      panels+=1;continue
    K=A&B;T=B&~A;endA=[a for a in range(1<<b) if a&A==a];endB=[c for c in range(1<<b) if c&B==c]
    subs=[s for s in range(1<<b) if s&K==s]
    for z in product((0,1),repeat=m):
      def fhat(S):
        val=Q(1)
        for f,v in zip(F,z):
          val*=Q(sum((-1)**((S&d).bit_count()) for d in V if bool(d&f==0)==bool(v)),len(V))
        return val
      M={t:sum((-1)**((s&t).bit_count())*fhat(s) for s in subs)/len(subs) for t in subs}
      W={t:sum((-1)**((s&t).bit_count())*fhat(s^T) for s in subs)/len(subs) for t in subs}
      for a,c in product(endA,endB):
        t=(a^c)&K
        for e in (0,1):
          sign=(-1)**(e+a.bit_count()+(c&T).bit_count())
          p=Q(1,1<<b)*(M[t]+sign*W[t])
          assert counts[e][a,c,z]==p*len(V)**(m+1)
          checks+=1
    panels+=1
print('PASS',panels,arrays,checks)
