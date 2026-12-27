from itertools import product
from collections import Counter
from fractions import Fraction as Q
import random
rng=random.Random(2812)
panels=arrays=tokens=paths=0
def replay(b,A,F):
    global panels,arrays,tokens,paths
    B=((1<<b)-1)^A
    laws=[[x for x in range(1<<b) if x.bit_count()%2==e] for e in (0,1)]
    q=[Q(1,2**min(f.bit_count(),b-1)) for f in F]
    actual=[]
    for e in (0,1):
        c=Counter()
        for x in product(laws[e],repeat=len(F)+1):
            z=tuple(int((x[j]^x[j+1])&f==0) for j,f in enumerate(F))
            c[(x[0]&A,x[-1]&B,z)]+=1
            arrays+=1
        actual.append(c)
        for a in range(1<<b):
          if a&A!=a:continue
          for z in product((0,1),repeat=len(F)):
            prob=Q(1);coef=Q(1)
            for f,v,p in zip(F,z,q):
                prob*=p if v else 1-p
                if (A&f)!=A and (B&f)!=B:coef=0
                elif not v:
                    if p==1:coef=0
                    else:coef*=-p/(1-p)
            for d in range(1<<b):
              if d&B!=d:continue
              sign=(-1)**(e+a.bit_count()+d.bit_count())
              expected=prob*Q(1,1<<b)*(1+sign*coef)
              assert expected*len(laws[e])**(len(F)+1)==c[(a,d,z)]
              tokens+=1
    keys=actual[0].keys()|actual[1].keys()
    tv=Q(sum(abs(actual[0][k]-actual[1][k]) for k in keys),2*len(laws[0])**(len(F)+1))
    exp=Q(1)
    for f,p in zip(F,q): exp*=2*p if f&A==A or f&B==B else 0
    assert tv==exp,(b,A,F,tv,exp)
    panels+=1
for b in range(2,4):
  for A in range(1,(1<<b)-1):
    for m in range(4):
      for F in product(range(1<<b),repeat=m):replay(b,A,F)
for i in range(300):
  b=rng.choice((4,5));A=rng.randrange(1,(1<<b)-1);m=rng.randrange(1,4 if b==4 else 3)
  replay(b,A,[rng.randrange(1<<b) for _ in range(m)])
print('PASS',panels,'menus',arrays,'raw panels',tokens,'token checks')
