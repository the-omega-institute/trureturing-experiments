# Independent Fourier-Motzkin feasibility audit of exact signed cuts.
from fractions import Fraction as F
from itertools import combinations,product
from random import Random
rng=Random(2912)
C=dict(profiles=0,feasible=0,cuts=0,layer_tests=0)
def fm(rows,n):
 # exact inequality coefficients a·x≤b, eliminate last variable
 rows=[(tuple(map(F,a)),F(b))for a,b in rows]
 for k in range(n,0,-1):
  P=[(a,b)for a,b in rows if a[-1]>0];N=[(a,b)for a,b in rows if a[-1]<0];Z=[(a[:-1],b)for a,b in rows if a[-1]==0]
  Z += [(tuple(x/ap[-1]-y/an[-1]for x,y in zip(ap[:-1],an[:-1])),bp/ap[-1]-bn/an[-1])for ap,bp in P for an,bn in N]
  best={}
  for a,b in Z:
   if all(x==0 for x in a):
    if b<0:return False
    continue
   g=abs(next(x for x in a if x));a=tuple(x/g for x in a);b/=g
   best[a]=min(b,best.get(a,b))
  rows=list(best.items())
 return all(b>=0 for a,b in rows)
for n in range(2,6):
 for _ in range(40):
  E=list(combinations(range(n),2));rng.shuffle(E);E=E[:rng.randint(0,min(5,len(E)))];m=len(E)
  u=[F(rng.randint(0,5),3)for _ in E]
  if rng.randrange(2):
   w=[u[i]*F(rng.randrange(4),3)for i in range(m)];d=[sum(w[k]for k,e in enumerate(E)if i in e)for i in range(n)]
   if rng.randrange(3)==0:d[rng.randrange(n)]+=F(1,4)
  else:d=[F(rng.randint(-1,8),3)for _ in range(n)]
  rows=[]
  for k in range(m):
   a=[int(i==k)for i in range(m)];rows.append((a,u[k]));rows.append(([-v for v in a],0))
  for i in range(n):
   a=[int(i in e)for e in E];rows.append((a,d[i]));rows.append(([-v for v in a],-d[i]))
  a=fm(rows,m);b=True
  for s in product([-1,0,1],repeat=n):
   b &= sum(s[i]*d[i]for i in range(n))<=sum(u[k]*max(0,s[i]+s[j])for k,(i,j)in enumerate(E));C['cuts']+=1
  assert a==b;C['profiles']+=1;C['feasible']+=a
for _ in range(1000):
 a,b=[F(rng.randint(-30,30),rng.randint(1,9))for i in range(2)];levels=sorted({F(0),abs(a),abs(b)})
 s=F(0)
 for l,h in zip(levels,levels[1:]):
  t=(l+h)/2
  sign=lambda v: 1 if v>t else -1 if v<-t else 0
  s+=(h-l)*max(0,sign(a)+sign(b))
 assert s==max(0,a+b);C['layer_tests']+=1
print(C)
