from collections import Counter
from functools import lru_cache
from itertools import product
from math import gcd,lcm,prod
from random import Random
def factors(m):
 d=2;out=[]
 while d*d<=m:
  k=0
  while m%d==0:m//=d;k+=1
  if k:out.append((d,k))
  d+=1
 if m>1:out.append((m,1))
 return out
def prime(p):return p>1 and factors(p)==[(p,1)]
def vp(x,p):
 if x==0:return 10**9
 x=abs(x);k=0
 while x%p==0:x//=p;k+=1
 return k
@lru_cache(None)
def rankdepth(p):
 a,b=0,1;z=0
 while True:
  a,b=b,a+b;z+=1
  if a%p==0:return z,vp(a,p)
@lru_cache(None)
def safe(p):
 z,_=rankdepth(p);a,b=0,1;forbidden=set()
 for i in range(1,z):
  a,b=b,(a+b)%p
  prev=(b-a)%p
  forbidden.add(-prev*pow(a,-1,p)%p)
 assert len(forbidden)==z-1 and 0 in forbidden and 1 in forbidden
 return frozenset(range(p))-forbidden
def local_period(p,k,r):
 if r%p not in safe(p):return 0
 z,e=rankdepth(p);s=min(k,vp(r*r-r-1,p))
 return 1 if s==k else z*p**max(0,k-s-e)
def local_hist(p,k):
 z,e=rankdepth(p);n=p+1-z;h=Counter()
 if n==0:return h
 if p==5:
  assert z==5 and e==1 and n==1
  h[5**(k-1)]=5**(k-1);return h
 if p%5 in (2,3):
  h[z*p**max(0,k-e)]=n*p**(k-1);return h
 assert p%5 in (1,4) and n>=2
 h[1]=2
 if n>2:h[z*p**max(0,k-e)]+=(n-2)*p**(k-1)
 for s in range(1,k):h[z*p**max(0,k-s-e)]+=2*(p-1)*p**(k-s-1)
 return h
def direct(m):
 # Deliberately use only the actual map, no recurrence formula or local classification.
 nex={r:(1+pow(r,-1,m))%m for r in range(m) if gcd(r,m)==1}
 visited=set();answer={}
 for r in nex:
  if r in visited:continue
  path=[];index={};a=r
  while a in nex and a not in visited and a not in index:
   index[a]=len(path);path.append(a);a=nex[a]
  if a in index:
   cc=path[index[a]:]
   assert index[a]==0
   for t in cc:answer[t]=len(cc)
  visited.update(path)
 return answer
def combine(fs):
 h=Counter({1:1})
 for p,k in fs:
  nh=Counter()
  for a,x in h.items():
   for b,y in local_hist(p,k).items():nh[lcm(a,b)]+=x*y
  h=nh
 return h
mods=set(range(2,401))
for p in range(2,122):
 if not prime(p):continue
 m=p
 while m<=25000:mods.add(m);m*=p
N=R=C=0;sc=ic=pc=0
for m in sorted(mods):
 fs=factors(m);D=direct(m);H=Counter(D.values());G=combine(fs)
 assert H==G
 assert len(D)==prod((p+1-rankdepth(p)[0])*p**(k-1) for p,k in fs)
 for r in range(m):
  local=[local_period(p,k,r) for p,k in fs]
  expect=lcm(*local) if all(local) else 0
  assert expect==D.get(r,0)
  R+=1
 assert all(v%t==0 for t,v in G.items())
 C+=sum(v//t for t,v in G.items());N+=1
 if len(fs)==1:
  p,k=fs[0]
  if p==5:pc+=1
  elif p%5 in (1,4):sc+=1
  else:ic+=1
print('PASS moduli',N,'residue classification',R,'exact cycles',C,'prime powers',sc,ic,pc)
print('m25 cycle',[(r,t) for r,t in sorted(direct(25).items())])
# actual direct recurrence identity for safe points, including arbitrary indices.
rng=Random(20270102);checks=0
for _ in range(1500):
 m=rng.choice(sorted(mods));D=direct(m)
 if not D:continue
 r=rng.choice(list(D));t=rng.randrange(1,4*D[r]+1)
 X,Y=1,r;a,b=0,1
 for n in range(t):
  X,Y=Y,(X+Y)%m
  a,b=b,(a+b)%m
 assert gcd(X,m)==1 and gcd(Y,m)==1
 val=Y*pow(X,-1,m)%m
 assert (val-r)%m==(-a*(r*r-r-1)*pow(X,-1,m))%m
 assert (val==r)==(t%D[r]==0)
 checks+=1
print('PASS actual recurrence identity',checks)
