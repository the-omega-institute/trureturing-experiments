from functools import lru_cache
from math import gcd,lcm,prod
from collections import Counter
@lru_cache(None)
def factor(m):
 p=2;out=[]
 while p*p<=m:
  k=0
  while m%p==0:m//=p;k+=1
  if k:out.append((p,k))
  p+=1
 if m>1:out.append((m,1))
 return tuple(out)
def divisors(m):
 d=[1]
 for p,k in factor(m):d=[a*p**j for a in d for j in range(k+1)]
 return d
@lru_cache(None)
def phi(m):return prod((p-1)*p**(k-1) for p,k in factor(m))
@lru_cache(None)
def rank(m):
 if m==1:return 1
 a,b=0,1
 for z in range(1,m*m+1):
  a,b=b,(a+b)%m
  if a==0:return z
 raise AssertionError(m)
def F(n):
 a,b=0,1
 for _ in range(n):a,b=b,a+b
 return a
def vp(a,p):
 v=0
 while a%p==0:a//=p;v+=1
 return v
@lru_cache(None)
def H(m):return sum(phi(d)*rank(d) for d in divisors(m))
def direct(m):
 seen=set();hit=0;local=Counter();gap=0
 for x in range(m):
  for y in range(m):
   a=(x,y)
   if a in seen:continue
   cy=[];b=a
   while b not in seen:
    seen.add(b);cy.append(b);u,v=b;b=(v,(u+v)%m)
   assert b==a
   ix=[j for j,(u,v) in enumerate(cy) if not u]
   if ix:
    d=m//gcd(gcd(x,y),m);z=rank(d);hit+=len(cy);local[d]+=len(cy)
    for j,k in zip(ix,ix[1:]+[len(cy)+ix[0]]):
     assert k-j==z;gap+=1
 return hit,local,gap
N=0;G=0
for m in range(1,121):
 h,C,g=direct(m)
 assert h==H(m) and all(C[d]==phi(d)*rank(d) for d in divisors(m))
 N+=m*m;G+=g
print('direct initial pair controls',N,'actual zero gap checks',G)
def p_local_full(p,k):
 if p==2:return k<=2
 z=rank(p)
 return z==p+1 and (k==1 or vp(F(z),p)==1)
def full_class(m):
 fs=factor(m)
 if not fs:return True
 if not all(p_local_full(p,k) for p,k in fs):return False
 if len(fs)==1:return True
 if len(fs)!=2:return False
 (p,k),(q,j)=fs
 if p!=2 or k!=1:return False
 if q==3:return j==1
 assert rank(q)==q+1 and q%12 in (7,11)
 # Maximal-rank q congruence 7 or 43 mod60 means q≡1 mod3 (q≡3 mod4).
 return q%60 in (7,43)
for m in range(1,2001):
 fs=factor(m)
 assert rank(m)==lcm(*(rank(p**k) for p,k in fs))
 P=prod(p**(k-1)*(p+1) for p,k in fs)
 assert (H(m)==m*m)==(rank(m)==P)==full_class(m)
print('universal divisor classification checks',2000)
K=0
for p in range(3,210):
 if factor(p)!=((p,1),):continue
 z=rank(p);e=vp(F(z),p)
 for k in range(1,4):
  r=rank(p**k)
  assert H(p**k)-H(p**(k-1))==phi(p**k)*r
  assert r==z*p**max(0,k-e)
  K+=1
print('prime-power rank readout checks',K)
