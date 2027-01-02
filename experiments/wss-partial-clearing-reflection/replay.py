"""Exact actual reflected-pole WSS matrix replay, no sampled density inference."""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
def mod(x,p):
 x=F(x);return x.numerator*pow(x.denominator,-1,p)%p
def rank(A,p):
 A=[r[:]for r in A];n=len(A);r=0
 for j in range(len(A[0])if A else 0):
  i=next((i for i in range(r,n)if A[i][j]%p),None)
  if i is None:continue
  A[r],A[i]=A[i],A[r];v=pow(A[r][j]%p,-1,p)
  for i in range(r+1,n):
   if A[i][j]%p:
    t=A[i][j]*v%p;A[i]=[(a-t*b)%p for a,b in zip(A[i],A[r])]
  r+=1
  if r==n:break
 return r
def primes(n):return [p for p in range(17,n+1)if all(p%d for d in range(2,isqrt(p)+1))]
@lru_cache(None)
def terms(d,c,u,opp):return tuple(abs(d*j-c)for j in range(-u-1,u+2)if (j-u-opp)%2==0 and abs(d*j-c)<d*u)
@lru_cache(None)
def D(a,j,k):
 c,opp=(2,1)if k else (1,0)
 return sum((F(3,e)**j for e in terms(3,1,a,0)),F(0))-sum((F(5,e)**j for e in terms(5,c,a,opp)),F(0))
@lru_cache(None)
def S(a,b,k):
 if a>b:return S(b,a,k)
 return D(a,2,k)/F(2*a) if a==b else (D(a,1,k)-D(b,1,k))/F(b*b-a*a)
def weight(a,L,p,k):
 outer=max(F(a)+F(2*L,3),F(a,2)+F(2*L,3))if a%2 else F(a)+F(4*L,3)
 c,opp=(2,1)if k else (1,0)
 return int(p<=outer or any(e%p==0 for e in terms(3,1,a,0)+terms(5,c,a,opp)))
def invsmall(B,p):
 if len(B)==1:return [[pow(B[0][0],-1,p)]]
 a,b=B[0];c,d=B[1];v=pow((a*d-b*c)%p,-1,p)
 return [[d*v%p,-b*v%p],[-c*v%p,a*v%p]]

from math import gcd,lcm
def rho(a,j,k,p):
 c,opp=(2,1)if k else(1,0)
 return sum((F(3,e//p)**j for e in terms(3,1,a,0)if e%p==0),F(0))-sum((F(5,e//p)**j for e in terms(5,c,a,opp)if e%p==0),F(0))
def nullspace(A,n,p):
 A=[r[:]for r in A];v=0;piv=[]
 for j in range(n):
  row=next((i for i in range(v,len(A))if A[i][j]%p),None)
  if row is None:continue
  A[v],A[row]=A[row],A[v];u=pow(A[v][j]%p,-1,p);A[v]=[x*u%p for x in A[v]]
  for i in range(len(A)):
   if i!=v and A[i][j]:
    u=A[i][j];A[i]=[(x-u*y)%p for x,y in zip(A[i],A[v])]
  piv.append(j);v+=1
  if v==len(A):break
 basis=[]
 for j in range(n):
  if j in piv:continue
  z=[0]*n;z[j]=1
  for i,pj in enumerate(piv):z[pj]=-A[i][j]%p
  basis.append(z)
 return basis
panels=entries=blocks=blockentries=scaled=unscaled=mutual=combs=combpairs=positive=0
for L in (45,60,90,120,150):
 I=list(range(1,4*L//3+1,2))+list(range(2,2*L//3+1,2));assert len(I)==L
 for p in primes(L):
  if not 2*L<3*p<=3*L or p*p<=10*L:continue
  for k in (0,1):
   shape1=(p%5 in(1,4))!=bool(k);cap=F(1,5)if shape1 else F(1,3)
   w={a:weight(a,L,p,k)for a in I};U=[a for a in I if not w[a]]
   assert all(a%2 and a<p-F(2*L,3) and a%p for a in U)
   centers=[a for a in I if a%2==0 and 0<a<cap*p]
   groups=[];factors={a:F(1)for a in I};arrays=None;seen=set()
   for a in centers:
    J=[p-a,a,p+a];assert len(set(J))==3 and all(x in I and x%p and w[x]==1 for x in J)
    assert set(x for x in I if (x*x-a*a)%p==0)==set(J)
    assert not set(J)&seen;seen.update(J)
    u=[rho(x,1,k,p)for x in J];v=[rho(x,2,k,p)for x in J]
    assert u[0]==u[2] and v[0]==v[2] and u[1]==v[1]==0
    if arrays is None:arrays=u,v
    assert arrays==(u,v)
    h=[D(x,1,k)-u[i]/p for i,x in enumerate(J)]
    assert mod(h[0]-h[2],p)==0
    z=[u[0],v[0],u[0]]if u[0] or v[0] else [0,1,0]
    l=lcm(*(F(x).denominator for x in z));z=[int(x*l)for x in z];d=gcd(*z);z=[x//d for x in z]
    assert gcd(*z)==1 and z==z[::-1]
    H=[[F(u[i]-u[j],j-i)if i!=j else (-1 if i==0 else 1)*v[i]for j in range(3)]for i in range(3)]
    assert all(sum(H[i][j]*z[j]for j in range(3))==0 for i in range(3))
    G=[[F(h[i]-h[j],j-i)if i!=j else F(0)for j in range(3)]for i in range(3)]
    for i,x in enumerate(J):factors[x]=1+F((i-1)*p,2*a)
    groups.append((a,J,z,H,G));blocks+=1
   # Actual full cleared matrix after unit normalizations and selected scaling.
   MM={}
   for a in I:
    for b in I:
     q=S(a,b,k)*p**(w[a]+w[b])
     if a%p==0:q*=2*a  # explicitly never divide zero-square row by 2a
     MM[a,b]=mod(q*factors[a]*factors[b],p*p);entries+=1
     if w[a] and w[b] and (a*a-b*b)%p:assert MM[a,b]%p==0
   for a,J,z,H,G in groups:
    for i,x in enumerate(J):
     for j,y in enumerate(J):
      assert 2*a*MM[x,y]%(p*p)==mod(H[i][j]+p*G[i][j],p*p);blockentries+=1
   def pair(X,z,Y,v):return sum(a*b*MM[x,y]for x,a in zip(X,z)for y,b in zip(Y,v))
   for a,J,z,H,G in groups:
    for b in I:
     v=pair(J,z,[b],[1]);vv=pair([b],[1],J,z)
     if w[b]:assert v%p==vv%p==0;scaled+=2
     else:assert v%p==vv%p;unscaled+=1
    for b,Y,v,_,_ in groups:
     assert pair(J,z,Y,v)%(p*p)==0;mutual+=1
   C=[[pair(J,z,[b],[1])%p for a,J,z,H,G in groups]for b in U]
   ker=nullspace(C,len(groups),p)
   assert len(ker)>=max(0,len(groups)-len(U))
   assert all(sum(row[j]*v[j]for j in range(len(groups)))%p==0 for row in C for v in ker)
   V=[]
   for v in ker:
    coeff={x:0 for x in I}
    for c,(a,J,z,H,G) in zip(v,groups):
     for x,t in zip(J,z):coeff[x]+=c*t
    X=[x for x in I if coeff[x]];Z=[coeff[x]for x in X]
    assert X
    assert all(pair(X,Z,[b],[1])%p==pair([b],[1],X,Z)%p==0 for b in I)
    V.append((X,Z));combs+=1
   assert rank([[dict(zip(X,Z)).get(x,0)%p for x in I]for X,Z in V],p)==len(V)
   for X,Z in V:
    for Y,W in V:assert pair(X,Z,Y,W)%(p*p)==0;combpairs+=1
   positive+=int(len(ker)>0);panels+=1
assert positive>0 and combs>0
print('PASS',panels,'actual partial-clearing panels;',entries,'full integral entries;',blocks,'whole selected blocks;',blockentries,'p² block formulas;',scaled,'scaled contacts;',unscaled,'unscaled symmetric contacts;',mutual,'p² individual pairings;',combs,'independent contact-null combinations;',combpairs,'p² combination pairings;',positive,'strict-gain panels')
# Exact disjoint prime range and retuned density arithmetic.
areas=[]
for cap in (F(1,5),F(1,3)):
 l=F(2,3);r=min(F(1),l/(1-cap))
 ans=l*(r-l)-(1-cap)*(r*r-l*l)/2
 assert ans>=0;areas.append(ans)
C=sum(areas)/2;assert areas==[F(1,90),F(1,27)] and C==F(13,540)
H=F(4861979401447321565026384690618811,1353474472921637572665409536000000)
D=F(597288701044557578327985152181,105165071711082950479052800000)
B=F(661,1638);G=F(89,27);fixed=F(77,250)+F(69041,10**6)
ans=(H+B-G+fixed+C)/D;cls=(F(8,3)-G+B+fixed+C)/5
assert ans==F(10427254840868758839100897466772509,53809739077104192231568182359986290)>F(1937,10000)
assert cls==F(47782193,1365000000)>F(7,200)
print('PASS exact extra area and global/classwise fractions',C,ans,cls)
