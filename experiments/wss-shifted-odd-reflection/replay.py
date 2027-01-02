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

def dist(x,parity):
 from math import floor
 return min(abs(x-k)for k in range(floor(x)-3,floor(x)+4)if k%2==parity)
panels=blocks=shifted=actual_entries=contacts=mutual=extra=0
for L in (60,90,120,150,180):
 I=list(range(1,4*L//3+1,2))+list(range(2,2*L//3+1,2));II=set(I)
 for p in primes(2*L//3):
  if p*p<=10*L:continue
  r=F(2*L,3*p)
  assert r>=1
  for k in (0,1):
   shape1=(p%5 in(1,4))!=bool(k)
   assert all(weight(x,L,p,k)==1 for x in I)
   for e in (0,1):
    cap=(F(2,3)if shape1 else F(2,5))if e else (F(1,5)if shape1 else F(1,3))
    width=min(cap,dist(r,1 if e else 0),dist(2*r,0 if e else 1))
    centers=[a for a in I if a%2==e and 0<a<p*width]
    if not centers:continue
    J=sorted(i for i in range(-int(2*r)-2,int(2*r)+3) if abs(centers[0]+i*p) in II)
    assert J==[-i for i in J[::-1]] and 0 in J
    seen=set();arrays=None;groups=[];fac={x:F(1)for x in I};z=None
    for a in centers:
     X=[abs(a+i*p)for i in J]
     assert set(X)==set(x for x in I if (x*x-a*a)%p==0)
     assert not set(X)&seen;seen.update(X)
     u=[rho(x,1,k,p)for x in X];w=[rho(x,2,k,p)for x in X]
     assert u==u[::-1] and w==w[::-1] and u[J.index(0)]==w[J.index(0)]==0
     if arrays is None:arrays=u,w
     assert arrays==(u,w)
     h=[D(x,1,k)-u[i]/p for i,x in enumerate(X)]
     assert all(mod(x-y,p)==0 for x,y in zip(h,h[::-1]))
     H=[[F(u[i]-u[j],J[j]-J[i])if i!=j else (-1 if J[i]<0 else 1)*w[i]for j in range(len(J))]for i in range(len(J))]
     G=[[F(h[i]-h[j],J[j]-J[i])if i!=j else F(0)for j in range(len(J))]for i in range(len(J))]
     if z is None:
      m=len(J)//2
      mat=[[mod(H[i][j]+(H[i][-1-j]if j<m else 0),p)for j in range(m+1)]for i in range(len(J))]
      ker=nullspace(mat,m+1,p);assert ker
      v=ker[0];z=v+v[-2::-1];assert z==z[::-1] and any(z)
      assert all(mod(sum(x*y for x,y in zip(row,z)),p)==0 for row in H)
     for i,x in zip(J,X):fac[x]=1+F(i*p,2*a)
     groups.append((a,X,H,G));blocks+=1;shifted+=int(2*a>p);extra+=int(e and a>F(2*p,5))
    MM={}
    def entry(x,y):
     v=(x,y)
     if v not in MM:
      q=p*p*S(x,y,k)*fac[x]*fac[y]
      if x%p==0:q*=2*x
      MM[v]=mod(q,p*p)
     return MM[v]
    for a,X,H,G in groups:
     for i,x in enumerate(X):
      for j,y in enumerate(X):
       assert 2*a*entry(x,y)%(p*p)==mod(H[i][j]+p*G[i][j],p*p);actual_entries+=1
     for b in I:
      assert sum(c*entry(x,b)for x,c in zip(X,z))%p==0
      assert sum(c*entry(b,x)for x,c in zip(X,z))%p==0
      contacts+=2
     for b,Y,_,_ in groups:
      assert sum(c*d*entry(x,y)for x,c in zip(X,z)for y,d in zip(Y,z))%(p*p)==0;mutual+=1
    panels+=1
assert shifted>0 and extra>=shifted
print("PASS actual panels",panels,"blocks",blocks,"shifted > p/2",shifted,"extra beyond 2/5",extra,"block entries",actual_entries,"full contacts",contacts,"p² mutual",mutual)

from fractions import Fraction as F
from math import floor

def dist(x,parity):
 return min(abs(x-k) for k in range(floor(x)-3,floor(x)+4) if k%2==parity)

def widths(x,high):
 wo=min(F(2,3) if high else F(2,5),dist(x,1),dist(2*x,0))
 we=min(F(1,5) if high else F(1,3),dist(x,0),dist(2*x,1))
 return max(wo,we)

# affine candidates on elementary segments with all distance corners.
def piece(a,b,high,old=False):
 c=(a+b)/2
 def affine(f):
  fa,fb=f(a),f(b)
  m=(fb-fa)/(b-a);return m,fa-m*a
 D1=affine(lambda x:dist(x,1));D2=affine(lambda x:dist(2*x,0))
 E1=affine(lambda x:dist(x,0));E2=affine(lambda x:dist(2*x,1))
 C=[(0,F(2,5) if old or not high else F(2,3)),D1,D2,(0,F(1,5) if high else F(1,3)),E1,E2]
 cuts={a,b}
 for m,q in C:
  for n,r in C:
   if m!=n:
    v=(r-q)/(m-n)
    if a<v<b: cuts.add(v)
 cuts=sorted(cuts)
 for l,r in zip(cuts,cuts[1:]):
  x=(l+r)/2
  M=min(C[:3],key=lambda z:z[0]*x+z[1])
  N=min(C[3:],key=lambda z:z[0]*x+z[1])
  m,c=max(M,N,key=lambda z:z[0]*x+z[1])
  yield l,r,m,c

def integrate(old):
 ans=F(0); cnt=0
 for k in range(2,82):
  a,b=F(k,2),F(k+1,2)
  for high in (False,True):
   for l,r,m,c in piece(a,b,high,old):
    ans+=F(2,9)*(m/l-m/r+c/(2*l*l)-c/(2*r*r));cnt+=1
 return ans,cnt

old,n=integrate(True);new,m=integrate(False)
print('old',float(old),old,'segments',n)
print('new',float(new),new,'segments',m)
print('extra',float(new-old),new-old)
G=F(89,27);B=F(661,1638);H=F(4861979401447321565026384690618811,1353474472921637572665409536000000);Fden=F(597288701044557578327985152181,105165071711082950479052800000)
lo=F(0)
for k in [1000000]:
 lo=F(floor(new*k),k)
v=(H+B-G+F(77,250)+lo+F(13,540))/Fden
print('new lower',lo,float(v),v)
print('classwise',float((F(8,3)-G+B+F(77,250)+lo+F(13,540))/5))

assert old>F(69041,1000000) and new>F(73371,1000000)
assert lo==F(73371,1000000)
assert v==F(10468278652143013673928386029808669,53809739077104192231568182359986290)>F(1945,10000)
assert (F(8,3)-G+B+F(77,250)+lo+F(13,540))/5>F(358,10000)
print("PASS exact updated density lower")
