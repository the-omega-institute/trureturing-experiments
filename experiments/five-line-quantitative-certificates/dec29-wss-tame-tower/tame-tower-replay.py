from itertools import product
from fractions import Fraction as Q
from random import Random
W=[[0,0,0,0,0],[0,0,-1,0,1],[0,0,0,-1,1],[0,1,-1,0,0],[0,1,0,-1,0]]
chi=[0,1,-1,-1,1]
counts=dict(cells=0,coefficients=0,refinement=0,determinants=0,bernoulli=0,growth=0,rootcontrols=0,synthetic=0)
def ck(ok,key):
 assert ok,key
 counts[key]+=1
def teich(a,p,k):
 return pow(a,p**(k-1),p**k)
def vp(a,p):
 if not a:return None
 z=0
 while a%p==0:a//=p;z+=1
 return z
def det(M):
 A=[row[:] for row in M];n=len(A);sgn=1;den=1
 if not n:return 1
 for k in range(n-1):
  if not A[k][k]:
   j=next((j for j in range(k+1,n) if A[j][k]),None)
   if j is None:return 0
   A[k],A[j]=A[j],A[k];sgn=-sgn
  a=A[k][k]
  for i in range(k+1,n):
   for j in range(k+1,n):
    x=a*A[i][j]-A[i][k]*A[k][j];assert x%den==0;A[i][j]=x//den
  for i in range(k+1,n):A[i][k]=0
  den=a
 return sgn*A[-1][-1]
def circ(c):
 n=len(c)
 return [[c[(i-j)%n] for j in range(n)]for i in range(n)]
# Independent CRT signed mass and coefficient regrouping against literal cosets.
def coeff(p,n,k):
 M=p**n;N=M//p; K=p**k;u=1+p
 out=[0]*N; c2=[0]*N
 ell={};x=1
 for j in range(N):ell[x]=j;x=x*u%M
 assert len(ell)==N
 for b in range(1,M):
  if b%p==0:continue
  a=b%p;o=teich(a,p,n)
  j=(-ell[b*pow(o,-1,M)%M])%N
  wt=W[M%5][b%5]
  literal=0
  for t in range(5):
   v=b+M*t
   t2=next(s for s in range(5) if (b+M*s)%5==3*v%5)
   literal+=chi[v%5]*(t-t2)
  ck(literal==-10*wt,'cells')
  out[j]=(out[j]+wt*pow(teich(a,p,k),-1,K))%K
 for j in range(N):
  for a in range(1,p):
   b=teich(a,p,n)*pow(u,-j,M)%M
   c2[j]=(c2[j]+W[M%5][b%5]*pow(teich(a,p,k),-1,K))%K
  ck(out[j]==c2[j],'coefficients')
 return out
# Resultant via Sylvester matrix, independent of multiplication-on-cyclic-basis construction.
def res_sylv(a,b):
 a=a[::-1];b=b[::-1];m=len(a)-1;n=len(b)-1
 B=[]
 for i in range(n):B.append([0]*i+a+[0]*(n-1-i))
 for i in range(m):B.append([0]*i+b+[0]*(m-1-i))
 return det(B)
for p,nmax in [(3,4),(7,3),(11,2),(13,2),(17,2),(19,2)]:
 for k in [1,2,4]:
  K=p**k;prev=None
  for n in range(1,nmax+1):
   c=coeff(p,n,k);N=len(c)
   if prev is not None:
    red=[sum(c[j] for j in range(i,N,len(prev)))%K for i in range(len(prev))]
    ck(red==prev,'refinement')
   prev=c
   # Actual known nonexceptional benchmark primes, no search.
   if N<=49:
    D=det(circ(c));S=res_sylv([-1]+[0]*(N-1)+[1],c)
    ck((D-S)%K==0,'determinants')
   if n==1:
    # Character sum with extra p-adic precision for dividing by 5p.
    num=sum(chi[x%5]*pow(teich(x%p,p,k+1),-1,p**(k+1))*x for x in range(1,5*p) if x%p)
    num%=p**(k+1);assert num%p==0
    v=(-num//p*pow(5,-1,K))%K
    ck(c[0]==v,'bernoulli')
# Independent growth with rational beta roots: exact binomial powers.
rng=Random(12290005)
for p in [3,7,11,13]:
 for lam in range(1,13):
  R=0
  while (p-1)*p**R<=lam:R+=1
  for z in range(3):
   vals=[]
   for _ in range(lam):
    b=p**rng.randint(1,3)*rng.choice([1,2,4,5])
    if b%p==0 and b:vals.append(b)
   old=0
   for r in range(R+3):
    q=sum(vp((1+b)**(p**r)-1,p) for b in vals)
    if r>R:ck(q-old==lam,'growth')
    old=q
# Exact ramified synthetic beta polynomial X^degree - p^D using companion-matrix powers.
def mm(A,B):
 n=len(A); return [[sum(A[i][k]*B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
def mpow(A,e):
 n=len(A);B=[[int(i==j) for j in range(n)]for i in range(n)]
 while e:
  if e&1:B=mm(B,A)
  A=mm(A,A);e//=2
 return B
for p in [3,7]:
 for degree in range(1,9):
  R=0
  while (p-1)*p**R<=degree:R+=1
  for D in [1,2]:
   G=[[int(i==j) for j in range(degree)]for i in range(degree)]
   for i in range(degree-1):G[i+1][i]+=1
   G[0][-1]+=p**D
   old=None
   for r in range(R+3):
    H=mpow(G,p**r)
    for i in range(degree):H[i][i]-=1
    d=det(H);assert d
    val=vp(d,p)
    if r>R:ck(val-old==degree,'synthetic')
    old=val
# Abstract recurrence controls including fractional starting valuations and tie jumps.
for p in [3,7,11,13,17]:
 for lam in range(1,50):
  R=0
  while (p-1)*p**R<=lam:R+=1
  x=Q(1,lam)
  for r in range(R):x=min(p*x,x+1)
  ck((p-1)*x>1,'rootcontrols')
print(counts)
