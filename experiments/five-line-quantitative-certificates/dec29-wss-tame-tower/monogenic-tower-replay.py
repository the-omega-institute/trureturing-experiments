from fractions import Fraction as F
from math import comb
from random import Random
rng=Random(12290019)
def v(a,p):
 if not a:return 10**9
 a=F(a);x=a.numerator;y=a.denominator;r=0
 while x%p==0:r+=1;x//=p
 while y%p==0:r-=1;y//=p
 return r
def smith_p(M,p):
 A=[list(map(F,row)) for row in M];m=len(A);n=len(A[0]);out=[]
 for k in range(min(m,n)):
  w,i,j=min((v(A[i][j],p),i,j) for i in range(k,m) for j in range(k,n))
  assert w<10**9
  A[k],A[i]=A[i],A[k]
  for row in A:row[k],row[j]=row[j],row[k]
  a=A[k][k];out.append(w)
  for i in range(k+1,m):
   b=A[i][k]/a;assert v(b,p)>=0
   for j in range(k+1,n):A[i][j]-=b*A[k][j]
  # remaining Schur complement, row and column operations over Z_p
 return out
def mm(A,B):
 n=len(A);return [[sum(A[i][k]*B[k][j] for k in range(n)) for j in range(n)]for i in range(n)]
def plus(A,B):return [[a+b for a,b in zip(x,y)]for x,y in zip(A,B)]
def scaled(a,A):return [[a*b for b in row]for row in A]
def eye(n):return [[int(i==j) for j in range(n)]for i in range(n)]
def power(A,k):
 R=eye(len(A))
 while k:
  if k&1:R=mm(R,A)
  A=mm(A,A);k//=2
 return R
def companion(f):
 d=len(f)-1;A=[[0]*d for _ in range(d)]
 for i in range(d-1):A[i+1][i]=1
 for i in range(d):A[i][-1]=-f[i]
 return A
def circulant(f,N):
 c=[0]*N
 for i,a in enumerate(f):
  for j in range(i+1):c[j%N]+=a*comb(i,j)*(-1)**(i-j)
 return [[c[(i-j)%N] for j in range(N)]for i in range(N)]
counts=dict(profiles=0,p_rank=0,circulant_smith=0,twist=0,binomial=0,all_smith_shift=0)
def ck(x,k):assert x,k;counts[k]+=1
for p in [3,7]:
 for d in range(1,9):
  for trial in range(2):
   f=[p*rng.randint(1,7) for _ in range(d)]+[1]
   H=companion(f);G=plus(eye(d),H);R=0
   while p**R<d:R+=1
   prev=None
   D=v(sum(a*p**i for i,a in enumerate(f)),p)
   for r in range(R+2):
    N=p**r
    A=plus(power(G,N),scaled(-1,eye(d)))
    s=smith_p(A,p)
    ck(sum(t>0 for t in s)==min(d,N),'p_rank')
    if N<=27:
     s2=smith_p(circulant(f,N),p)
     ck([x for x in s if x>0]==[x for x in s2 if x>0],'circulant_smith')
    ck(min(D,v((1+p)**N-1,p))==min(D,r+1),'twist')
    if r>=R:
     assert all(a%p==0 for row in A for a in row)
     U=eye(d)
     for j in range(2,p):U=plus(U,scaled(comb(p,j)//p,power(A,j-1)))
     B=power(A,p-1);assert all(z%p==0 for row in B for z in row)
     U=plus(U,[[z//p for z in row]for row in B])
     ck(all((U[i][j]-int(i==j))%p==0 for i in range(d)for j in range(d)) and
        scaled(p,mm(A,U))==plus(power(G,N*p),scaled(-1,eye(d))),'binomial')
     if r>R:ck(s==[x+1 for x in prev],'all_smith_shift')
    prev=s
   counts['profiles']+=1
print(counts)
