# Independent finite signed-cell and local cyclotomic norm controls.
from fractions import Fraction as F
from math import comb,gcd
W=[[0]*5,[0,0,-1,0,1],[0,0,0,-1,1],[0,1,-1,0,0],[0,1,0,-1,0]]
C=dict(panels=0,cells=0,norms=0,grouped_values=0,fib=0,refinements=0)
def vp(x,p):
 if not x:return 1000000
 v=0
 while x%p==0:v+=1;x//=p
 return v
def det(A):
 A=[r[:] for r in A];n=len(A);sg=1;d=1
 for k in range(n-1):
  i=next((j for j in range(k,n)if A[j][k]),None)
  if i is None:return 0
  if i!=k:A[i],A[k]=A[k],A[i];sg=-sg
  q=A[k][k]
  for i in range(k+1,n):
   for j in range(k+1,n):
    v=q*A[i][j]-A[i][k]*A[k][j];assert v%d==0;A[i][j]=v//d
   A[i][k]=0
  d=q
 return sg*A[-1][-1]
def poly_mul(a,b,P):
 e=len(P)-1;c=[0]*(2*e-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 for i in range(len(c)-1,e-1,-1):
  for j in range(e):c[i-e+j]-=c[i]*P[j]
 return c[:e]
def cells(p,k,R,tame_exp):
 n=p**k;M=p*n;mod=p**R
 powers={pow(1+p,a,M):a for a in range(n)}
 B=[0]*n;B2=[0]*n;seen=set()
 for b in range(1,M):
  if b%p==0:continue
  t=pow(b%p,p**(k),M);principal=b*pow(t,-1,M)%M;a=powers[principal]
  tau=pow(b%p,p**(R-1),mod);B[a]=(B[a]+W[M%5][b%5]*pow(tau,-tame_exp,mod))%mod
 for t in range(1,p):
  tauM=pow(t,p**k,M);tau=pow(t,p**(R-1),mod)
  for a in range(n):
   b=tauM*pow(1+p,a,M)%M;assert b and b not in seen;seen.add(b)
   B2[a]=(B2[a]+W[M%5][b%5]*pow(tau,-tame_exp,mod))%mod
 assert B==B2 and len(seen)==M-M//p;C['cells']+=len(seen);return B
def fib(n):
 a,b=0,1
 for _ in range(n):a,b=b,a+b
 return a
for p,k in [(3,1),(3,2),(3,3),(7,1),(7,2),(11,1)]:
 R=12;mod=p**R;n=p**k;h=n//p;e=(p-1)*h
 P=[sum(comb(j*h,i)for j in range(p)if j*h>=i)for i in range(e+1)]
 # Degree 42 or smaller: exact determinant with integer entries.
 for t in range(1,p):
  if gcd(t,p-1)!=1:continue
  B=cells(p,k,R,t)
  D=[(B[i]-B[i%h+(p-1)*h])%mod for i in range(e)]
  A=[sum(comb(j,i)*D[j]for j in range(i,e))%mod for i in range(e)]
  grade=min(e*vp(v,p)+i for i,v in enumerate(A))
  if grade<R:
   cols=[poly_mul(A,[int(i==j)for i in range(e)],P)for j in range(e)]
   norm=det([[cols[j][i]for j in range(e)]for i in range(e)])
   assert vp(norm,p)==grade;C['norms']+=1
 if 1:
  B=cells(p,k,k+1,1);mod0=p**(k+1);M=p**(k+2);Lp={pow(1+p,i,M):i for i in range(p**(k+1))}
  for x in [0,p,2*p,-p]:
   a=sum(B[i]*pow(1+x,-i,mod0)for i in range(n))%mod0
   b=0
   for z in range(1,M):
    if z%p==0:continue
    tau=pow(z%p,p**(k+1),M);ell=Lp[z*pow(tau,-1,M)%M]
    b+=W[M%5][z%5]*pow(tau,-1,mod0)*pow(1+x,-ell,mod0);C['refinements']+=1
   assert a==b%mod0;C['grouped_values']+=1
   if x==p:
    chi=1 if p%5 in [1,4]else -1;q=p-chi;f=fib(q)
    ans=F(0)
    for j in range(k+3):ans+=F(chi*f,p)*F((-1)**j*comb(2*j,j)*5**j*f**(2*j),16**j*(2*j+1))
    assert ans.denominator%p!=0
    assert ans.numerator*pow(ans.denominator,-1,mod0)%mod0==a;C['fib']+=1
 C['panels']+=1
print(C)
