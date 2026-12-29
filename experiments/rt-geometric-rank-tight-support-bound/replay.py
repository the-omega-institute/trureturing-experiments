"""Exact tridiagonal rank transformation and algebraic support-sharpness controls."""
from fractions import Fraction as F
from random import Random
from itertools import combinations
import sympy as sp
rng=Random(29019)
def rank(A):
 A=[list(map(F,row))for row in A];i=0
 for j in range(len(A[0])):
  k=next((k for k in range(i,len(A))if A[k][j]),None)
  if k is None:continue
  A[i],A[k]=A[k],A[i];d=A[i][j];A[i]=[a/d for a in A[i]]
  for k in range(i+1,len(A)):
   d=A[k][j];A[k]=[a-d*b for a,b in zip(A[k],A[i])]
  i+=1
  if i==len(A):break
 return i
def diffcong(K):
 s=len(K);T=[[F(0)for j in range(s)]for i in range(s)]
 for i in range(s):
  for j in range(s):
   T[i][j]=K[i][j]-(K[i+1][j]if i<s-1 else 0)-(K[i][j+1]if j<s-1 else 0)+(K[i+1][j+1]if i<s-1 and j<s-1 else 0)
 return T
panels=0;entries=0;nonzero=0;ties=0
for _ in range(900):
 s=rng.randrange(2,13);t=F(rng.randrange(40,99),100)
 h=sorted(F(rng.randrange(1,30),10)for i in range(s));ties+=len(set(h))<s
 C=[[F(rng.randrange(100,180),100)if i==j else t*h[max(i,j)]/h[min(i,j)]for j in range(s)]for i in range(s)]
 K=[[h[i]*h[j]*C[i][j]for j in range(s)]for i in range(s)]
 T=diffcong(K)
 for i in range(s):
  for j in range(s):
   if abs(i-j)>1:assert T[i][j]==0
   if j==i+1:assert T[i][j]==t*h[j]**2-K[j][j]<0;nonzero+=1
   entries+=1
 assert rank(T)==rank(C)>=s-1
 G=[[C[i][j]-1 for j in range(s)]for i in range(s)];assert rank(G)>=s-2
 panels+=1
print('arbitrary geometric rank panels',panels,'entries',entries,'strict tridiag offdiags',nonzero,'with gauge ties',ties)
# Sharpness generalized eigenvalue exact root isolation. Rational h,z
# and complete graph L0,L1, restricted to a rational difference basis.
def laps(s,h):
 z=[1/x for x in h]
 L0=[[F(0)for j in range(s)]for i in range(s)];L1=[[F(0)for j in range(s)]for i in range(s)]
 for i,j in combinations(range(s),2):
  for L,w in [(L0,z[i]*z[j]),(L1,z[i]**2)]:
   L[i][i]+=w;L[j][j]+=w;L[i][j]-=w;L[j][i]-=w
 return z,L0,L1
def tosp(A):return sp.Matrix([[sp.Rational(v.numerator,v.denominator)for v in row]for row in A])
def tof(v):return F(int(sp.numer(v)),int(sp.denom(v)))
roots=0;degree=0;routes=0;caps=0;zero_ties=0
for s in range(3,12):
 eps=F(1,100*s);h=[1+eps*F(i,s-1)for i in range(s)];z,L0,L1=laps(s,h)
 B=sp.zeros(s,s-1)
 for i in range(s-1):B[i,i]=1;B[s-1,i]=-1
 Q0=B.T*tosp(L0)*B;Q1=B.T*tosp(L1)*B
 assert all(Q0[:i,:i].det()>0 and Q1[:i,:i].det()>0 for i in range(1,s))
 x=sp.Symbol('t')
 # characteristic det(tI-Q1^-1 Q0), roots of generalized pencil
 poly=sp.Poly((Q1.inv()*Q0).charpoly(x).as_expr(),x)
 intervals=poly.intervals(eps=sp.Rational(1,10**14))
 assert sum(mult for _,mult in intervals)==s-1
 (lo,hi),mult=intervals[0];assert mult==1
 lo,hi=tof(lo),tof(hi);assert F(1,1+eps)<=lo<=hi<1
 # Complete PSD boundary proof uses exact generalized eigenvalue, not
 # midpoint substitution. At rational endpoints check algebraic
 # identities (NOT assert endpoints actual optimal).
 for t in {lo,hi,(lo+hi)/2}:
  C=[[F(0)if i==j else t*h[max(i,j)]/h[min(i,j)]for j in range(s)]for i in range(s)]
  for i in range(s):C[i][i]=1-sum((C[i][j]-1)*z[j]/z[i]for j in range(s)if j!=i)
  G=[[C[i][j]-1 for j in range(s)]for i in range(s)]
  assert all(sum(G[i][j]*z[j]for j in range(s))==0 for i in range(s))
  for i in range(s):
   for j in range(s):
    assert z[i]*G[i][j]*z[j]==L0[i][j]-t*L1[i][j]
  M=[[C[i][i]if i==j else t*(h[j]/h[i])**2 if i<j else t for j in range(s)]for i in range(s)]
  S=[F(0)]*s
  for i in range(s):
   for j in range(s):
    assert M[i][j]*M[j][i]==C[i][j]**2
    assert M[i][j]/C[i][j]==h[j]/h[i]
    L=z[i]*z[j];N=C[i][j]*L/M[i][j]
    assert N==z[j]*z[j]
    S[j]+=M[i][j]-t;routes+=1
  # exact capacity upper bound, true PSD root gives positive own spend.
  assert all(0<v<5*s*eps<1 for v in S);caps+=s
  NN=s*sum(z0*z0 for z0 in z);LL=sum(z)**2
  assert LL==t*NN+sum(z[i]**2*S[i]for i in range(s))
 roots+=1;degree+=poly.degree();zero_ties+=lo==hi
 print('sharp support s',s,'rank',s-2,'root isolation degree',poly.degree(),'interval exact rational endpoints (10^9 scaled)',int(lo*10**9),int(hi*10**9)+1)
print('exact generalized pencils',roots,'degrees total',degree,'rational endpoint routes/caps',routes,caps,'exact rational minimal roots',zero_ties)
print('PASS')
