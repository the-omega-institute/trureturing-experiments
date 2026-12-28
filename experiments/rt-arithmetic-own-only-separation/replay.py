"""Exact arithmetic separation family and multiquadratic Gram controls."""
from fractions import Fraction as F
from random import Random
from itertools import product, permutations
from math import prod
rng=Random(29013)
families=0;route=0;caps=0;private=0
for b in range(2,10002):
 k=1;u=b*b-2;v=b*b-b-2;s=b*b+b-1;A=b+1
 D=F(b*b)-F(1,b+2);delta=1/D;t=1-delta
 assert D.denominator==b+2 and 0<t<1 and u>=0 and v>=0
 a=F(1,s);e=F(A*A,s**3);C=1-F(A,s*s)
 assert C==t*F(b*A,s) and t<C<1
 M=[[1+a,C*C/t],[t,1+e]];G=[[a,C-1],[C-1,e]]
 assert all(M[i][j]>=t for i in range(2)for j in range(2))and M[0][1]>t
 assert M[0][1]*M[1][0]==C*C
 assert a>0 and e>0 and a*e==(1-C)**2
 zr=F(s,A);h=C/t
 assert a==(1-C)*zr and e*zr==1-C
 pi=[F(b*A*A,s*s),F(1)]
 L=[[pi[0],F(b*A,s)],[F(b*A,s),F(b)]]
 assert L[0][0]*L[1][1]==L[0][1]**2
 assert L[0][1]==pi[0]*zr and L[1][1]==pi[0]*zr*zr
 CM=[[1+a,C],[C,1+e]];N=[[CM[i][j]*L[i][j]/M[i][j]for j in range(2)]for i in range(2)]
 assert N==[[pi[0],F(1)],[b*pi[0],F(b)]]
 assert N[0][1]*N[1][0]==L[0][1]**2 and h==F(b*A,s)
 for i in range(2):
  for j in range(2):
   c=[1,b][i]
   assert N[i][j]<=c*pi[j]
   if M[i][j]>t:assert N[i][j]==c*pi[j]
   route+=1
 gamma=[sum([1,b][i]*(M[i][j]-t)for i in range(2))+[u,v][j]*delta for j in range(2)]
 assert gamma==[1,1];caps+=2
 assert sum(M[i][j]*N[i][j]for i in range(2)for j in range(2))==sum(map(sum,L))
 priv=u*pi[0]+v*pi[1];totalN=sum(map(sum,N))+priv;totalL=sum(map(sum,L))+priv
 assert totalL==t*totalN+sum(pi)
 # Restricted spectral largest root is strictly above D: D is above
 # both diagonal values and below upper characteristic root.
 assert D>b*b-1 and D>b*b-2
 assert (D-(b*b-1))*(D-(b*b-2))-b<0
 if b==2:
  assert t==F(11,15) and D==F(15,4)
  assert M==[[F(6,5),F(132,125)],[F(11,15),F(134,125)]]
  assert pi==[F(18,25),F(1)] and totalN==F(33,5) and totalL==F(164,25)
 private+=u+v;families+=1
print('arithmetic separator families',families,'target directed route checks',route,'exact unit source caps',caps,'private singleton exact multiplicity',private,'denom endpoints 4..10003')
# Simple exact multiquadratic sign-transform replay. Basis indexed by
# masks of primes 2,3,5,7. All vectors have integer coefficients,
# proving coefficient identities, not numerically approximating spectra.
pr=[2,3,5,7];B=1<<len(pr)
def basis(mask,coef=1):
 r=[0]*B;r[mask]=coef;return tuple(r)
zero=basis(0,0);one=basis(0)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def neg(x):return tuple(-a for a in x)
def mul(x,y):
 z=[0]*B
 for i,a in enumerate(x):
  if a:
   for j,b in enumerate(y):
    if b:z[i^j]+=a*b*prod(pr[k]for k in range(len(pr))if ((i&j)>>k)&1)
 return tuple(z)
def signflip(x,mask):return tuple(-a if (i&mask).bit_count()%2 else a for i,a in enumerate(x))
def gram(U):
 n=len(U[0]);A=[[zero for _ in range(n)]for _ in range(n)]
 for row in U:
  for i in range(n):
   for j in range(n):A[i][j]=add(A[i][j],mul(row[i],row[j]))
 return A
def determinant(A):
 n=len(A);v=zero
 for p in permutations(range(n)):
  y=one
  for i,j in enumerate(p):y=mul(y,A[i][j])
  if sum(p[i]>p[j]for i in range(n)for j in range(i+1,n))%2:y=neg(y)
  v=add(v,y)
 return v
sign_cases=0;entry_checks=0;det_checks=0
for _ in range(120):
 U=[[basis(rng.randrange(B),rng.randrange(0,5))for i in range(rng.randrange(1,2)+3)]for a in range(rng.randrange(1,6))]
 n=len(U[0]);A=gram(U);d=determinant(A)
 for mask in range(B):
  V=[[signflip(x,mask)for x in row]for row in U];G=gram(V)
  assert determinant(G)==signflip(d,mask);det_checks+=1
  for i in range(n):
   for j in range(n):
    assert G[i][j]==signflip(A[i][j],mask)
    assert all(abs(x)<=y for x,y in zip(G[i][j],A[i][j]))
    entry_checks+=1
  sign_cases+=1
print('multiquadratic Gram sign embeddings',sign_cases,'entry identities',entry_checks,'det equivariance',det_checks)
print('PASS')
