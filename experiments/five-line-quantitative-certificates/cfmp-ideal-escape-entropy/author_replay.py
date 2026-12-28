#!/usr/bin/env python3
"""Exact polynomial and rational controls for radial ideal escape entropy."""
from fractions import Fraction as F
from itertools import permutations
from collections import Counter
from random import Random
RNG=Random(291923)
E=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
PERMS={n:[(p,(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))) for p in permutations(range(n))] for n in [3,4]}
def det(M):
 n=len(M);s=0
 for p,sgn in PERMS[n]:
  v=sgn
  for i in range(n):v*=M[i][p[i]]
  s+=v
 return s
def pmul(a,b):
 q=[0]*(len(a)+len(b)-1)
 for i,v in enumerate(a):
  for j,w in enumerate(b):q[i+j]+=v*w
 return q
def detpoly(z):
 G=[[[1] if i==j else [0] for j in range(4)] for i in range(4)]
 for (i,j),v in zip(E,z):G[i][j]=G[j][i]=[-1,-v]
 coeff=[0]*5
 for p,sgn in PERMS[4]:
  v=[-sgn]
  for i in range(4):v=pmul(v,G[i][p[i]])
  for i,w in enumerate(v):coeff[i]+=w
 return coeff
def relabel(z,perm):
 D={tuple(sorted(e)):v for e,v in zip(E,z)}
 return tuple(D[tuple(sorted((perm[i],perm[j])))] for i,j in E)
def KQ(z):
 a,b,c,d,e,f=z;A,B,C=a*d,b*e,c*f
 K=2*(A*B+A*C+B*C)-A*A-B*B-C*C
 Q=(B+C-A)*(a+d)+(A+C-B)*(b+e)+(A+B-C)*(c+f)+a*b*f+a*c*e+b*c*d+d*e*f
 return A,B,C,K,Q
def raw(z):
 r,a,b,o,c,d=z
 D1=r*r+a*a+d*d+2*r*a*d-1;D2=r*r+b*b+c*c+2*r*b*c-1
 N=a*b+c*d+r*a*c+r*b*d-(r*r-1)*o
 return D1,D2,N
# Polynomial identities for area, independent of triangle feasibility.
area_checks=0
for _ in range(4000):
 p,q,r=[F(RNG.randrange(1,100),RNG.randrange(1,20))+1 for _ in range(3)]
 D=1+2*p*q*r-p*p-q*q-r*r;W=1+p+q+r
 X,Y,Z=p*q-r,p*r-q,q*r-p
 P=(p*p-1)*(q*q-1)*(r*r-1)
 assert (W*W+D)*(X*Y*Z-D*(X+Y+Z))==-P*(W*W-D)
 assert (W*W+D)*(X*Y+X*Z+Y*Z-D)==2*W*P
 assert D==det([[1,p,q],[p,1,r],[q,r,1]])
 area_checks+=3
# Exact independent Schur link determinant controls, actual six-slot signs.
schur_checks=0;raw_checks=0;limit_checks=0;types=Counter()
for k in range(2400):
 if k<800:
  z=tuple(F(RNG.randrange(1,80),RNG.randrange(1,12)) for _ in range(6))
 else:
  V,W=RNG.randrange(1,12),RNG.randrange(1,12)
  U=V+W if k<1600 else V+W+RNG.randrange(1,5)
  a,b,c=[F(RNG.randrange(1,20),RNG.randrange(1,10)) for _ in range(3)]
  z=(a,b,c,F(U*U,a),F(V*V,b),F(W*W,c))
 A,B,C,K,Q=KQ(z);types['positive' if K>0 else 'zero' if K==0 else 'negative']+=1
 poly=detpoly(z);assert poly[4]==K and poly[3]==2*Q
 if K>=0:assert Q>0
 for t in [F(1,3),F(2),F(13)]:
  x=[1+t*v for v in z];G=[[1 if i==j else 0 for j in range(4)] for i in range(4)]
  for (i,j),v in zip(E,x):G[i][j]=G[j][i]=-v
  D=-det(G)
  for i in range(4):
   others=[j for j in range(4) if j!=i]
   M=[[G[i][j]*G[i][h]-G[j][h] for h in others] for j in others]
   assert det(M)==D
   # The diagonal is incident sinh squared, offdiag numerator of actual link cosh.
   for j in range(3):
    assert M[j][j]==G[i][others[j]]**2-1
   schur_checks+=1
  for edge in E:
   perm=edge+tuple(i for i in range(4) if i not in edge)
   y=relabel(x,perm)
   d1,d2,n=raw(y)
   assert d1*d2-n*n==(y[0]**2-1)*D
   raw_checks+=1
 for edge in E:
  perm=edge+tuple(i for i in range(4) if i not in edge)
  y=relabel(z,perm);A0,B0,C0,K0,Q0=KQ(y);r,a,b,o,c,d=y
  # leading raw cosine numerator squared/denominator product;
  # leading sin² coefficient at K=0.
  assert K0==K and Q0==Q
  leadN=r*(B0+C0-A0);leadD=4*r*r*B0*C0
  assert leadD-leadN*leadN==r*r*K
  if K==0:
   assert leadD==leadN*leadN and F(2*Q*r*r,leadD)==F(Q,2*B0*C0)
  if K<0:assert leadN*leadN>leadD
  limit_checks+=1
# Entropy identity at singular ideal triangle: exact rational logarithm coefficient
# vectors via prime valuations, avoiding numerical log evaluation.
def factors(n):
 d=Counter();p=2
 while p*p<=n:
  while n%p==0:d[p]+=1;n//=p
  p+=1
 if n>1:d[n]+=1
 return d
def lvec(x):
 x=F(x);d=Counter(factors(x.numerator));d.subtract(factors(x.denominator));return d
def linear(terms):
 out={}
 for c,x in terms:
  for p,v in lvec(x).items():out[p]=out.get(p,0)+c*v
 return {p:v for p,v in out.items() if v}
entropy_checks=0
for V in range(1,81):
 for W in range(1,81):
  U=V+W;A,B,C=U*U,V*V,W*W
  p,q=F(V,U),F(W,U)
  assert p+q==1 and p*p==F(B,A) and q*q==F(C,A)
  assert linear([(1,A),(-p,B),(-q,C)])==linear([(-2*p,p),(-2*q,q)])
  # Leading common-angle derivative weights cancel and log-weight is positive
  # since 0<p,q<1, proven in manuscript.
  assert -1+p+q==0
  entropy_checks+=1
# Actual 18-cell quotient face-owner reconstructions and ray-class witnesses.
n=9
p=[list(range(n)),[1,2,0,4,5,3,7,8,6],[3,4,7,6,2,0,8,5,1],[4,5,6,0,8,7,1,3,2]]
ab=[(0,5),(0,5),(1,5),(1,6),(2,6),(1,6),(2,7),(0,7),(2,7),
    (1,5),(2,5),(2,5),(0,6),(0,6),(0,6),(1,7),(1,7),(2,7)]
rows=[[a,3,4,b,8,9] for a,b in ab]
degrees=[6,6,6,18,18,6,6,6,18,18]
assert Counter(sum(rows,[]))==dict(enumerate(degrees))
parent=list(range(18*6))
def find(j):
 while parent[j]!=j:parent[j]=parent[parent[j]];j=parent[j]
 return j
facechecks=0
for i in range(n):
 for f in range(4):
  j=n+p[f][i]
  for k,(u,v) in enumerate(E):
   if f in (u,v):continue
   assert rows[i][k]==rows[j][k]
   parent[find(i*6+k)]=find(j*6+k)
   facechecks+=1
for i in range(18):
 for j in range(18):
  for k in range(6):
   for h in range(6):
    assert (find(i*6+k)==find(j*6+h))==(rows[i][k]==rows[j][h])
def incident_sum(z):
 return sum(F(1,1)/prod(z[k] for k,edge in enumerate(E) if v in edge) for v in range(4))
def prod(xs):
 v=1
 for x in xs:v*=x
 return v
U=[1]*10;S=[2 if d==6 else 1 for d in degrees];M=[2 if i in (0,5) else 1 for i in range(10)]
for zexp,counts in [(U,{1:18}),(S,{4:18}),(M,{1:8,2:8,4:2})]:
 assert Counter(KQ([zexp[o] for o in row])[0] for row in rows)==counts
 for row in rows:
  z=[zexp[o] for o in row];A,B,C,K,Q=KQ(z);I=incident_sum(z)
  assert B==C==1
  if A==1:assert K==3 and I==4 and F(K*I*I,16)==3
  if A==2:assert K==4 and I==3 and F(K*I*I,16)==F(9,4)
  if A==4:
   assert K==0 and Q==16 and I==2
   assert F(2*Q*I*I,16)==8 and F(Q,2*B*C)==8
print('PASS',area_checks,'area polynomial checks;',schur_checks,'actual link Schur determinants;',raw_checks,'actual raw sine controls;',limit_checks,'exact leading role controls;',dict(types),'K signs;',entropy_checks,'entropy valuation identities;',facechecks,'literal owner face identities; three exact global coefficient classes')
