# Independent exact joint clone + ordered row audit, no float roots.
from fractions import Fraction as F
import sympy as S
from itertools import product
from random import Random
r=S.symbols('r');A=S.Matrix([[2*r**3-1,-1,0],[0,3*r**3/2-1,-1],[0,-1,3*r**3-1]])
rhs=S.Matrix([1-2*r*r,1-3*r*r/2,1-3*r**4]);sol=[S.factor(x)for x in A.inv()*rhs]
expected=[(6*r**6-3*r**4-3*r**3+2*r*r+r-1)/(3*r*(1-r)*(2*r**3-1)*(r*r+r+1)),(r+1)*(3*r*r-r-1)/(3*r*(1-r)*(r*r+r+1)),(3*r**5-2*r*r-r+1)/(3*r*(1-r)*(r*r+r+1))]
assert all(S.cancel(x-y)==0 for x,y in zip(sol,expected))
rng=Random(297)
C=dict(networks=0,clone_routes=0,high_routes=0,grams=0,cap_checks=0,comparison=0,dual=0,price_ratios=0)
for N in range(3,19):
 for test in range(2):
  if test==0:sizes=[N-2,1,1]
  else:
   a,b=sorted(rng.sample(range(1,N),2));sizes=[a,b-a,N-b]
  m=max(sizes)+test;K=6000*m*N*N;eps=F(1,100*m*N*K**(N-1));r=1-eps;D=r*r-r+1;t=r**4/D;U=1/(r*r*D);a=eps*eps/D
  n0=[1,2,3];n=[];groups=[];w=[]
  for i,s in enumerate(sizes):
   vals=[1]*(s-1)+[m*n0[i]-(s-1)];assert min(vals)>0;n+=vals;groups += [i]*s;w += [F(v,m*n0[i])for v in vals]
  A=(6*r**6-3*r**4-3*r**3+2*r*r+r-1)/(3*r*(1-r)*(2*r**3-1)*(r*r+r+1))
  B=(r+1)*(3*r*r-r-1)/(3*r*(1-r)*(r*r+r+1))
  C0=(3*r**5-2*r*r-r+1)/(3*r*(1-r)*(r*r+r+1))
  assert min(A,B,C0)>0
  # Build literal unnormalized group moment matrices by summing the four
  # homogeneous squared-amplitude contacts, independently of formula tables.
  g=[F(1),r**-2,r**-4];types=[([F(1)]*3,[F(1)]*3,[1]*3,F(1))]
  for (i,j),mass in [((0,1),A),((1,2),B),((2,0),C0)]:
   X=[F(0)]*3;Y=X[:];z=[0]*3;X[i]=Y[i]=1;X[j]=r;Y[j]=1/r;z[i]=z[j]=1;types.append((X,Y,z,mass))
  L0=[[sum(v*z[i]*z[j]for X,Y,z,v in types)for j in range(3)]for i in range(3)]
  N0=[[sum(v*Y[i]*g[i]*X[j]/g[j]for X,Y,z,v in types)for j in range(3)]for i in range(3)]
  pi0=[L0[i][i]/n0[i]for i in range(3)];assert all(F(1,20)<eps*pi<1 for pi in pi0)
  pi=[w[i]*pi0[groups[i]]/m for i in range(N)]
  assert all(F(1,60*m*m)<eps*q<F(1,m) for q in pi)
  M0=[[1+a if i==j else U if i<j else t for j in range(3)]for i in range(3)]
  nh=[K**i for i in range(N)];W=[pi[i]/nh[i]for i in range(N)]
  caps=[F(0)]*N;LS=NS=F(0)
  for i,j in product(range(N),repeat=2):
   q=M0[groups[i]][groups[j]];L=w[i]*w[j]*L0[groups[i]][groups[j]];Nm=w[i]*w[j]*N0[groups[i]][groups[j]]
   assert Nm<=pi[j]*n[i] and (q==t or Nm==pi[j]*n[i]);C['clone_routes']+=1
   if groups[i]==groups[j]:assert L/n[i]/n[j]==pi[i]/n[i];C['grams']+=1
   caps[j]+=n[i]*(q-t);LS+=L;NS+=Nm
   qq=F(1)if i==j else 1/t if i<j else t
   LH=nh[i]*nh[j]*(W[i]if i==j else W[max(i,j)]/t);NH=LH if i==j else t*LH if i<j else LH/t
   assert NH<=pi[j]*nh[i] and (qq==t or NH==pi[j]*nh[i]);C['high_routes']+=1
   caps[j]+=nh[i]*(qq-t);LS+=LH;NS+=NH
   if i<j:
    assert W[i]/W[j]>100*N*N and W[j]/W[i]/t**2<F(1,25*N*N);C['comparison']+=1
   assert F(1,60*m)<pi[i]/pi[j]<60*m;C['price_ratios']+=1
  assert all(0<q<1 for q in caps);C['cap_checks']+=N
  assert LS==t*NS+sum(x*y for x,y in zip(pi,caps));C['dual']+=1;C['networks']+=1
print('symbolic base solution and joint controls PASS',C)
