#!/usr/bin/env python3
"""Exact physical ternary four-contact certificate; Choi gate positivity is cited analytically."""
from fractions import Fraction as F
r=F(99,100);D=r*r-r+1;a=(1-r)**2/D;b=1/D;c=r*r/D
assert 0<a<1 and a+b+c==2 and b*c==(1-a)**2 and c<b
t=c*c/b;U=b*b/c;g=[F(1),1/r**2,1/r**4];n=[1,2,3]
M0=[[1+a if i==j else b if (j-i)%3==1 else c for j in range(3)] for i in range(3)]
M=[[g[j]/g[i]*M0[i][j] for j in range(3)] for i in range(3)]
assert M==[[1+a if i==j else U if i<j else t for j in range(3)] for i in range(3)]
assert t==F(96059601,99010000) and 0<t<1
assert (U/t)**2!=U/t # diagonal sym gauge fails triple cocycle
gamma=[sum(n[i]*(M[i][j]-t) for i in range(3)) for j in range(3)]
assert gamma==[F(299,10000),F(11771497,98010000),F(4420499,16335000)]
assert all(0<x<1 for x in gamma)
# Each homogeneous contact via exact source/destination squared amplitudes.
patterns=[([F(1)]*3,[F(1)]*3,[F(1)]*3)]
for i,j in [(0,1),(1,2),(2,0)]:
 p=[F(0)]*3;q=[F(0)]*3;z=[F(0)]*3
 p[i]=q[i]=1;p[j]=r;q[j]=1/r;z[i]=z[j]=1
 patterns.append((p,q,z))
L=[];N=[]
for p,q,z in patterns:
 # exact gauge transform on squared amplitudes
 pp=[p[i]/g[i] for i in range(3)];qq=[q[i]*g[i] for i in range(3)]
 assert all(pp[i]*qq[i]==z[i]**2 for i in range(3))
 LL=[[z[i]*z[j] for j in range(3)] for i in range(3)]
 NN=[[qq[i]*pp[j] for j in range(3)] for i in range(3)]
 assert sum(map(sum,LL))==sum(M[i][j]*NN[i][j] for i in range(3) for j in range(3))
 L.append(LL);N.append(NN)
# pair order 01,12,20 maps to s01,s12,s02.
s=[F(90319793320300,4148600127903),F(189109700,8821197),F(9027701497,882119700)]
w=[F(1)]+s;assert all(v>0 for v in w)
LL=[[sum(w[k]*L[k][i][j] for k in range(4)) for j in range(3)] for i in range(3)]
NN=[[sum(w[k]*N[k][i][j] for k in range(4)) for j in range(3)] for i in range(3)]
pi=[LL[i][i]/n[i] for i in range(3)]
assert pi==[F(13692558331157903,414860012790300),F(617530290399,27936701198),F(32346567,2970100)]
for i in range(3):
 for j in range(3):
  assert NN[i][j]<=pi[j]*n[i]
  if M[i][j]>t:assert NN[i][j]==pi[j]*n[i]
  else:assert NN[i][j]<pi[j]*n[i]
assert sum(map(sum,LL))==t*sum(map(sum,NN))+sum(pi[j]*gamma[j] for j in range(3))
A=[[2*r**3-1,-1,0],[0,F(3,2)*r**3-1,-1],[0,-1,3*r**3-1]]
rhs=[1-2*r*r,1-F(3,2)*r*r,1-3*r**4]
assert [sum(x*y for x,y in zip(row,s)) for row in A]==rhs
det=(2*r**3-1)*((F(3,2)*r**3-1)*(3*r**3-1)-1)
assert det<0 and 2*r**3>1
print('PASS exact 4-contact optimum, t=',t,'caps=',gamma,'det=',det,'four weights strictly positive')
