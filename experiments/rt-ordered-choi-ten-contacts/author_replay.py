#!/usr/bin/env python3
"""Exact ordered Choi higher-arity gate merge and anchored n=4 ten-contact certificate."""
from fractions import Fraction as F
import itertools as it
import sympy as S
r0=S.symbols('r')
types=list(it.combinations(range(4),2))+list(it.combinations(range(4),3))
coords=[(i,i) for i in range(4)]+list(it.combinations(range(4),2))
def entry(r,i,j,T):
 if i not in T or j not in T:return 0
 if i==j:return 1
 if len(T)==2:return r**(3 if i<j else -3)
 return r**(2*(T.index(j)-T.index(i)))
A0=S.Matrix([[entry(r0,i,j,T) for T in types] for i,j in coords])
det=r0**14*(r0-2)*(r0*r0-r0+1)**2*(2*r0*r0-3*r0+4)
assert S.factor(A0.det()-det)==0
# Symbolic adjacent split identity.
p,q,b,C,D=S.symbols('p q b C D')
split=p/(b+C*q+D*p)+q/(b+D*q)-(p+q)/(b+D*(p+q))
assert S.cancel(split-p*q*(-b*C+2*b*D+D*D*(p+q))/((b+D*q)*(b+C*q+D*p)*(b+D*(p+q))))==0
# Exact rational target+anchor.
r=F(999,1000);den=r*r-r+1;a=(1-r)**2/den;t=r**4/den;U=1/(r*r*den)
B=1+a-t;C=U-t
assert B==(1-r)*(r+2) and C-2*B==(1-r)**2*(r*r+3*r+1)/r**2
assert t*(C-2*B)>B*B/2
s0=(6*r**6-3*r**4-3*r**3+2*r*r+r-1)/(3*r*(1-r)*(2*r**3-1)*(r*r+r+1))
s1=(r+1)*(3*r*r-r-1)/(3*r*(1-r)*(r*r+r+1))
s2=(3*r**5-2*r*r-r+1)/(3*r*(1-r)*(r*r+r+1))
base=[1+s0+s2,(1+s0+s1)/2,(1+s1+s2)/3]
assert min(s0,s1,s2)>0
pu=[F(17,20)*base[0],base[1],base[2],F(3,20)*base[0]]
n=[1,2,4,6]
A=A0.subs(r0,S.Rational(r.numerator,r.denominator));bvec=S.Matrix([S.Rational(pu[j]*n[i]) for i,j in coords])
weights=[F(v) for v in A.inv()*bvec]
bounds=[(135,136),(34,35),(12,13),(145,146),(62,63),(173,174),(63,64),(24,25),(13,14),(13,14)]
assert all(lo<x<hi for x,(lo,hi) in zip(weights,bounds))
L=[[sum(weights[k] for k,T in enumerate(types) if i in T and j in T)/20 for j in range(4)] for i in range(4)]
N=[[sum(weights[k]*F(entry(r,i,j,T)) for k,T in enumerate(types))/20 for j in range(4)] for i in range(4)]
pi=[x/20 for x in pu]
M=[[1+a if i==j else U if i<j else t for j in range(4)] for i in range(4)]
gt=[sum(n[i]*(M[i][j]-t) for i in range(4)) for j in range(4)]
# Anchor clone groups 0,1,2,0; branching (17,40,60,3).
g=[0,1,2,0];nc=[17,40,60,3];w=[F(17,20),F(1),F(1),F(3,20)]
M0=[[1+a if i==j else U if i<j else t for j in range(3)] for i in range(3)]
L0=[[1+s0+s2,1+s0,1+s2],[1+s0,1+s0+s1,1+s1],[1+s2,1+s1,1+s1+s2]]
N0=[[L0[0][0],r*r*(1+r*s0),r**4*(1+s2/r)],[(1+s0/r)/r**2,L0[1][1],r*r*(1+r*s1)],[(1+r*s2)/r**4,(1+s1/r)/r**2,L0[2][2]]]
LC=[[w[i]*w[j]*L0[g[i]][g[j]] for j in range(4)] for i in range(4)]
NC=[[w[i]*w[j]*N0[g[i]][g[j]] for j in range(4)] for i in range(4)]
GC=[sum(nc[i]*(M0[g[i]][g[j]]-t) for i in range(4)) for j in range(4)]
gamma=[x+y for x,y in zip(gt,GC)]
assert all(0<x<F(3,4) for x in gamma)
for i in range(4):
 for j in range(4):
  assert N[i][j]<=pi[j]*n[i] and NC[i][j]<=pi[j]*nc[i]
  if M[i][j]>t:assert N[i][j]==pi[j]*n[i]
  else:assert N[i][j]<pi[j]*n[i]
  if M0[g[i]][g[j]]>t:assert NC[i][j]==pi[j]*nc[i]
  else:assert NC[i][j]<pi[j]*nc[i]
# Each contact moment lies on its exact gate zero.
for T in types:
 assert sum(M[i][j]*entry(r,i,j,T) for i in T for j in T)==len(T)**2
assert sum(map(sum,L))+sum(map(sum,LC))==t*(sum(map(sum,N))+sum(map(sum,NC)))+sum(pi[i]*gamma[i] for i in range(4))
print('PASS symbolic determinant and merge identity; r=',r,'all ten positive weights rational intervals',bounds,'combined caps',gamma,'exact14 contacts')
