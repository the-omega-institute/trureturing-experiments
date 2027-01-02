"""Exact Spin(6) tracefree anticommutator/wedge4 identification and normal transport."""
import sympy as s
from itertools import combinations
I=s.I
E=s.eye(2);X=s.Matrix([[0,1],[1,0]]);Y=s.Matrix([[0,-I],[I,0]]);Z=s.diag(1,-1)
paulis=[E,X,Y,Z]
P=[s.kronecker_product(a,b) for i,a in enumerate(paulis) for j,b in enumerate(paulis) if i or j]
pairs=list(combinations(range(4),2));P6=list(combinations(range(6),2));Q6=list(combinations(range(6),4))
def derivative(A):
 M=s.zeros(6)
 for j,(a,b) in enumerate(pairs):
  for d in range(4):
   if d!=b:M[pairs.index(tuple(sorted((d,b)))),j]+=A[d,a]*(1 if d<b else -1)
   if a!=d:M[pairs.index(tuple(sorted((a,d)))),j]+=A[d,b]*(1 if a<d else -1)
 return M
basis=[]
for i,j,sg in [(0,5,1),(1,4,-1),(2,3,1)]:
 basis += [(s.eye(6)[:,i]+sg*s.eye(6)[:,j])/s.sqrt(2),I*(s.eye(6)[:,i]-sg*s.eye(6)[:,j])/s.sqrt(2)]
W=s.Matrix.hstack(*basis)
L=[(W.H*derivative(I*H)*W/2).applyfunc(s.simplify) for H in P]
B=[s.Matrix([K[i,j] for i,j in P6]) for K in L]
def wedge(a,b):
 out=s.zeros(15,1)
 for i,(p,q) in enumerate(P6):
  for j,(u,v) in enumerate(P6):
   z=[p,q,u,v]
   if len(set(z))<4:continue
   sg=(-1)**sum(z[x]>z[y] for x in range(4) for y in range(x+1,4))
   out[Q6.index(tuple(sorted(z)))]+=sg*a[i]*b[j]
 return out
ws=[];ts=[]
for i,A in enumerate(P):
 for j,C in enumerate(P):
  T=(A*C+C*A)/2
  T=T-s.trace(T)*s.eye(4)/4
  ws.append(wedge(B[i],B[j]))
  ts.append(s.Matrix([s.simplify(s.trace(T*H)/4) for H in P]))
W0=s.Matrix.hstack(*ws);T0=s.Matrix.hstack(*ts)
_,cols=W0.rref();assert len(cols)==15
M=T0[:,list(cols)]*W0[:,list(cols)].inv()
assert M.rank()==15 and M*W0==T0
# Exact 5 independent normals, random wedges with zero sum: contraction
# along common orthogonal normal forces every partner vector orthogonal.
from random import Random
rng=Random(42)
count=0
for _ in range(50):
 N=s.Matrix(6,5,lambda i,j:rng.randrange(-3,4))
 if N.rank()!=5:continue
 v=N.T.nullspace()[0]
 S=s.zeros(5)
 for i,j in combinations(range(5),2):S[i,j]=S[j,i]=rng.randrange(-3,4)
 U=N*S
 assert sum((N[:,i]*U[:,i].T-U[:,i]*N[:,i].T for i in range(5)),s.zeros(6))==s.zeros(6)
 assert v.T*U==s.zeros(1,5)
 count+=1
print('PASS exact 225 Spin6 anticommutator/wedge pair identities; grade4 map rank15;',count,'independent-normal rational transport panels')
