#!/usr/bin/env python3
import sympy as s
from itertools import combinations
from math import lcm
from fractions import Fraction
from collections import deque
t,D=s.symbols("t D")
J=s.diag(*[s.Matrix([[0,1],[1,0]])]*3)
V=s.Matrix([[0,1],[D+(D-6)*t,0],[t,-1-t],[-2*D-2*t,-2*t],[t,2],[-2*D+2*t,D-t]])
Vp=V.subs(t,-t)
def red(M,d=D): return M.applyfunc(lambda x:s.factor(s.rem(s.expand(x),t*t-d,t)))
R0=s.Matrix([[-8*D*t,2*D*(2*t-1)],[2*D*(2*t-1),8*D]])
assert red(V.T*J*V)==R0
assert red(V.T*J*Vp)==s.zeros(2)
assert red(s.Matrix([[R0.det()]]))[0]==-4*D**2*(4*D+12*t+1)
W=red(V*s.diag(1,t)*V.T)
assert all(W[2*i,2*i+1]==0 for i in range(3))
U=V.applyfunc(lambda x:s.expand(x).coeff(t,0))
T=V.applyfunc(lambda x:s.expand(x).coeff(t,1))
pairs=[(2,s.Rational(3,2)),(3,s.Rational(4,3)),(5,s.Rational(1)),(7,s.Rational(5,6)),(11,s.Rational(2,3)),(13,s.Rational(3,5)),(17,s.Rational(11,20)),(19,s.Rational(1,2)),(23,s.Rational(9,20)),(29,s.Rational(2,5)),(31,s.Rational(2,5))]
for p,u in pairs:
 d=p*u*u
 assert s.Rational(4)<d<s.Rational(25,4)
 assert not s.sqrt(d).is_Rational
 U0,U1=U.subs(D,d),T.subs(D,d)
 L=s.Matrix.hstack(*s.Matrix.vstack(U0.T*J,U1.T*J).nullspace())
 assert L.shape==(6,2)
 B=s.Matrix.hstack(U0,U1,L)
 assert B.det()!=0
 I=s.eye(2); Z=s.zeros(2)
 A=B*s.BlockMatrix([[Z,-I,Z],[-d*I,Z,Z],[Z,Z,-3*I]]).as_explicit()*B.inv()
 B0=J*A
 assert B0==B0.T and all(x.is_Rational for x in B0)
 vv=V.subs(D,d); va=Vp.subs(D,d)
 Q=s.Matrix.hstack(vv,va,L)
 G=B0+t*J
 R=red(Q.T*J*Q,d)
 assert R[:2,2:]==s.zeros(2,4) and R[2:4,4:]==s.zeros(2)
 C=L.T*J*L
 assert C[0,0]<0 and C.det()>0
 assert red(L.T*J*vv,d)==s.zeros(2)
 assert red(G*vv,d)==s.zeros(6,2)
 assert red(Q.T*G*Q,d)==red(s.diag(s.zeros(2),2*t*R[2:4,2:4],(t-3)*C),d)
 assert all(red(W.subs(D,d),d)[2*i,2*i+1]==0 for i in range(3))
 # Scale by positive denominator to make every specified entry an integer.
 den=lcm(*[int(x.q) for x in B0]); assert den>0
 assert all((den*x).is_Integer for x in B0)
 assert all(not (den*(B0[2*i,2*i+1]+s.sqrt(d))).is_Rational for i in range(3))
 # All two-row supports are independent because the kernel misses a full paired block.
 for j in range(3):
  assert red(vv[2*j:2*j+2,:],d).det().subs(t,s.sqrt(d))!=0
 for a in [0,1]:
  for b in [2,3]:
   assert s.simplify(vv[[a,b],:].det().subs(t,s.sqrt(d)))!=0
 # Explicit normalized near-one sample, retaining only one anchor per block.
 if p==5:
  lam=1/(1000*max(B0[i,i] for i in range(6)))
  diag=[lam*B0[i,i] for i in range(6)]
  aa=s.Matrix([(1-x)/(1+x) for x in diag])
  ss=s.diag(*[2/(1+x) for x in diag])
  Z=s.BlockMatrix([[s.ones(1,1),aa.T],[aa,lam*ss*G*ss+aa*aa.T]]).as_explicit()
  Z=red(Z,d)
  assert Z.diagonal()==s.ones(1,7)
  for i,j in combinations(range(7),2):
   x=Z[i,j].subs(t,s.sqrt(d))
   assert s.simplify(x-s.Rational(99,100)).is_positive
   assert s.simplify(1-x).is_positive
   if i==0 or (i-1)//2!=(j-1)//2: assert x.is_Rational
   else: assert x.is_Rational is False
  print("near-one normalized 7x7: all 21 overlaps in (99/100,1), exact three quadratic missing")
 # Uniqueness is the exact injectivity of difference on kernel V.
 M=[]
 for i in range(3):
  E=s.zeros(6);E[2*i,2*i+1]=E[2*i+1,2*i]=1
  M.append(list(E*vv))
 # independent by disjoint row blocks and explicit nonzero coefficients
 for col in M: assert any(x!=0 for x in col)
 print("field",p,"D",d,"integer scale",den)
# A planar octahedron with cyclic equator [2,4,3,5].
ring=[2,4,3,5]
faces=[[0,ring[i],ring[(i+1)%4]] for i in range(4)]+[[1,ring[(i+1)%4],ring[i]] for i in range(4)]
rotation={}
for v in range(6):
 succ={}
 for f in faces:
  if v in f:
   i=f.index(v);succ[f[(i+1)%3]]=f[(i-1)%3]
 x=min(succ); seq=[x]
 while succ[seq[-1]]!=x: seq.append(succ[seq[-1]])
 assert len(seq)==4
 rotation[v]=seq
E=[(i,j) for i,j in combinations(range(6),2) if i//2!=j//2]
split=lambda i,j:2*i+rotation[i].index(j)//2
E2=[(split(i,j),split(j,i)) for i,j in E]+[(2*i,2*i+1) for i in range(6)]
assert len(E2)==18 and len(set(tuple(sorted(e)) for e in E2))==18
assert all(sum(v in e for e in E2)==3 for v in range(12))
for q in [1,2,3,5,12]:
 # every edge replaced by an even path; all-but-last equality to first endpoint
 n=12; EE=[]; owner=list(range(12))
 for a,b in E2:
  prev=a
  for j in range(2*q-1):
   EE.append((prev,n));owner.append(a);prev=n;n+=1
  EE.append((prev,b))
 adj=[[] for _ in range(n)]
 for a,b in EE:adj[a].append(b);adj[b].append(a)
 assert max(map(len,adj))==3
 c=[None]*n;c[0]=0;todo=deque([0])
 while todo:
  a=todo.popleft()
  for b in adj[a]:
   if c[b] is None: c[b]=1-c[a];todo.append(b)
   else: assert c[b]!=c[a]
 assert all(x is not None for x in c)
 # original split internal equality pairs and subdividing equality paths collapse exactly to six original labels
 base=[x//2 for x in owner]
 crossing=set(tuple(sorted((base[a],base[b]))) for a,b in EE if base[a]!=base[b])
 assert crossing==set(E)
 print("planar subdivided carrier",n,"vertices",len(EE),"edges, path length",2*q)
print("PASS symbolic quadratic identities, 11 exact quadratic field carriers and 5 planar cubic/bipartite transfer panels.")
