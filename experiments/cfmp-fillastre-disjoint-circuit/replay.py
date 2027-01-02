#!/usr/bin/env python3
"""Exact rational incidence and Q(sqrt 3) surface-area angle audit.
Also verifies symbolic arbitrary-belt quadratic coefficient and cofactor identities.
No floating point."""
import sympy as S
import itertools as I
from sympy.polys.matrices import DomainMatrix
Q=S.Rational; R=S.sqrt(3)
K=S.QQ.algebraic_field(R)
def canon(x):return K.to_sympy(K.from_sympy(S.expand(x)))
def cm(M):return M.applyfunc(canon)
def inv(M):return DomainMatrix.from_Matrix(M).convert_to(K).inv().to_Matrix()
def sign(x):
    # exact signs for elementary area evaluations in Q(sqrt3)
    a,b=S.expand(canon(x)).as_coefficients_dict().get(1,0),S.expand(canon(x)).coeff(R)
    if not b:return S.sign(a)
    if not a:return S.sign(b)
    if S.sign(a)==S.sign(b):return S.sign(a)
    return S.sign(a)*S.sign(a*a-3*b*b)
base_expected=[(0,1,2,3),(0,1,5),(0,3,8),(0,4,5),(0,4,8),(1,2,6),
 (1,5,6),(2,3,6),(3,6,7),(3,7,8),(4,5,6,7),(4,7,8)]
eps=Q(1,100); h=S.symbols("h:9")
u=S.Matrix([1,-1,0,0,0,0]);v=S.Matrix([0,0,-1,1,-1,0])
# gauge pins h0=h1=h4=0; free indices 2,3,5,6,7,8.
rem=[2,3,5,6,7,8]
fan_count=0; triangles=0; face_cycles=0
refined_fans={}
for k,extra in enumerate([(1,0,0),(Q(24,25),Q(7,25),0)]):
 N=[S.Matrix((a,b,c))for c in(1,-1)for a,b in[(1,1),(-1,1),(-1,-1),(1,-1)]]+[S.Matrix(extra)]
 H=[Q(1)]*4+[1+N[i][0]/10+N[i][1]/20 for i in range(4,8)]+[Q(3,4)]
 assert all(x>0 for x in H)
 assert N[-1].dot(N[-1])==1
 assert all(N[i].dot(N[i])==3 for i in range(8))
 assert S.Matrix.vstack(N[0].T,N[1].T,N[4].T).det()!=0
 trans=S.Matrix.vstack(*(x.T for x in N))
 assert trans.rank()==3
 bases={}
 base=[]
 for ids in I.combinations(range(9),3):
  M=S.Matrix.vstack(*(N[i].T for i in ids))
  if not M.det():continue
  Minv=M.inv(); bases[ids]=Minv
  pt=Minv*S.Matrix([H[i] for i in ids])
  sl=[H[i]-N[i].dot(pt)for i in range(9)]
  if min(sl)>=0:base.append(tuple(i for i in range(9)if sl[i]==0))
 assert sorted(set(base))==base_expected
 for circuit in [(0,1,2,3),(4,5,6,7)]:
  assert N[circuit[0]]+N[circuit[2]]==N[circuit[1]]+N[circuit[3]]
  assert all(comb in bases for comb in I.combinations(circuit,3))
 for a,b in I.product([-1,1],repeat=2):
  HH=H[:];HH[0]+=a*eps;HH[4]+=b*eps
  V={}; vs={}
  for ids,Minv in bases.items():
   pt0=Minv*S.Matrix([H[i] for i in ids])
   pt=Minv*S.Matrix([HH[i] for i in ids])
   sl0=[H[i]-N[i].dot(pt0)for i in range(9)]
   sl=[HH[i]-N[i].dot(pt)for i in range(9)]
   # Existence of same vertex set on all sufficiently small positive t follows
   # from sign of slack at t=0 (strict) and linear slope if slack=0.
   feasible_small=all(s0>0 or (s0==0 and ss>=0)for s0,ss in zip(sl0,sl))
   assert feasible_small==(min(sl)>=0)
   if min(sl)>=0:
    assert tuple(i for i in range(9)if sl[i]==0)==ids
    V[ids]=pt;vs[ids]=Minv*S.Matrix([h[i]for i in ids])
  assert len(V)==14
  if k==0:refined_fans[a,b]=set(V)
  else:assert set(V)==refined_fans[a,b]
  triangles+=len(V);fan_count+=1
  # Each face polygon cycle from vertex triples sharing an extra active face.
  A=S.zeros(9)
  for i in range(9):
   ids=[v for v in V if i in v]
   assert len(ids)>=3
   order=[ids.pop()]
   while ids:
    j=next(j for j,v in enumerate(ids)if len(set(v)&set(order[-1]))==2)
    order.append(ids.pop(j))
   assert len(set(order[-1])&set(order[0]))==2
   # cross product formula for oriented polygon area in its supporting plane
   cr=sum((vs[x].cross(vs[y])for x,y in zip(order,order[1:]+order[:1])),S.zeros(3,1))
   ar=S.expand(cr.dot(N[i])/(2*S.sqrt(N[i].dot(N[i]))))
   sg=sign(ar.subs(dict(zip(h,HH))))
   assert sg in [-1,1]
   A+=sg*S.hessian(ar,h)/2
   face_cycles+=1
  A=cm(A)
  assert cm(A*trans)==S.zeros(9,3)
  B=A.extract(rem,rem); C=inv(B)
  assert cm(B*C)==S.eye(6)
  cross=canon((u.T*C*v)[0]); uu=canon((u.T*C*u)[0]);vv=canon((v.T*C*v)[0])
  assert sign(cross)!=0 and sign(uu)==-1 and sign(vv)==-1
  if k==0:
   assert cross==Q(4,3)-4*R/3 and uu==vv==-4*R/3-Q(4,3)
   expected=7-4*R
  else:
   assert cross==Q(1600,1299)-5000*R/3897 and uu==vv==-5392*R/3897-Q(1600,1299)
   expected=Q(660625,148996)-93750*R/37249
  cos2=canon(cross*cross/(uu*vv))
  assert cos2==expected and sign(cos2)==1 and sign(1-cos2)==1
  print("PASS",k,(a,b),cos2)
  if (a,b)==(-1,-1): first=A
  else:assert A==first
assert sign((Q(660625,148996)-93750*R/37249)-(7-4*R))==1
# Symbolic belt coefficient from the exact slice integral.
x,y,p,q,w,z,a=S.symbols("x y p q w z a",real=True)
dd=q-p
expr=S.expand(4*(2*(y-x)/dd*(z*x-w*y)+(z*q-w*p)*(y-x)**2/dd**2))
assert S.cancel(expr.coeff(x,1).coeff(y,1)/2-4*(w*q-z*p)/dd**2)==0
# Cofactor endpoint minor of a tridiagonal Gram is product of all bonds.
for n in range(2,12):
 d=S.symbols("d:"+str(n));b=S.symbols("b:"+str(n-1))
 M=S.diag(*d)
 for i in range(n-1):M[i,i+1]=M[i+1,i]=b[i]
 assert S.expand(M.minor_submatrix(n-1,0).det()-S.prod(b))==0
print("PASS",fan_count,"actual simple refinements,",triangles,"vertex triples,",face_cycles,"face areas; nonlocal exact difference; belt coefficient and 10 cofactor identities")
# Exact limits of two smaller stiffness systems, used in the cluster argument.
def belt(ss):
 n=len(ss); M=S.zeros(n); ww=[S.sqrt(1+p*p)for p in ss]
 M[0,0]-=4*ww[0]/abs(ss[0]);M[-1,-1]-=4*ww[-1]/abs(ss[-1])
 for j in range(n-1):
  p,q=ss[j:j+2];w,z=ww[j:j+2];dd=q-p
  M[j,j]+=4*(-2*z/dd+(z*q-w*p)/dd**2)
  M[j+1,j+1]+=4*(-2*w/dd+(z*q-w*p)/dd**2)
  M[j,j+1]=M[j+1,j]=4*((w+z)/dd-(z*q-w*p)/dd**2)
 return M
for ss,expected in [([-1,1],Q(1,9)),([-1,0,1],(33+8*S.sqrt(2))/961)]:
 C=belt([Q(x)for x in ss]).inv()
 actual=S.radsimp(C[0,-1]**2/(C[0,0]*C[-1,-1]))
 assert S.simplify(actual-expected)==0
 # Explicit separation: (33+8sqrt2)/961 < 49/961 < 1/9.
assert 49*9<961
# Leading 1/e coefficient when y-slope equals p+e and its weight
# w+(p/w)e+O(e^2); the numerator simplifies using w^2-p^2=1.
p,w,x,y=S.symbols("p w x y",real=True)
lead=4*(-2*w+(w+p*p/w))*(y-x)**2
assert S.cancel(lead.subs(p*p,w*w-1)+4*(y-x)**2/w)==0
print("PASS exact two/three-band limit separation and leading cluster stiffness")
