#!/usr/bin/env python3
"""Exact coherent-H2 synchronization and complete mixed-slope pair controls."""
from fractions import Fraction as F
from itertools import product
# Basis 1,sqrt3,i,i sqrt3 (multiquadratic exact rational arithmetic).
def b(r=0,s=0,u=0,v=0):return tuple(map(F,(r,s,u,v)))
O=b();ONE=b(1);S=b(0,1);I=b(0,0,1)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def neg(x):return tuple(-a for a in x)
def sub(x,y):return add(x,neg(y))
def sc(x,z):return tuple(t*z for t in x)
def mul(x,y):
 out=[F(0)]*4
 for j,k in product(range(4),repeat=2):
  out[j^k]+=x[j]*y[k]*(3 if j&k&1 else 1)*(-1 if j&k&2 else 1)
 return tuple(out)
def conj(x):return b(x[0],x[1],-x[2],-x[3])
def re(x):return b(x[0],x[1])
def ns(x):return mul(x,conj(x))
def inv(x):
 q=ns(x);a,z=q[:2];d=a*a-3*z*z
 assert d!=0
 return mul(conj(x),b(a/d,-z/d))
def div(x,y):return mul(x,inv(y))
def sm(L):
 z=O
 for x in L:z=add(z,x)
 return z
W=[ONE,b(F(-1,2),0,0,F(1,2)),b(F(-1,2),0,0,F(-1,2))]
def w(k):return W[k%3]
def cube(x):return mul(mul(x,x),x)
def mm(A,B):
 return [[sm(mul(A[i][k],B[k][j]) for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def st(A):return [[conj(A[i][j]) for i in range(len(A))] for j in range(len(A[0]))]
def det(A):return sub(mul(A[0][0],A[1][1]),mul(A[0][1],A[1][0]))
def ms(A,k):return [[sc(x,k) for x in row] for row in A]
def diag(x,y):return [[x,O],[O,y]]
E=diag(ONE,ONE)
H=[[ONE,ONE],[ONE,neg(ONE)]]
ph=[ONE,I,w(1),w(2),b(F(3,5),0,F(4,5)),b(F(-5,13),0,F(12,13)),b(F(8,17),0,F(-15,17))]
# Physical scalar Karlsson branches and determinant rank one for Hermitian involutions.
np=0
for eps,z,zp,side in product([1,-1],ph,ph,[0,1]):
 Z=[ONE,z,zp]
 for i,j in product(range(3),repeat=2):
  block=mm(H,diag(ONE,Z[i])) if side==0 else mm(diag(ONE,Z[j]),H)
  block=[[mul(w(eps*i*j),x) for x in row] for row in block]
  for a,c in product(range(2),repeat=2):
   target=mul(sc(w(eps*i*j),(-1)**(a*c)),Z[i] if side==0 and c else Z[j] if side==1 and a else ONE)
   assert block[a][c]==target;np+=1
print("scalar Fourier block identities",np)
nt=0
for t in [F(-3,5),F(0),F(3,5),F(5,13),F(-5,13)]:
 r={F(-3,5):F(4,5),F(0):F(1),F(3,5):F(4,5),F(5,13):F(12,13),F(-5,13):F(12,13)}[t]
 for z in ph:
  L=[[b(t),sc(z,r)],[sc(conj(z),r),b(-t)]]
  assert mm(L,L)==E and st(L)==L
  A=[[add(b(F(-1,2) if j==k else 0),mul(b(0,0,0,F(1,2)),L[j][k])) for k in range(2)] for j in range(2)]
  B=st(A)
  assert mm(A,B)==E and det(A)==det(B)==ONE
  nt+=1
print("traceless determinant panels",nt)
# Exact eigenbasis and Gauss ratio, arbitrary signs verified before bookkeeping normalization.
inv3=sc(S,F(1,3))
F3=[[mul(inv3,w(i*j)) for j in range(3)] for i in range(3)]
n=0
for s,t in product([1,-1],repeat=2):
 P=[[mul(inv3,w(s*t*i*i+(-k*t-s)*i)) for k in range(3)] for i in range(3)]
 M=[[mul(inv3,w(-s*t*i*i+(k*t-s)*i)) for k in range(3)] for i in range(3)]
 for V,e in [(P,1),(M,-1)]:
  assert mm(st(V),V)==[[ONE if j==k else O for k in range(3)] for j in range(3)]
  for i,k in product(range(3),repeat=2):
   assert mul(w(s*i),V[(i+e*t)%3][k])==mul(w(-k),V[i][k]);n+=1
 bp=mm(st(F3),P);bm=mm(st([[conj(x) for x in row] for row in F3]),M)
 for i,k in product(range(3),repeat=2):
  assert ns(bp[i][k])==ns(bm[i][k])==b(F(1,3))
  assert div(P[i][k],M[i][k])==w(2*s*t*i*i-2*k*t*i)
  if s==t==1:
   assert div(bp[i][k],bm[i][k])==neg(w(1+(i+k)**2))
print("literal eigensystem checks",n,"and 36 Fourier ratio panels")
# All forced chirp slopes, exactly reconstructed physical AB and AC gates.
n=0
for r,mod,z in product(range(3),[F(1,7),F(1,2),F(1),F(3),F(5)],ph):
 P=sc(z,mod)
 p=[mul(P,w(i*i+r*i)) for i in range(3)]
 D=[mul(p[i],conj(p[(i+1)%3])) for i in range(3)]
 assert sm(D)==sm(mul(w(i),D[i]) for i in range(3))==O
 q=[mul(div(b(2),conj(P)),w(-1-(r+j)**2)) for j in range(3)]
 C=[mul(div(b(2),conj(P)),w(1+(r-k)**2)) for k in range(3)]
 fail=0
 for i,j in product(range(3),repeat=2):
  assert re(mul(mul(p[i],conj(q[j])),w(i*j)))==b(-1)
  assert re(mul(mul(p[i],conj(C[j])),w(i*i-j*i)))==b(-1)
  rr=mul(mul(q[i],conj(C[j])),neg(w(-1-(i+j)**2)))
  assert rr==sc(w((r-i+j)**2),-4/(mod*mod))
  if (r-i+j)%3:
   assert re(rr)==b(2/(mod*mod));fail+=1
  n+=1
 assert fail==6
print("forced chirp exact triple panels",n//9,"BC positive obstructions",6*n//9)
# Mixed slope formula, pole iff rank-one source line; exact Fourier coefficient controls.
n=0;po=0;reject=0
for x in product(tuple(dict.fromkeys(ph+[conj(z) for z in ph])),repeat=3):
 X=mul(mul(x[0],x[1]),x[2])
 p=[sm(mul(x[k],w(i*k)) for k in range(3)) for i in range(3)] # rho=sqrt3
 assert sm(mul(p[i],conj(p[(i+1)%3])) for i in range(3))==O
 if any(v==O for v in p):
  # If any p zero, all exact poles.
  assert all(cube(z)==X for z in x);reject+=1;continue
 pole=0
 for j in range(3):
  d=sub(cube(x[j]),X)
  if d==O:
   # Find any nonzero direction q with q/conj(q)=-X/x_j.
   v=neg(div(X,x[j]));q=add(ONE,v)
   if q==O:q=I
   assert div(q,conj(q))==v
   for i in range(3):assert re(mul(mul(p[i],conj(q)),w(2*i*j)))==O
   pole+=1;po+=1
  else:
   q=div(sc(mul(X,x[j]),2),d)
   assert div(q,conj(q))==neg(div(X,x[j]))
   for i in range(3):assert re(mul(mul(p[i],conj(q)),w(2*i*j)))==b(-1)
   n+=1
 assert pole<=1
print("mixed finite slope columns",n,"transverse poles",po,"zero-source rejected",reject)
# One transverse source relation is incompatible with multiplying both other slopes by omega.
for p in ph:
 p2=neg(conj(p))
 assert mul(w(1),p2)!=neg(conj(mul(w(1),p)))
print("one-transverse incompatible phase controls",len(ph))
