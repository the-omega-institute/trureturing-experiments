#!/usr/bin/env python3
"""Exact opposite-shift gauge, collision and chirp phase controls for H2 triangle (0,0,6)."""
from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
# Multiquadratic field Q(sqrt2,sqrt3,sqrt5,sqrt7,sqrt17,i)
R=(2,3,5,7,17,-1);N=1<<len(R)
def b(t=1,k=0):
 return {k:F(t)} if t else {}
O=b(0);ONE=b();SQ2=b(k=1);SQ3=b(k=2);SQ5=b(k=4);SQ7=b(k=8);SQ17=b(k=16);I=b(k=32)
def clean(z):return {k:v for k,v in z.items() if v}
def a(x,y):
 z=x.copy()
 for k,v in y.items():z[k]=z.get(k,F(0))+v
 return clean(z)
def sc(x,t):return clean({k:v*t for k,v in x.items()})
def n(x):return sc(x,-1)
def sub(x,y):return a(x,n(y))
def m(x,y):
 z={}
 for i,u in x.items():
  for j,v in y.items():
   t=u*v
   for k,r in enumerate(R):
    if ((i&j)>>k)&1:t*=r
   z[i^j]=z.get(i^j,F(0))+t
 return clean(z)
def c(x):return {k:-v if k&32 else v for k,v in x.items()}
def ns(x):return m(x,c(x))
def sm(L):
 z=O
 for x in L:z=a(z,x)
 return z
def re(x):return sc(a(x,c(x)),F(1,2))
def ci(r,s):return a(b(r),sc(I,s))
def inv(x):
 # Rationalize every generator independently using its sign automorphism.
 num=ONE;den=x
 for k in range(len(R)):
  z={h:(-v if h&(1<<k) else v) for h,v in den.items()}
  den=m(den,z);num=m(num,z)
 assert set(den)=={0} and den[0]
 return sc(num,1/den[0])
W=[ONE,a(b(F(-1,2)),sc(m(I,SQ3),F(1,2))),a(b(F(-1,2)),sc(m(I,SQ3),F(-1,2)))]
def w(k):return W[k%3]

def br(z):return cube(z)==ONE
def cube(z):return m(m(z,z),z)
Ph=[ONE,I,W[1],W[2],ci(F(3,5),F(4,5)),ci(F(-5,13),F(12,13)),ci(F(8,17),F(-15,17))]
np=0
for z1,z2 in product(Ph,repeat=2):
 bseq=[z1,z2,c(m(z1,z2))];l=[ONE,z1,m(z1,z2)]
 for p in range(3):
  lp=l[p];ln=l[(p+1)%3];lm=l[(p-1)%3];mp=c(ln);mm=c(lp)
  # Opposite shift plus/minus conjugation and both S_BC skew coefficients.
  assert m(m(c(lp),c(bseq[p])),ln)==ONE
  assert m(m(c(mp),c(bseq[p])),mm)==ONE
  assert m(m(c(lp),c(bseq[p])),c(mp))==ONE
  assert m(m(c(mp),c(bseq[p])),c(lp))==ONE
  np+=4
print("opposite-shift physical scalar gauge identities",np)
# Balanced sign parity incompatibility, all sign arrays.
n0=0
for X,Y in product(product([1,-1],repeat=3),repeat=2):
 if X[0]*X[1]*X[2]==Y[0]*Y[1]*Y[2]:
  assert sum(X)!=-sum(Y);n0+=1
print("balanced sign parity",n0)
# Ratio equality fixed-sum offsets. Every nonconstant matched pair must be cyclic shift in original indexing.
# Unit triples with product 1, with both arbitrary rational phases and cubic roots.
rays=[]
for x,y in product(Ph,repeat=2):rays.append([x,y,c(m(x,y))])
cover=0;generic=0;sparse=0
for X,Y in product(rays,repeat=2):
 if all(any(X[k]==Y[(d-k)%3] for k in range(3)) for d in range(3)):
  cover+=1
  if all(x==X[0] for x in X) or all(y==Y[0] for y in Y):sparse+=1
  else:
   assert any(all(Y[j]==X[(j+s)%3] for j in range(3)) for s in range(3));generic+=1
print("ratio collision fixed-sum",cover,"generic cyclic",generic,"constant",sparse)
# Sparse ratio Fourier invertibility: nonconstant/unit phase triple with nonzero mean.
n0=0
for x in rays:
 if sm(x)!=O and not all(u==x[0] for u in x):
  assert all(sm(m(x[j],w(j*k)) for j in range(3))!=O for k in range(3))
  # Every cyclic convolution with constant output forces lratio constant.
  for z in rays:
   cv=[sm(m(z[j],x[(j-d)%3]) for j in range(3)) for d in range(3)]
   if cv[0]==cv[1]==cv[2]:
    assert z[0]==z[1]==z[2]
   n0+=1
print("sparse convolution exact panels",n0)
# Generic scalar Gauss sums and negative-real phase obstruction for all epsilon,r,s,t,
# arbitrary global phases and both signs of delta.
N=0;gates=0
for e,r,s,t in product([1,-1],range(3),range(3),range(3)):
 x=[w(e*k*k+r*k) for k in range(3)]
 y=[w(e*k*k+s*k) for k in range(3)]
 l=[w(e*k*k+t*k) for k in range(3)]
 ratioSum=lambda z:sm(m(z[(k+1)%3],c(z[k])) for k in range(3))
 assert ratioSum(x)==ratioSum(y)==ratioSum([m(l[k],x[k]) for k in range(3)])==O
 G=sm(w(2*e*k*k) for k in range(3))
 assert G==sc(m(I,SQ3),-e) and m(G,G)==b(-3)
 # Missing phases are represented by root exponent; all slopes use axial normalized line.
 qexp=[]
 for p in range(3):
  ep={(2*e*p*p+(r+s)*p+2*e*j*j+(r-s)*j)%3 for j in range(3)}
  assert len(ep)==2
  missing=next(k for k in range(3) if k not in ep)
  qexp.append((missing+e*(p*p+(p+1)**2)+t*(2*p+1))%3)
  for j in range(3):
   z=w(2*e*p*p+(r+s)*p+2*e*j*j+(r-s)*j)
   assert re(m(w(missing),c(z)))==b(F(-1,2))
  # q slope phase in AB gauge: -I Gamma times w(qexp)
 assert (qexp[2]-2*qexp[1]+qexp[0])%3==(2*e)%3
 for i in range(3):
  transported={(qexp[p]+2*i*p)%3 for p in range(3)}
  assert len(transported)==2
  abmissing=next(k for k in range(3) if k not in transported)
  acph=[]
  for j in range(3):
   P=sm(m(m(l[p],x[(p+j)%3]),w(i*p)) for p in range(3))
   Nb=n(m(w(-i),sm(m(m(l[q],y[(q-j-1)%3]),w(i*q)) for q in range(3))))
   Ep=e*j*j+r*j+e*(t+r+i+2*e*j)**2
   En=-i+e*(j+1)**2-s*(j+1)+e*(t+s+i-2*e*(j+1))**2
   assert P==m(G,w(Ep)) and Nb==n(m(G,w(En)))
   assert ns(P)==ns(Nb)==b(3)
   assert m(P,Nb)==sc(w(Ep+En),3)
   acph.append((Ep+En)%3)
   gates+=1
  assert len(set(acph))==2
  assert (acph[2]-2*acph[1]+acph[0])%3==(2*e)%3
  acmissing=next(k for k in range(3) if k not in acph)
  for gamma in Ph:
   for d in [F(-7,5),F(-1),F(1),F(5,7)]:
    # d=delta/sqrt(AB). Compare literal slopes from AB and AC.
    pAB=sc(m(m(n(I),gamma),w(abmissing)),2/d)
    pAC=sc(m(m(I,gamma),w(acmissing)),d)
    for p in range(3):
     q=sc(m(m(n(I),gamma),w(qexp[p])),d)
     assert re(m(m(pAB,c(q)),w(i*p)))==b(-1)
    for ep in acph:
     z=m(m(I,gamma),w(ep))
     assert re(m(pAC,c(z)))==b(-d/2)
    assert pAB!=pAC
    N+=1
print("generic exact phase cases54 spin Gauss products",gates,"AB/AC slope contradictions",N)
