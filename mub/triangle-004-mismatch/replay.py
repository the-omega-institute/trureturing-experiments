#!/usr/bin/env python3
"""Exact spectrum and chirp controls for H2 triangle mismatch (0,0,4)."""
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

def mm(A,B):
 return [[sm(m(A[i][k],B[k][j]) for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def st(A):return [[c(A[i][j]) for i in range(len(A))] for j in range(len(A[0]))]
def dg(z):return [[z[i] if i==j else O for j in range(3)] for i in range(3)]
def vec(A,v):return [sm(m(A[i][j],v[j]) for j in range(3)) for i in range(3)]
def tr(A):return sm(A[i][i] for i in range(len(A)))
def tr2(A):return sc(sub(m(tr(A),tr(A)),tr(mm(A,A))),F(1,2))
def det3(A):
 return sm(sc(m(m(A[0][j],A[1][(j+d)%3]),A[2][(j+2*d)%3]),d) for j,d in product(range(3),[1,-1]))
def prod(A):return [[m(A[i][j],ONE) for j in range(3)] for i in range(3)]
def build(e,f):
 # M plus and M minus after F D_b F*: Fourier normalization 1/3.
 A=[w(k) for k in e];B=[w(k) for k in f]
 L=[[sc(sm(m(B[k],w((i-j)*k)) for k in range(3)),F(1,3)) for j in range(3)] for i in range(3)]
 M=mm(dg(A),L);Mp=mm(dg(A),[[L[j][i] for j in range(3)] for i in range(3)])
 assert tr(M)==tr(Mp) and tr2(M)==tr2(Mp) and det3(M)==det3(Mp)
 assert mm(M,st(M))==dg([ONE]*3) and mm(Mp,st(Mp))==dg([ONE]*3)
 return M,Mp
def quad(e):return (e[0]+e[1]+e[2])%3!=0
N=0
for i,j,k,l in product(range(3),repeat=4):
 e=(0,i,j);f=(0,k,l)
 M,Mp=build(e,f)
 opposite=det3(M)==m(tr(M),tr2(M))
 assert opposite==(quad(e) and quad(f))
 if opposite:N+=1
print("normalized cubic arrays81 opposite spectral pairs",N)
# Each genuinely quadratic array uniquely takes one different and two equal values.
for e in product(range(3),repeat=3):
 if quad(e):
  i=next(k for k in range(3) if e[(k+1)%3]==e[(k+2)%3])
  z=tuple((e[(k+i)%3]-e[(i+1)%3])%3 for k in range(3))
  assert z in [(1,0,0),(2,0,0)]
print("normalized exceptional-index reductions",18)
# All four normal cases. Use unnormalized vectors; eigenvalue tests invariant.
v0=[O,ONE,n(ONE)]
for a0,b0 in product([1,2],repeat=2):
 M,Mp=build((a0,0,0),(b0,0,0));assert M==Mp and vec(M,v0)==v0
 if a0!=b0:
  assert tr(M)==ONE and det3(M)==ONE and tr2(M)==ONE
 else:
  z=n(w(-a0));assert m(z,z)==w(a0)
  v1=[sc(z,2),ONE,ONE];vf=[z,n(ONE),n(ONE)]
  assert vec(M,v1)==list(map(n,v1))
  assert vec(M,vf)==[m(z,u) for u in vf]
  assert sm(ns(u) for u in vf)==b(3)
  Wp=[[w(-i*j) for j in range(3)] for i in range(3)]
  Wm=[[w(i*j) for j in range(3)] for i in range(3)]
  Fv=vec(Wp,vf)
  assert Fv==vec(Wm,vf)
  assert all(ns(x)==b(3) for x in Fv)
  for v in [v1,vf]:
   assert sm(m(c(v0[i]),v[i]) for i in range(3))==O
  assert sm(m(c(v1[i]),vf[i]) for i in range(3))==O
print("4 normal spectra; 2 equal-sign literal fixed spin vectors and both Fourier masses")
# Elementary qutrit chirp ratio controls and flat Fourier phase.
F3=[[w(i*j) for j in range(3)] for i in range(3)]
n0=0
for e,d in product([1,-1],range(3)):
 x=[w(e*i*i+d*i) for i in range(3)]
 cyc=[m(x[(i+1)%3],c(x[i])) for i in range(3)]
 assert sm(cyc)==O and len({tuple(sorted(z.items())) for z in cyc})==3
 assert all(ns(z)==b(3) for z in vec(F3,x))
 n0+=1
print("6 scalar chirps",n0,"all exact ratio and Fourier controls")
