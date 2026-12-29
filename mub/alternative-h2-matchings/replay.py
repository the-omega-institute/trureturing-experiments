#!/usr/bin/env python3
"""Exact alternative H2 matching families and two non-Fourier witnesses."""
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
def qm(q,r):
 x,y=q;u,v=r
 return (sub(m(x,u),m(y,c(v))),a(m(x,v),m(y,c(u))))
def qs(q):return (c(q[0]),n(q[1]))
def qn(q):return a(ns(q[0]),ns(q[1]))
def Q(q):
 x,y=q;return [[x,y],[n(c(y)),c(x)]]
def ce(z):return (z,O)
def M(A,B):
 block={(i,j):Q(qm(qm(qs(A[i]),ce(w(i*j))),B[j])) for i,j in product(range(3),repeat=2)}
 return [[block[i,j][u][v] for j,v in product(range(3),range(2))] for i,u in product(range(3),range(2))]
def match(L):
 if not L:yield ();return
 a0,*rest=L
 for b0 in rest:
  for tail in match([x for x in rest if x!=b0]):
   yield ((a0,b0),)+tail
matchings=list(match(list(range(6))));assert len(matchings)==15
canonical=((0,1),(2,3),(4,5))
cross=((0,1),(2,5),(3,4))
shift1=((0,3),(1,4),(2,5));shift2=((0,5),(1,2),(3,4))
def minors(H):
 zero=set()
 for (i,j),(k,l) in product(combinations(range(6),2),repeat=2):
  if a(m(H[i][k],H[j][l]),m(H[i][l],H[j][k]))==O:
   zero.add((i,j,k,l))
 return zero
def assignments(z):
 return [(A,B) for A,B in product(matchings,repeat=2) if all((*x,*y) in z for x,y in product(A,B))]
def counts(z):
 return max(Counter(x[:2] for x in z).values()),max(Counter(x[2:] for x in z).values())
# Homogeneous 4/4 orientation families incl transverse boundary and all alternative gates.
Npan=0
for p,u0,a0,b0 in product([F(1,3),F(1),F(2),F(5)], [F(-2),F(-3,4),F(1),F(3)], [F(-2),F(0),F(1)], [F(-1),F(0),F(3)]):
 if a0==b0==0:continue
 q=2/p;v0=-3*a0*b0/(4*u0)
 if b0==v0==0:continue
 AA=[(a0,sc(ci(-a0/2,u0),p)),(F(1),b(p)),(F(1),b(p))]
 BB=[(b0,sc(ci(-b0/2,v0),q)),(F(1),b(q)),(F(1),b(q))]
 for i,j in product(range(3),repeat=2):
  assert a(b(AA[i][0]*BB[j][0]),re(m(m(AA[i][1],c(BB[j][1])),w(i*j))))==O
 Npan+=1
# Boundary B0 transverse (u=0, a,b? b=0, v!=0).
for p,v0 in product([F(1),F(2),F(4)],[F(-2),F(1),F(3)]):
 q=2/p
 AA=[(F(1),b(-p/2)),(F(1),b(p)),(F(1),b(p))]
 BB=[(F(0),sc(I,q*v0)),(F(1),b(q)),(F(1),b(q))]
 for i,j in product(range(3),repeat=2):
  assert a(b(AA[i][0]*BB[j][0]),re(m(m(AA[i][1],c(BB[j][1])),w(i*j))))==O
 Npan+=1
print("4/4 homogeneous panels",Npan,"actual gates",9*Npan)
# Exact non-Fourier 4/4 physical matrix.
pa=[ci(F(-1,2),1),ONE,ONE];pb=[ci(-1,F(-3,2)),b(2),b(2)]
ta=[b(F(2,3)),sc(SQ2,F(1,2)),sc(SQ2,F(1,2))]
tb=[sc(SQ17,F(2,17)),sc(SQ5,F(1,5)),sc(SQ5,F(1,5))]
A=[(a(ONE,t),m(m(I,t),p)) for t,p in zip(ta,pa)]
B=[(a(ONE,t),m(m(I,t),p)) for t,p in zip(tb,pb)]
H=M(A,B)
na=list(map(qn,A));nb=list(map(qn,B))
for i,j in product(range(6),repeat=2):
 assert ns(H[i][j])==sc(m(na[i//2],nb[j//2]),F(1,2))
 assert sm(m(m(H[i][k],c(H[j][k])),inv(nb[k//2])) for k in range(6))==(sc(na[i//2],3) if i==j else O)
Z=minors(H);assert len(Z)==17;assert counts(Z)==(5,5)
ass=assignments(Z);assert ass==[(canonical,canonical),(cross,cross)]
for i,j in product(range(6),repeat=2):
 ii=2*((-(i//2))%3)+i%2;jj=2*((-(j//2))%3)+j%2
 assert H[i][j]==H[ii][jj]
print("4/4 exact literal masses36 weighted Gram36 minors225 zero17 max per pair5/5 H2 assignments2")
# Exact 6/6 physical matrix and two opposite shifts on both actual bases.
alpha=[ONE,ONE,sc(ci(-1,0),F(1,4))]
alpha[2]=a(alpha[2],sc(m(I,m(SQ3,SQ5)),F(1,4)))
beta=[ONE,ONE,a(b(F(-3,4)),sc(m(I,SQ7),F(1,4)))]
assert all(ns(z)==ONE for z in alpha+beta)
T=lambda z:sm(m(z[i],c(z[(i+1)%3])) for i in range(3))
assert T(alpha)==b(F(1,2)) and T(beta)==b(F(-1,2))
def H6(alpha,beta):
 blocks={(i,j):Q((alpha[(j-i)%3],beta[(i+j)%3])) for i,j in product(range(3),repeat=2)}
 return [[blocks[i,j][u][v] for j,v in product(range(3),range(2))] for i,u in product(range(3),range(2))]
H=H6(alpha,beta)
for i,j in product(range(6),repeat=2):
 assert ns(H[i][j])==ONE
 assert sm(m(H[i][k],c(H[j][k])) for k in range(6))==(b(6) if i==j else O)
 for l in [1,2]:
  ii=2*((i//2+(-l if i%2 else l))%3)+i%2
  jj=2*((j//2+(-l if j%2 else l))%3)+j%2
  assert H[i][j]==H[ii][jj]
Z=minors(H);assert len(Z)==33;assert counts(Z)==(5,5)
ass=assignments(Z);assert len(ass)==4
assert (canonical,canonical) in ass and (shift1,shift1) in ass and (shift2,shift2) in ass
print("6/6 exact literal masses36 Gram36 shift72 minors225 zero33 max per pair5/5 H2 assignments4")
print("6/6 assignments",ass)
# Total incidence bound for Fourier/transpose is tested on arbitrary phase parameters by direct literal ratios.
n0=0
ph=[ONE,I,w(1),ci(F(3,5),F(4,5)),ci(F(-5,13),F(12,13))]
for d1,d2 in product(ph,repeat=2):
 d=[ONE,d1,d2]
 G=[[m(sc(w(2*k*l),(-1)**(k*l)),d[k%3] if l%2 else ONE) for l in range(6)] for k in range(6)]
 z=minors(G)
 for k in range(3):
  assert sum(x[:2]==(k,k+3) for x in z)>=9;n0+=1
print("Fourier literal incidence lower controls",n0)
