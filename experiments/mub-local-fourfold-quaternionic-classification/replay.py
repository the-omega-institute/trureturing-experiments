from fractions import Fraction as F
from itertools import permutations
from math import gcd,isqrt
class E(dict):
 def __init__(self,x=0):super().__init__({1:F(x)} if x else {})
 @staticmethod
 def make(d):v=E();v.update({k:x for k,x in d.items() if x});return v
 def __add__(a,b):
  if not isinstance(b,E):b=E(b)
  d=dict(a)
  for k,x in b.items():d[k]=d.get(k,F(0))+x
  return E.make(d)
 __radd__=__add__
 def __neg__(a):return E.make({k:-x for k,x in a.items()})
 def __sub__(a,b):return a+-b if isinstance(b,E) else a+E(-b)
 def __mul__(a,b):
  if not isinstance(b,E):b=E(b)
  d={}
  for p,x in a.items():
   for q,y in b.items():
    g=gcd(p,q);k=p*q//(g*g);d[k]=d.get(k,F(0))+x*y*g
  return E.make(d)
 __rmul__=__mul__
 def __truediv__(a,b):return a*F(1,b)
def rad(x):
 x=F(x);assert x>=0
 if x==0:return E()
 n=x.numerator*x.denominator;k=1;p=2
 while p*p<=n:
  while n%(p*p)==0:n//=p*p;k*=p
  p+=1
 return E.make({n:F(k,x.denominator)})
zero=(E(),)*4;one=(E(1),E(),E(),E())
def qp(a,b):
 w,x,y,z=a;v,p,q,r=b
 # Real scalar + i times Pauli vector: reversed cross product convention.
 return (w*v-x*p-y*q-z*r,w*p+x*v-y*r+z*q,w*q+y*v-z*p+x*r,w*r+z*v-x*q+y*p)
def qc(a):return (a[0],-a[1],-a[2],-a[3])
def qa(a,b):return tuple(x+y for x,y in zip(a,b))
def qs(c,a):return tuple(x*c for x in a)
def qsum(xs):
 z=zero
 for x in xs:z=qa(z,x)
 return z
def qm(A,B):return [[qsum(qp(A[i][k],B[k][j]) for k in range(4)) for j in range(4)]for i in range(4)]
panels=cycles=0
for n,t in [(3,2),(4,1),(5,2),(6,3),(8,1),(9,2)]:
 a=rad(F(1,n));b=rad(F(n-1,n));p=rad(1-F(t,4));J=rad(F(t,4))
 q=rad(F((t-2)**2,4*t))*(1 if t>=2 else -1)
 e2=1-F((t-2)**2,4*t);e=rad(e2);ce2=F((4-t)*(-t*t+8*t-4),16)
 g2=F(1,n-1)/ce2;assert 0<g2<=1
 g=rad(g2)
 for sg in [-1,1]:
  v=sg*rad(1-g2)
  A=(a,b*p,E(),b*J)
  B=(a,b*e*v,b*e*g,b*q)
  C=(a,-b*p,E(),b*J)
  for D in (A,B,C):assert qp(D,qc(D))==one
  O={(u,v):one if u==v else qs(a,one) for u in range(4) for v in range(4)}
  for (u,v),M in [((1,2),A),((1,3),B),((2,3),C)]:
   O[u,v]=qs(a,M);O[v,u]=qc(O[u,v])
  for u in range(4):
   other=[v for v in range(4) if v!=u]
   for v,w in permutations(other,2):
    D=qp(qp(O[u,v],O[v,w]),O[w,u])
    assert qa(D,qc(D))==qs(F(2,n*n),one);cycles+=1
   M=qsum(qp(qp(qp(O[u,v],O[v,w]),O[w,z]),O[z,u]) for v,w,z in permutations(other))
   assert M==qs(F(6,n**3),one);cycles+=1
  G=[[O[u,v] for v in range(4)] for u in range(4)]
  P=G
  targets=[4,4+F(12,n),4+F(36,n)+F(24,n*n),4+F(72,n)+F(156,n*n)+F(24,n**3)]
  for k,target in enumerate(targets):
   assert qsum(P[j][j]for j in range(4))==qs(target,one)
   if k<3:P=qm(P,G)
  panels+=1
print('PASS',panels,'literal quaternion/SU2 local Gram panels',cycles,'triangle and fourth-cycle anchor identities, exact half traces')
