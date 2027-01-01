from fractions import Fraction as F
from random import Random
from itertools import combinations
class C:
 def __init__(self,r=0,i=0):self.r,self.i=F(r),F(i)
 def __add__(a,b):
  if not isinstance(b,C):b=C(b)
  return C(a.r+b.r,a.i+b.i)
 __radd__=__add__
 def __neg__(a):return C(-a.r,-a.i)
 def __sub__(a,b):return a+-b if isinstance(b,C) else a+C(-b)
 def __mul__(a,b):
  if not isinstance(b,C):return C(a.r*b,a.i*b)
  return C(a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r)
 __rmul__=__mul__
 def bar(a):return C(a.r,-a.i)
 def norm(a):return a.r*a.r+a.i*a.i
 def __eq__(a,b):
  if not isinstance(b,C):b=C(b)
  return (a.r,a.i)==(b.r,b.i)
def quat(R):
 x,y,z=[F(R.randrange(-19,20),31) for _ in range(3)]
 n=x*x+y*y+z*z;den=1+n
 return C((1-n)/den,2*x/den),C(2*y/den,2*z/den)
def unit(t):return C((1-t*t)/(1+t*t),2*t/(1+t*t))
def adj(v):return [v[(i+1)%3].bar()*v[(i+2)%3] for i in range(3)]
def scale_adj(v,R):
 e=unit(F(R.randrange(-25,25),31));k=F(R.randrange(1,19),31)
 return [a*e*k for a in adj(v)]
R=Random(20270102)
N=0
for trial in range(3000):
 a,b,c,d=[],[],[],[]
 for i in range(3):
  A,B=quat(R);C0,D=quat(R);a.append(A);b.append(B);c.append(C0);d.append(D)
 # arbitrary unit shared phase l (normalized ABD gauge)
 l=unit(F(R.randrange(-19,20),31));z=l*l
 h=[l*A.bar()*C0+l.bar()*B*D.bar() for A,B,C0,D in zip(a,b,c,d)]
 j=[l*A.bar()*D-l.bar()*B*C0.bar() for A,B,C0,D in zip(a,b,c,d)]
 # actual second frame components after l; left l multiplies both
 ce=[l*C0 for C0 in c];de=[l*D for D in d]
 x=[A.norm() for A in a];y=[C0.norm() for C0 in c];zz=[H.norm() for H in h]
 if any(not (0<t<1) for t in x+y+zz):continue
 beta0=[A*H*C0.bar() for A,H,C0 in zip(a,h,ce)]
 betaB=[B.bar()*H*D for B,H,D in zip(b,h,de)]
 betaC=[-B*J.bar()*C0.bar() for B,J,C0 in zip(b,j,ce)]
 betaD=[A*J*D.bar() for A,J,D in zip(a,j,de)]
 mul=[A.bar()*B.bar()*C0*D for A,B,C0,D in zip(a,b,c,d)]
 for i in range(3):
  B=beta0[i];m,n,o=2*x[i]-1,2*y[i]-1,2*zz[i]-1
  W=1+m+n+o;det=1-m*m-n*n-o*o+2*m*n*o
  assert B.r*4==W and 16*B.i*B.i==det
  assert betaB[i]==C(zz[i])-B and betaC[i]==C(y[i])-B and betaD[i]==C(x[i])-B
  assert (B-C(x[i]*y[i])).bar()==z*mul[i]
 # arbitrary scale and common unit phase on raw component product triangles.
 L,M,N0,BL,BM,BN=[scale_adj(v,R) for v in (a,c,h,b,d,j)]
 raws=[
  [A*H*C0.bar() for A,C0,H in zip(L,M,N0)],
  [B.bar()*H*D for B,D,H in zip(BL,BM,N0)],
  [B*J.bar()*C0.bar() for B,C0,J in zip(BL,M,BN)],
  [A*J*D.bar() for A,D,J in zip(L,BM,BN)],
  [(A*B).bar()*C0*D for A,B,C0,D in zip(L,BL,M,BM)]]
 for beta,raw in zip([beta0,betaB,betaC,betaD,[(B-C(X*Y)).bar() for B,X,Y in zip(beta0,x,y)]],raws):
  A=adj(beta)
  for i,jj in combinations(range(3),2):
   assert A[i]*raw[jj]==A[jj]*raw[i]
   N+=1
print('PASS',N,'exact mixed-Bargmann cross-product identities plus all literal row sign relations')
