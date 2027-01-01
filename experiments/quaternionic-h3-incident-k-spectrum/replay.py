from fractions import Fraction as F
from random import Random
import sympy as S
rng=Random(20270102)
def qm(a,b):
 x,y,z,w=a;X,Y,Z,W=b
 return (x*X-y*Y-z*Z-w*W,x*Y+y*X+z*W-w*Z,x*Z-y*W+z*X+w*Y,x*W+y*Z-z*Y+w*X)
def qc(a):return (a[0],-a[1],-a[2],-a[3])
def uq():
 x,y,z=[F(rng.randrange(-10,11),13) for _ in range(3)];n=x*x+y*y+z*z
 return tuple(S.Rational(v.numerator,v.denominator) for v in ((1-n)/(1+n),2*x/(1+n),2*y/(1+n),2*z/(1+n)))
w=(-1+S.I*S.sqrt(3))/2;wp=[S.Integer(1),w,S.conjugate(w)]
def simp(a):return S.expand(a).simplify()
def dft(a):return [simp(sum(a[i]*wp[(-sg*i)%3] for i in range(3))/3) for sg in (1,-1)]
def cx(q,j):return q[j]+S.I*q[j+1]
def n(z):return simp(z*S.conjugate(z))
counts=0
for _ in range(12):
 p=[uq() for i in range(3)]
 a=[cx(q,0) for q in p];b=[cx(q,2) for q in p]
 ell=[simp(S.conjugate(a[(i+1)%3])*a[(i+2)%3]) for i in range(3)]
 m=[simp(S.conjugate(b[(i+1)%3])*b[(i+2)%3]) for i in range(3)]
 A,C=dft(ell);B,D=dft(m)
 # Arbitrary quaternion panels may have constant terms. Remove those by explicitly
 # subtracting the uniform action; actual independent MU triples have both zero.
 L0=simp(sum(ell)/3);M0=simp(sum(m)/3)
 cols=[]
 for u,v in [(1,0),(S.I,0),(0,1),(0,S.I)]:
  z=[simp(u*wp[i]+v*wp[(-i)%3]) for i in range(3)]
  out=[]
  for i in range(3):
   zi=S.conjugate(z[i])
   x=qm(qm(p[(i+1)%3],(S.re(zi),S.im(zi),0,0)),qc(p[(i+2)%3]))
   out.append(simp(x[0]-S.I*x[1]-L0*z[i]-M0*S.conjugate(z[i])))
  q,r=dft(out)
  assert simp(q-C*v-D*S.conjugate(u))==0
  assert simp(r-A*u-B*S.conjugate(v))==0
  cols.append(S.Matrix([S.re(q),S.im(q),S.re(r),S.im(r)]))
  counts+=1
 X=S.Matrix.hstack(*cols).applyfunc(simp);H=(X.T*X).applyfunc(simp)
 T=sum(n(z) for z in (A,B,C,D));P=simp(A*S.conjugate(C)-B*S.conjugate(D));p2=n(P)
 assert simp(S.trace(H)-2*T)==0
 assert simp(H.det()-p2*p2)==0
 assert (H**2-T*H+p2*S.eye(4)).applyfunc(simp)==S.zeros(4)
print('PASS',counts,'literal quaternion Fourier columns; 12 exact doubled singular spectrum identities')
# Symbolic complex-line covariance gives strict compressed Ky Fan loss.
ar,ai,br,bi,cr,ci,dr,di=S.symbols('ar ai br bi cr ci dr di',real=True)
A=ar+S.I*ai;B=br+S.I*bi;C=cr+S.I*ci;D=dr+S.I*di
P=A*S.conjugate(C)-B*S.conjugate(D)
x=S.Matrix([A+B,S.conjugate(C+D)])
y=S.Matrix([S.I*(A-B),-S.I*S.conjugate(C-D)])
z=S.Matrix([S.conjugate(C)+B,A+S.conjugate(D)])
w=S.Matrix([S.I*(S.conjugate(C)-B),-S.I*(A-S.conjugate(D))])
for U in (S.Matrix.hstack(x,y),S.Matrix.hstack(z,w)):
 assert S.expand(U.det()+2*S.I*P)==0
K,p,t=S.symbols('g sminus s',positive=True)
assert S.cancel(K*t*t+2*(p-t)**2-(K+2)*(t-2*p/(K+2))**2-2*K*p*p/(K+2))==0
print('PASS symbolic complex-line covariance determinants and exact loss square completion')
