from fractions import Fraction as F
from random import Random
from itertools import combinations
import sympy as S
# Symbolic polynomial uniqueness of normalized mean slice.
a,d,M,C,h=S.symbols('a d M C h',real=True);b=a*a+d
L=a*(a*a-2*C)/2+4*M
Hs2=(1+6*h*a*a+h*h*a**4)/4-(1+h*a*a)*h*C+8*h*h*a*M-h*h*C*C/3
Q=S.expand(b*(Hs2-h*b)-(a/2+h*L)**2)
assert S.Poly(Q,h).degree()<=2
assert S.expand(Q.subs(h,0)-d/4)==0
E=16*(C*a-3*M)**2+48*M*M+d*(24*C*(a-M/C)**2+4*C*C-24*M*M/C)+12*C*d*d+12*a*a*d*d+9*d**3
assert S.cancel(b*b*Q.subs(h,1/b)+E/12)==0
# exact complex vector Pluecker identities and projector trace identities
class Z:
 def __init__(self,r=0,i=0):self.r,self.i=F(r),F(i)
 def __add__(a,b):return Z(a.r+b.r,a.i+b.i)
 def __sub__(a,b):return Z(a.r-b.r,a.i-b.i)
 def __mul__(a,b):return Z(a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r)
 def bar(a):return Z(a.r,-a.i)
 def n(a):return a.r*a.r+a.i*a.i
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mat(A):return S.Matrix(A)
def wedge(v,w):return [v[i]*w[j]-v[j]*w[i] for i,j in combinations(range(4),2)]
def subplanes(R):
 A,B,C,D=[Z(F(R.randrange(-20,21),29),F(R.randrange(-20,21),29)) for _ in range(4)]
 l=[A,C];m=[B,D];v0=[a+b for a,b in zip(l,m)];w0=[Z(0,1)*(a-b) for a,b in zip(l,m)]
 v=[q for x in v0 for q in (x.r,x.i)];w=[q for x in w0 for q in (x.r,x.i)]
 bb=wedge(v,w);b12,b13,b14,b23,b24,b34=bb
 T=A.n()+B.n()+C.n()+D.n();ka=A.n()+C.n()-B.n()-D.n();kb=B.n()+C.n()-A.n()-D.n()
 P=A*C.bar()-B*D.bar();R0=A*D-B*C
 sd=(b12+b34,b13-b24,b14+b23);ad=(b12-b34,b13+b24,b14-b23)
 assert sd==(ka,2*R0.i,-2*R0.r)
 assert ad==(-kb,2*P.i,2*P.r)
 area=dot(bb,bb);assert area==dot(sd,sd)==dot(ad,ad)
 X=S.Matrix.hstack(mat(v),mat(w));assert S.trace(X.T*X)==2*T and (X.T*X).det()==area
 if area==0:return None
 V=X*(X.T*X).inv()*X.T
 return v,w,sd,ad,area,V
rng=Random(20270102);n=0
for _ in range(300):
 a=subplanes(rng);b=subplanes(rng)
 if not a or not b:continue
 v,w,sd,ad,area,V=a;v2,w2,sd2,ad2,area2,W=b
 u=dot(sd,sd2);z=dot(ad,ad2)
 det=S.Matrix.hstack(mat(v),mat(w),mat(v2),mat(w2)).det()
 assert det==F(1,2)*(u-z)
 assert S.trace(V*W)==1+u*z/(area*area2)
 n+=1
# Rational half-angle spectral projection determinant identity, including interior and endpoint cancellations.
for i in range(1000):
 h=[F(rng.randrange(-10,11),11) for _ in range(3)]
 q=[((1-t*t)/(1+t*t),2*t/(1+t*t)) for t in h]
 lam=[a*a-b*b for a,b in q]
 d0=F(1);d1=F(1)
 for i,j in combinations(range(3),2):
  a,b=q[i];c,d=q[j];m=(a*c+b*d)*(a*c-b*d)
  assert m==(lam[i]+lam[j])/2
  d0*=m;d1*=(lam[i]+lam[j])/2
 assert d0==d1
print('PASS symbolic normalized-mean quadratic and endpoint square identity;',n,'exact Pluecker/projector panels; 1000 spectral projection determinant panels')
# Literal rational quaternion off-diagonal projection panels, without assuming a chosen
# half-angle canonical rotation or a common physical complex lift.
def qm(a,b):
 x,y,z,w=a;X,Y,Z,W=b
 return (x*X-y*Y-z*Z-w*W,x*Y+y*X+z*W-w*Z,x*Z-y*W+z*X+w*Y,x*W+y*Z-z*Y+w*X)
def qc(a):return (a[0],-a[1],-a[2],-a[3])
def uq(R):
 x,y,z=[F(R.randrange(-20,21),31) for _ in range(3)];n=x*x+y*y+z*z
 return ((1-n)/(1+n),2*x/(1+n),2*y/(1+n),2*z/(1+n))
e1=(F(1),F(0),F(0),F(0));ei=(F(0),F(1),F(0),F(0))
for _ in range(1000):
 q,r=uq(rng),uq(rng)
 x=qm(q,qc(r));y=qm(qm(q,ei),qc(r))
 det=x[0]*y[1]-x[1]*y[0]
 a=qm(qm(q,ei),qc(q))[1];b=qm(qm(r,ei),qc(r))[1]
 assert det==(a+b)/2
# Literal quaternion line projector coefficients, verify real projection coordinates including orientation.
w=(-1+S.I*S.sqrt(3))/2
def cx(q,j):return S.Rational(q[j].numerator,q[j].denominator)+S.I*S.Rational(q[j+1].numerator,q[j+1].denominator)
def dft(a):
 return [S.expand(sum(a[i]*w**(-sg*i) for i in range(3))/3).expand(complex=True).simplify() for sg in (1,-1)]
# use w powers reduced modulo 3, avoids expression blow-up
wp=[S.Integer(1),w,S.conjugate(w)]
def dft2(a):return [S.expand(sum(a[i]*wp[(-sg*i)%3] for i in range(3))/3).simplify() for sg in (1,-1)]
for _ in range(30):
 q=[uq(rng) for _ in range(3)]
 a=[cx(x,0) for x in q];b=[cx(x,2) for x in q]
 L=[S.expand(S.conjugate(a[(i+1)%3])*a[(i+2)%3]) for i in range(3)]
 M0=[S.expand(S.conjugate(b[(i+1)%3])*b[(i+2)%3]) for i in range(3)]
 ell,mm=dft2(L),dft2(M0)
 pp=[]
 for c in range(3):
  # complex part of actual quaternion rank-one projector's cyclic slots
  z=[S.expand((a[(i+1)%3]*S.conjugate(a[(i+2)%3])*wp[(-c)%3]+b[(i+1)%3]*S.conjugate(b[(i+2)%3])*wp[c%3])/3) for i in range(3)]
  # coordinate is positive-scale sqrt6 times coeff of complex-conjugated slots
  pp.append([S.sqrt(6)*v for v in dft2([S.conjugate(x) for x in z])])
 V=[S.simplify(S.sqrt(S.Rational(2,3))*sum(S.re(wp[c])*pp[c][j] for c in range(3))) for j in range(2)]
 W=[S.simplify(S.sqrt(S.Rational(2,3))*sum(S.im(wp[c])*pp[c][j] for c in range(3))) for j in range(2)]
 assert all(S.simplify(x-(a+b))==0 for x,a,b in zip(V,ell,mm))
 assert all(S.simplify(x-S.I*(a-b))==0 for x,a,b in zip(W,ell,mm))
# Orientation of Fourier basis B on the complex constant-slot line is negative:
# first cos direction positive real, second sin direction negative imaginary.
cos=[S.re(x) for x in wp];sin=[S.im(x) for x in wp]
const=[wp[(-c)%3]/3 for c in range(3)]
cb=S.simplify(sum(x*y for x,y in zip(cos,const)))
sb=S.simplify(sum(x*y for x,y in zip(sin,const)))
assert cb==S.Rational(1,2) and sb==-S.I/2
print('PASS 1000 literal quaternion off-diagonal spectral-projection panels; 30 literal projector coordinate/orientation panels; Fourier constant-slot orientation sign')
# Actual complex qutrit MUB4 diagnostic (dependent in H³), verifying pair orientation
# and opposite block determinant signs on literal normalized bases.
omega=(-1+S.I*S.sqrt(3))/2
wp=[S.Integer(1),omega,S.conjugate(omega)]
Fourier=S.Matrix(3,3,lambda i,j:wp[(i*j)%3])/S.sqrt(3)
bases=[S.eye(3),Fourier,S.diag(1,omega,omega)*Fourier,S.diag(1,S.conjugate(omega),S.conjugate(omega))*Fourier]
bases=[B.applyfunc(S.simplify) for B in bases]
def cartan(U):
 P=[U[:,j]*U[:,j].H-S.eye(3)/3 for j in range(3)]
 return [(S.sqrt(S.Rational(2,3))*sum((S.re(wp[j])*P[j] for j in range(3)),S.zeros(3))).applyfunc(S.simplify),
         (S.sqrt(S.Rational(2,3))*sum((S.im(wp[j])*P[j] for j in range(3)),S.zeros(3))).applyfunc(S.simplify)]
planes=[cartan(U) for U in bases]
for i,j in combinations(range(4),2):
 U=(bases[i].H*bases[j]).applyfunc(S.simplify)
 assert all(S.simplify(z*S.conjugate(z))==S.Rational(1,3) for z in U)
def normalization(i,j):
 H=(bases[i].H*bases[j]).applyfunc(S.simplify)
 # all entries modulus 1/sqrt3, dephase row then columns; common left unitary row phases.
 row=[S.simplify(S.sqrt(3)*S.conjugate(H[m,0])) for m in range(3)]
 L=S.diag(*row)*bases[i].H
 D=(S.diag(*row)*H).applyfunc(S.simplify)
 col=[S.simplify(S.sqrt(3)*S.conjugate(D[0,k])) for k in range(3)]
 E=(D*S.diag(*col)).applyfunc(S.simplify)
 if S.simplify(E[1,1]-omega/S.sqrt(3))==0:sgn=1
 else:
  assert S.simplify(E[1,1]-S.conjugate(omega)/S.sqrt(3))==0
  sgn=-1
 return L,sgn
def projection_det(i,j):
 L,sgn=normalization(i,j);columns=[]
 for k in [r for r in range(4) if r not in (i,j)]:
  for H in planes[k]:
   H=(L*H*L.H).applyfunc(S.simplify)
   if sgn<0:H=H.conjugate()
   zz=[H[(m+1)%3,(m+2)%3] for m in range(3)]
   y=[S.sqrt(6)*a for a in dft2([S.conjugate(a) for a in zz])]
   columns.append(S.Matrix([f for a in y for f in (S.re(a).simplify(),S.im(a).simplify())]))
 det=S.simplify(S.Matrix.hstack(*columns).det())
 assert det in (-1,1)
 return det,sgn
for e,f in [((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]:
 a,s1=projection_det(*e);b,s2=projection_det(*f)
 assert a*b==s1*s2
print('PASS 3 actual dependent complex-MUB4 opposite-pair determinant orientation controls')
