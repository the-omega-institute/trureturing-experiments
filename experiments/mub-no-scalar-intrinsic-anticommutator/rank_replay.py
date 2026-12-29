import sympy as s
from itertools import product
I=s.I
E=lambda i,j:s.eye(3)[:,i]*s.eye(3)[:,j].T
R=lambda c,h:(c*(E(0,0)-E(1,1))+h*(E(0,1)+E(1,0)))/s.sqrt(2)
I0=I*(E(1,0)-E(0,1))/s.sqrt(2)
a,c,h=s.symbols('a c h',real=True)
assert (R(c,h)*I0+I0*R(c,h)).applyfunc(s.simplify)==s.zeros(3)
u,v,z,C,S=s.symbols('u v z C S',real=True)
V=s.Matrix([u,v*(C+I*S),z]);P=V*V.H
assert s.simplify(s.trace(P*I0)-s.sqrt(2)*u*v*S)==0
assert s.simplify(s.trace(P*R(c,h))-(c*(u*u-v*v*(C*C+S*S))+2*h*C*u*v)/s.sqrt(2))==0
t=s.symbols('t',real=True)
poly=a*c*(t*t-1)+2*(a*h*C-S)*t
assert s.simplify(poly.subs(t,-1/t)+poly/t**2)==0
# General rank-(3,4) equal-singular case, literal moment constraints.
a,b,c,d,e,f,g=s.symbols('a b c d e f g',real=True)
X=s.Matrix([[a,b,c],[b,d,e],[c,e,-a-d]])
Y=s.Matrix([[f,-a,g],[-a,-b,-c],[g,-c,-f+b]])
M=X*X+Y*Y-s.diag(s.Rational(1,2),s.Rational(1,2),1)
assert X[:,0]+Y[:,1]==s.zeros(3,1)
assert s.expand((s.trace(X*X)-1)/2-M[1,1]-(a*d-b*b))==0
assert s.expand((s.trace(Y*Y)-1)/2-M[0,0]-(-b*f-a*a))==0
assert s.expand(s.trace(X*Y)+2*M[0,1]-(a*b+d*f))==0
assert s.expand(M[0,1].subs({a:0,b:0})-c*(e-g))==0
assert s.expand(M[0,2].subs({a:0,b:0})+c*d)==0
assert s.expand(M[1,2].subs({a:0,b:0})-c*f)==0
X0=X.subs({a:0,b:0,d:0,f:0,g:e})
Y0=Y.subs({a:0,b:0,d:0,f:0,g:e})
assert X0[:,0]==s.Matrix([0,0,c]) and Y0[:,1]==s.Matrix([0,0,-c])
assert X0[:,1]+Y0[:,0]==s.Matrix([0,0,2*e])
# Symbolic distinct-slope ratio test.
p,q,l=s.symbols('p q l',real=True)
num=s.factor((1+l*l*p)*(1+q)-(1+l*l*q)*(1+p))
assert s.expand(num-(l*l-1)*(p-q))==0
# Complementary R support inner product and shared pure-offdiagonal case.
r,t,v,w=s.symbols('r t v w',real=True)
R1=s.Matrix([[0,0,0],[0,r,t],[0,t,-r]])
R2=s.Matrix([[v,0,w],[0,0,0],[w,0,-v]])
assert s.trace(R1*R2)==r*v
for u,v in product(range(1,4),repeat=2):
    aa=s.Rational(u,5);bb=s.Rational(v,7);ll=s.Rational(2,3)
    k1=aa/(1+aa*aa);k2=bb/(1+bb*bb)
    l1=-ll*aa/(1+ll*ll*aa*aa);l2=-ll*bb/(1+ll*ll*bb*bb)
    if aa!=bb: assert k1*l2-k2*l1!=0
print('PASS rank33 phase polynomial and Pauli anticommutator; rank34 exact moment identities, simultaneous rotated kernels, distinct slope ratio and pure offdiagonal support')
