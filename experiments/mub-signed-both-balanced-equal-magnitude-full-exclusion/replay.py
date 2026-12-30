import sympy as S
c,d,r,j,k,s,l,tau,u,v=S.symbols('c d r j k s l tau u v',real=True);I=S.I;t=1/S.sqrt(2)
g=S.Matrix([c,d,0]);m=S.Matrix([-d,c,0]);n=S.Matrix([0,0,1])
M=S.Matrix([[0,s*r*k,s*r*j],[s*r*k,2*j*k,2*j*j-1+I*l*tau],[s*r*j,2*j*j-1-I*l*tau,-2*j*k]])
def sym(x,y):return x*y.T+y*x.T
L0=2*k*(j*(1+c*c)-s*r*c*d);L1=S.sqrt(2)*k*((c*c-d*d)*s*r+2*c*d*j)
assert S.simplify(S.trace(M*(m*m.T-n*n.T))-L0)==0
assert S.simplify(S.trace(M*sym(g,m)/S.sqrt(2))-L1)==0
Rg=c*s*r*j+d*(2*j*j-1);Dg=d*l*tau;Rm=-d*s*r*j+c*(2*j*j-1)
Lg=2*(u*Rg-v*Dg);Lm=2*(u*Rm-v*c*l*tau);rel=v*Rg+u*Dg
assert S.rem(S.expand(v*Lg+2*Dg-2*u*rel),u*u+v*v-1,u)==0
assert S.rem(S.expand(d*Rm-c*Rg+s*r*j),c*c+d*d-1,d)==0
assert S.rem(S.rem(S.expand(d*v*(Lm+2*u*s*r*j/d+2*c*l*tau/v)-2*c*u*rel),c*c+d*d-1,d),u*u+v*v-1,u)==0
L0,L1,Lg,Lm=S.symbols('L0 L1 Lg Lm',real=True)
for eps in [-1,1]:
 for eta in [-1,1]:
  mu=eps*eta
  A=S.Matrix([[L1,Lg],[-Lg,L1]])
  C,Y=A.inv()*S.Matrix([-L0,-Lm])
  B=S.Matrix([[-L1,mu*Lg],[-mu*Lg,-L1]])
  assert (B*S.Matrix([C,-mu*Y])-S.Matrix([L0,-mu*Lm])).applyfunc(S.simplify)==S.zeros(2,1)
# literal graph-coordinate phase/sign transformations
C,D,p,q=S.symbols('C D p q',real=True);P=S.diag(1,1,-1)
R1=lambda d:S.Matrix([[0,C*t,d*t],[C*t,1,0],[d*t,0,-1]])
R2=lambda d:S.Matrix([[0,d*t,-C*t],[d*t,0,1],[-C*t,1,0]])
assert P*R1(D)*P==R1(-D) and P*R2(D)*P==-R2(-D)
for eps in [-1,1]:
 for eta in [-1,1]:
  mu=eps*eta
  QX=S.diag(1,1,p+I*eps*q);QY=S.diag(1,1,mu*(p+I*eps*q))
  for i,F in enumerate([R1,R2]):
   L=QX*F(-D)*QX.conjugate().T
   R=QY*F(-mu*D)*QY.conjugate().T
   assert (L-(1 if i==0 else mu)*R).applyfunc(S.simplify)==S.zeros(3)
print('PASS: literal odd-even trace functionals, odd-elimination signs, all four phase-sign systems, exact graph/phase normalizer copy')
