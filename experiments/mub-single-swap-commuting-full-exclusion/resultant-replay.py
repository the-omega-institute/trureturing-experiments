import sympy as s
c,d,x,y,v=s.symbols('c d x y v',real=True)
C,X=s.symbols('C X')
t1=-c*y;t2=d*x;h=t1*t1+t2*t2;G=v*v+h
g=s.Matrix([v,t1,t2]);m=s.Matrix([h,-v*t1,-v*t2]);n=s.Matrix([0,-t2,t1])
N=s.Matrix([[s.Rational(2,3),v*t1,v*t2],[v*t1,-2*d*d/3,0],[v*t2,0,-2*c*c/3]])
E=s.diag(1,0,0);M=s.Matrix([[0,c*x,d*y],[c*x,0,0],[d*y,0,0]])
gb=s.groebner([c*c+d*d-1,x*x+y*y-s.Rational(2,3),v*v-s.Rational(1,3)],d,y,v,c,x)
def red(p):return gb.reduce(s.expand(p))[1]
G=red(G)
def vals(A):return tuple(red(a) for a in [(m.T*A*m)[0]-G*(n.T*A*n)[0],2*(m.T*A*n)[0],(g.T*A*m)[0],(g.T*A*n)[0]])
WNr,WNi,VNr,VNi=vals(N)
def res(A):
 Wr,Wi,Vr,Vi=vals(A)
 return red(Wr*VNr+G*Wi*VNi-WNr*Vr-G*WNi*Vi),red(Wi*VNr-Wr*VNi-WNi*Vr+WNr*Vi)
e0,e1=res(E);m0,m1=res(M);det=red(e0*m1-e1*m0)
Q=-216*C**4*X**2+144*C**4*X+216*C**3*X**3+216*C**3*X**2-252*C**3*X+4*C**3-324*C**2*X**3-54*C**2*X**2+198*C**2*X+12*C**2+162*C*X**3-72*C*X-18*C-27*X**3+9*X+2
fact=4*c*d*(6*C*X-2*C-3*X)**3*(6*C*X-2*C-3*X-1)*Q/19683
assert red(det-fact.subs({C:c*c,X:x*x}))==0
D=1-C;Y=s.Rational(2,3)-X;L1=C*Y;L2=D*X;GG=s.Rational(1,3)+L1+L2
A0=s.Rational(2,9)+s.Rational(2,3)*(C*L1+D*L2)
N2=s.Rational(4,9)*(1+C*C+D*D)+s.Rational(2,3)*(L1+L2)
H=s.Rational(1,3)*(s.Rational(2,3)+L1+L2)**2+L1*(s.Rational(1,3)-2*D/3)**2+L2*(s.Rational(1,3)-2*C/3)**2
f=-s.Rational(81,2)*(2*N2*GG*GG+3*A0*A0-6*H*GG)
r=s.resultant(f,Q,X)
want=22674816*C**5*(C-1)**5*(2*C-1)**9*(4*C**4-8*C**3-20*C*C+24*C+9)
assert s.expand(r-want)==0
assert s.expand((4*C**4-8*C**3-20*C*C+24*C+9)-(4*(C*(1-C))**2+24*C*(1-C)+9))==0
print('Exact determinant reduction, full resultant, positivity factor PASS')
