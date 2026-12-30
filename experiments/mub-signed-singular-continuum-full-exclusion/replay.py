import sympy as S
I=S.I;t=1/S.sqrt(2)
P=S.Matrix([[S.sqrt(3)/3,S.sqrt(6)/6,0],[S.sqrt(6)/6,0,0],[0,0,-S.sqrt(3)/3]])
J=S.Matrix([[0,0,0],[0,0,t],[0,t,0]])
K=S.Matrix([[0,0,S.sqrt(3)*I/3],[0,0,-S.sqrt(6)*I/6],[-S.sqrt(3)*I/3,S.sqrt(6)*I/6,0]])
L=[P,J,K]
assert S.Matrix(3,3,lambda i,j:S.trace(L[i]*L[j]))==S.eye(3)
x,y,z=S.symbols('x y z',real=True)
M=x*(P*J-J*P)+y*(P*K-K*P)+z*(J*K-K*J)
assert S.simplify(M.det()-I*S.sqrt(3)*z*(3*x*x+3*y*y-2*z*z)/36)==0
assert (P[:2,:2]+S.sqrt(3)*S.eye(2)/3).det()!=0
# actual U reference completeness from literal diagonal/circulant and Q
D1=S.diag(1,-1,0)*t;D2=S.diag(1,1,-2)/S.sqrt(6)
def cyc(u,v,w):return S.Matrix([[0,u,S.conjugate(w)],[S.conjugate(u),0,v],[w,S.conjugate(v),0]])
A=[D1,D2,cyc(1,1,1)/S.sqrt(6),cyc(I,I,I)/S.sqrt(6)]
q=S.Matrix([[-1,S.Rational(1,2),S.Rational(1,2)],[S.Rational(1,2),S.Rational(1,2),S.Rational(1,2)],[S.Rational(1,2),S.Rational(1,2),S.Rational(1,2)]])/S.sqrt(3)
h=I*S.Matrix([[0,1,1],[-1,0,0],[-1,0,0]])/2
R=I*(q*h-h*q)/S.sqrt(2)
O=S.Matrix([[1,0,0],[0,t,t],[0,t,-t]])
for X in L:
 X=O*X*O.T
 assert S.simplify(S.trace(X*q))==0
 assert (X-sum((S.trace(X*Y)*Y for Y in A),S.zeros(3))).applyfunc(S.simplify)==S.zeros(3)
R0=O.T*R*O
assert (R0*P-P*R0).applyfunc(S.simplify)==S.zeros(3)
assert S.simplify(S.trace(I*(R0*J-J*R0)*K))**2==S.Rational(1,2)
# realification
omega=(-1+I*S.sqrt(3))/2
D=S.diag(1,S.conjugate(omega),omega)
E=S.Matrix.hstack(S.ones(3,1)/S.sqrt(3),S.Matrix([0,1,-1])/S.sqrt(2),S.Matrix([2,-1,-1])/S.sqrt(6))
F0=S.sqrt(S.Rational(2,5))*P-S.sqrt(S.Rational(3,5))*K;M0=S.sqrt(S.Rational(3,5))*P+S.sqrt(S.Rational(2,5))*K
Jp=S.Matrix([[0,S.sqrt(3)/3,0],[S.sqrt(3)/3,0,-S.sqrt(6)/6],[0,-S.sqrt(6)/6,0]])
Fp=S.Matrix([[-2*S.sqrt(30)/15,0,S.sqrt(15)/15],[0,S.sqrt(30)/30,0],[S.sqrt(15)/15,0,S.sqrt(30)/10]])
Mp=S.Matrix([[S.sqrt(5)/10,0,S.sqrt(10)/10],[0,-3*S.sqrt(5)/20,S.sqrt(5)*I/4],[S.sqrt(10)/10,-S.sqrt(5)*I/4,S.sqrt(5)/20]])
for X,Y in zip([J,F0,M0],[Jp,Fp,Mp]):
 assert (E.T*D.conjugate().T*O.T*X*O*D*E-Y).applyfunc(lambda v:S.simplify(S.expand_complex(v)))==S.zeros(3)
s,l=S.symbols('s l',nonzero=True,real=True)
A=[]
for P0 in [Jp,Fp,Mp]:
 T=P0.copy()
 for i,j in [(0,1),(1,0),(0,2),(2,0)]:T[i,j]/=s
 for i,j in [(1,2),(2,1)]:T[i,j]=S.re(T[i,j])+I*S.im(T[i,j])/l
 A.append(T)
G=S.Matrix(3,3,lambda i,j:S.simplify(S.trace(A[i]*A[j])))
Gi=G.inv()
B=(sum((Gi[i,j]*A[i]*A[j] for i in range(3) for j in range(3)),S.zeros(3))+S.diag(1,S.Rational(1,2),S.Rational(1,2))-4*S.eye(3)/3).applyfunc(S.factor)
target=-(s-2)*(s+2)*(l*l*s*s+8*l*l+3*s*s)/(2*(s*s+2)*(3*l*l*s*s+6*l*l+13*s*s+2))
assert S.factor(S.trace(B*B)-S.Rational(1,2)-target)==0
print('PASS: literal U span, SO2 generator, commutator cubic, exact realification, inverse Gram and strict fourth-moment factor')
