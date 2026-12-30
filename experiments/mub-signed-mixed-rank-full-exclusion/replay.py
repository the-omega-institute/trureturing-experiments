import sympy as S
c,z,s,e=S.symbols('c z s e',real=True)
t=1/S.sqrt(2)
R=S.Matrix([[0,t,0],[t,0,1],[0,1,0]])
W=S.Matrix([[0,0,t],[0,1,0],[t,0,-1]])
V=S.Matrix([[1,0,-t],[0,0,0],[-t,0,-1]])
O=S.Matrix([[c,-z,0],[z,c,0],[0,0,1]])
Z=S.Matrix([[0,0,0],[0,0,S.I*t],[0,-S.I*t,0]])
def red(p):return S.rem(S.expand(p),z*z+c*c-1,z)
def matred(A):return A.applyfunc(red)
def T(P):
 P=matred(O*P*O.T)
 for i,j in [(0,1),(1,0),(0,2),(2,0)]:P[i,j]*=s
 return P
X=[T(R),T(W),T(V)+e*Z]
G=S.Matrix(3,3,lambda i,j:red(S.trace(X[i]*X[j])))
D=red(G.det())
A=G.adjugate().applyfunc(red)
assert matred(A*G-D*S.eye(3))==S.zeros(3)
K=matred(sum((A[i,j]*X[i]*X[j] for i in range(3) for j in range(3)),S.zeros(3)))
B=matred(4*D*S.eye(3)/3-K)
L=16*c**4*(s**4+s**2-2)-24*c**2*s**4+24*c**2*s**2+9*s**4-36*s**2
assert red(3*(2*S.trace(B*B)-D*D)+c*c*e*e*D*L)==0
assert S.expand(L+12*s**2+15*s**4-(16*c**4*(s**4+s**2-2)+24*(c*c-1)*s*s*(1-s*s)))==0
Y=[P.subs({c:0,z:1}) for P in X]
assert G.subs({c:0,z:1})==S.diag(3*s*s,3,3+e*e)
Q2=4*S.eye(3)/3-Y[0]**2/(3*s*s)-Y[1]**2/3-Y[2]**2/(3+e*e)
assert Q2.applyfunc(S.simplify)==S.diag(S.Rational(1,2),S.Rational(1,2),0)
a,b=S.symbols('a b',real=True)
assert S.expand(2*(a**4+b**4+(-a-b)**4)-(a*a+b*b+(a+b)**2)**2)==0
print('PASS: actual physical adjugate, exact fourth-moment factor, sign algebra, axis c=0 Gram, literal fourth operator square, traceless fourth moment')
