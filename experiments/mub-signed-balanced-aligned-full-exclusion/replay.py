import sympy as S
c,d,s,p,q,l=S.symbols('c d s p q l',real=True);t=1/S.sqrt(2);I=S.I
A=S.Matrix([[0,0,t],[0,0,0],[t,0,0]])
B=S.Matrix([[0,s*c*t,0],[s*c*t,1,0],[0,0,-1]])
Z=S.Matrix([[0,s*d*t,0],[s*d*t,0,p+I*l*q],[0,p-I*l*q,0]])
X=[A,B,Z];G=S.Matrix(3,3,lambda i,j:S.simplify(S.trace(X[i]*X[j])))
e=p*p+l*l*q*q;F=s*s*(c*c*e+d*d)-4*e
assert G==S.Matrix([[1,0,0],[0,c*c*s*s+2,c*d*s*s],[0,c*d*s*s,d*d*s*s+2*e]])
D=G.det();K=sum((G.adjugate()[i,j]*X[i]*X[j] for i in range(3) for j in range(3)),S.zeros(3));M=4*D*S.eye(3)/3-K
assert S.factor(2*S.trace(M*M)-D*D+4*F*(s*s*(c*c*e+d*d)+2*e)/3)==0
pairs=[(0,1),(0,2),(1,2)]
W=S.Matrix(3,3,lambda i,j:G.extract(pairs[i],pairs[j]).det())
Y=[X[i]*X[j]-X[j]*X[i] for i,j in pairs]
Kc=S.Matrix(3,3,lambda i,j:-S.re(S.trace(Y[i]*Y[j])))
T=S.Matrix([[1+c*c*s*s/2,c*d*s*s/2,3*c*p*s],[c*d*s*s/2,e+d*d*s*s/2,3*d*p*s],[3*c*p*s,3*d*p*s,F]])
assert (W-Kc-T).applyfunc(S.simplify)==S.zeros(3)
b,z=S.symbols('b z',real=True)
assert S.factor(S.trace((b*B+z*Z.subs(p,0))**3)-S.Rational(3,2)*s*s*b*(c*b+d*z)**2)==0
# literal mixed commutator isometry
D1=S.diag(1,-1,0)/S.sqrt(2);D2=S.diag(1,1,-2)/S.sqrt(6)
def cyc(k):return S.Matrix([[0,k,S.conjugate(k)],[S.conjugate(k),0,k],[k,S.conjugate(k),0]])/S.sqrt(6)
K=[D*C-C*D for D in [D1,D2] for C in [cyc(1),cyc(I)]]
assert S.Matrix(4,4,lambda i,j:-S.trace(K[i]*K[j]))==S.eye(4)
print('PASS: actual image Gram, exact fourth moment factor, full wedge Gram identity, binary cubic factor, actual mixed commutator isometry')
