import sympy as s
k,C,S,k1,k2,h=s.symbols('k C S k1 k2 h',real=True,nonzero=True)
I=s.I
N1=s.Matrix([[1,k*C/s.sqrt(2),0],[k*C/s.sqrt(2),0,S/s.sqrt(2)],[0,S/s.sqrt(2),-1]])
N2=s.Matrix([[0,k*S/s.sqrt(2),k],[k*S/s.sqrt(2),0,-C/s.sqrt(2)],[k,-C/s.sqrt(2),0]])
J=N1*N2-N2*N1
simp=lambda p:s.factor(s.rem(s.expand(s.together(p).as_numer_denom()[0]),s.Poly(S*S+C*C-1,S),S).as_expr())/s.together(p).as_numer_denom()[1]
w=s.Matrix([-J[1,2],J[0,2],-J[0,1]]).applyfunc(simp)
assert (w-s.Matrix([-s.sqrt(2)*C*(k-1)*(k+1)/2,3*k/2,0])).applyfunc(simp)==s.zeros(3,1)
m=s.Matrix([0,1,0]);Z=(m*w.T+w*m.T)/2-(m.dot(w))/3*s.eye(3)
E=lambda i,j:s.eye(3)[:,i]*s.eye(3)[:,j].T
B=[s.diag(1,0,-1)/s.sqrt(2),s.diag(1,-2,1)/s.sqrt(6),(E(0,1)+E(1,0))/s.sqrt(2),(E(0,2)+E(2,0))/s.sqrt(2),(E(1,2)+E(2,1))/s.sqrt(2)]
M=s.Matrix([[simp(s.trace(a*b)) for b in B] for a in [N1,N2,Z]])
U=s.Matrix.hstack(s.Matrix([C*k/S,s.sqrt(3)*C*(k*k-1)/(3*S*k),-s.sqrt(2)/S,1,0]),s.Matrix([-s.sqrt(2)/(2*S),-s.sqrt(6)*C*C*(k*k-1)/(6*S*k*k),C/(S*k),0,1]))
assert (M*U).applyfunc(simp)==s.zeros(3,2)
T=s.diag(1,1,h,h,1)
G=U.subs(k,k1).T*T*U.subs(k,k2)
A=4*C*C*k1*k1*k2*k2-C*C*k1*k1-C*C*k2*k2+C*C
assert simp(G[0,0]*3*S*S*k1*k2-(A+3*S*S*h*k1*k2+6*h*k1*k2))==0
assert simp(G[0,1]*(-6*S*S*k1*k2*k2)/(s.sqrt(2)*C)-(A+3*S*S*k1*k1*k2*k2+6*h*k1*k2))==0
# S=0 boundary, C=±1 checked in full sign.
for sig in [-1,1]:
 U0=s.Matrix.hstack(s.Matrix([-sig*k/s.sqrt(2),sig*(1-k*k)/(s.sqrt(6)*k),1,0,0]),s.Matrix([0,0,0,1,s.sqrt(2)*sig*k]))
 assert (M.subs({S:0,C:sig})*U0).applyfunc(s.simplify)==s.zeros(3,2)
 G0=U0.subs(k,k1).T*T*U0.subs(k,k2)
 assert s.expand(G0[1,1]-(h+2*k1*k2))==0
 assert s.expand(G0[0,0]*6*k1*k2-(3*k1*k1*k2*k2+(1-k1*k1)*(1-k2*k2)+6*h*k1*k2))==0
# final boundary polynomial after phase identity
r,t,p=s.symbols('r t p',real=True)
poly=(r*r-r*(1-8*p)+p)-(2*r+1)**2*p
assert s.expand(poly-r*(r-1)*(1-4*p))==0
print('PASS exact Fourier even orientation matrices, commutator hollow vector, both nullspace bases and weighted pairing contradictions')
