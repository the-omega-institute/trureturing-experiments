import sympy as S
c,d,s,p,q,l=S.symbols('c d s p q l',real=True);t=1/S.sqrt(2);I=S.I
A=S.Matrix([[0,0,0],[0,0,q+I*l*p],[0,q-I*l*p,0]])
B=S.Matrix([[1,-s*c*t,0],[-s*c*t,0,d*t*(p-I*l*q)],[0,d*t*(p+I*l*q),-1]])
Z=S.Matrix([[0,-s*d*t,-s*p],[-s*d*t,0,-c*t*(p-I*l*q)],[-s*p,-c*t*(p+I*l*q),0]])
def red(f):return S.rem(S.rem(S.rem(S.expand(f),d*d+c*c-1,d),q*q+p*p-1,q),l*l+s*s-1,l)
X=[A,B,Z];G=S.Matrix(3,3,lambda i,j:red(S.trace(X[i]*X[j])));D=red(G.det());K=sum((G.adjugate()[i,j]*X[i]*X[j] for i in range(3) for j in range(3)),S.zeros(3)).applyfunc(red);M=(4*D*S.eye(3)/3-K).applyfunc(red)
x,y,z=S.symbols('x y z',real=True)
N=x*y*y*z**3-2*x*y*z-x*z+2*x-4*y*y*z*z+5*y*z*z-z*z
assert red(3*(2*S.trace(M*M)-D*D)-4*D*N.subs({x:c*c,y:p*p,z:s*s}))==0
a=-x*y*z*z-x*z+2*x-2*y*z+2*z
b=x*y*z*z+x*z-2*x-2*y*y*z*z-y*z*z+2*y*z+z
h=-(2*x*y*y*z*z-4*x*y*z*z+4*x*z-2*x-2*y*y*z*z+y*z*z-6*y*z+z*z-3*z)/2
a0,b0,h0=[u.subs({x:c*c,y:p*p,z:s*s}) for u in [a,b,h]]
J=-c*d*(p*p*s**4+s*s-2);K1=S.sqrt(2)*c*p*q*s*s*(s*s+8)/2;K2=S.sqrt(2)*d*p*q*s*s*(2*p*p*s*s+s*s+6)/2
T=S.Matrix([[a0,J,K1],[J,b0,K2],[K1,K2,h0]])
pairs=[(0,1),(0,2),(1,2)];W=S.Matrix(3,3,lambda i,j:red(G.extract(pairs[i],pairs[j]).det()));Y=[X[i]*X[j]-X[j]*X[i] for i,j in pairs];Kc=S.Matrix(3,3,lambda i,j:red(-S.re(S.trace(Y[i]*Y[j]))))
assert all(red(v)==0 for v in W-Kc-T)
ab=x*(1-x)*(y*z*z+z-2)**2;ac=x*y*(1-y)*z*z*(z+8)**2/2;bc=(1-x)*y*(1-y)*z*z*(2*y*z+z+6)**2/2;abc=-x*(1-x)*y*(1-y)*z*z*(y*z*z+z-2)*(z+8)*(2*y*z+z+6)/2
det=S.expand(a*b*h+2*abc-a*bc-b*ac-h*ab)
assert red(T.det()-det.subs({x:c*c,y:p*p,z:s*s}))==0
P=8*y**3*z**2-2*y*y*z**3+2*y*y*z*z-16*y*y*z-y*z**3-11*y*z*z+28*y*z-8*y+z*z-3*z+2
assert S.expand(S.resultant(N,det,x)+18*y*z**3*(y-1)*(y*z-1)**2*(y*z*z+z-2)*P)==0
u,v=S.symbols('u v');P0=S.Poly(S.expand(P.subs({y:u/4,z:1-v})),u,v)
bern=S.Matrix(4,4,lambda i,j:sum(P0.coeff_monomial(u**a*v**b)*S.binomial(i,a)/S.binomial(3,a)*S.binomial(j,b)/S.binomial(3,b) for a in range(i+1) for b in range(j+1)))
assert bern==S.Matrix([[0,S.Rational(1,3),1,2],[S.Rational(2,3),S.Rational(11,12),S.Rational(10,9),S.Rational(4,3)],[1,S.Rational(31,24),S.Rational(10,9),S.Rational(2,3)],[S.Rational(9,8),S.Rational(3,2),1,0]])
sub={y:0,x:z*z/(2-z)}
assert S.simplify((a*b-ab).subs(sub))==0
assert S.simplify(h.subs(sub)-3*z*(1-z)*(z+2)/(2*(2-z)))==0
X0=[V.subs({p:0,q:1}) for V in X];A0,B0,Z0=X0
v0=-c*d*(2-s*s)*B0+s*s*(s*s+2)*Z0
assert S.trace(A0*v0)==0 and S.trace(A0**3)==0
assert S.simplify(S.trace(A0*v0*v0))==0
assert S.simplify(S.trace(A0*A0*v0)-c*d*(2-s*s))==0
R=S.factor(S.trace(A0*A0*v0)*S.trace(v0*v0)-S.trace(A0*A0)*S.trace(v0**3))
r=S.rem(red(R),c*c-s**4/(2-s*s),c)
assert S.factor(r+12*c*d*s**6*(s-1)*(s+1)*(s*s+2))==0
print('PASS: exact actual moment factor, commutator wedge Gram, resultant, 16 Bernstein coefficients, zero-phase kernel and binary cubic harmonic residual')
