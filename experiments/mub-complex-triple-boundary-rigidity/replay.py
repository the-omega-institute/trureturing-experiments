import sympy as S
I=S.I;R=S.sqrt(3);om=(-1+I*R)/2
F=S.Matrix(3,3,lambda i,j:om**(i*j)/R).applyfunc(S.simplify);Fs=F.conjugate().T
aa=S.diag(1,om,om);cc=aa.conjugate();s,t=S.symbols('s t',real=True)
gb=S.groebner([s*s+t*t-1],t,s,extension=[I,R])
def red(z):return S.simplify(gb.reduce(S.expand(z))[1])
def qmul(q,r):
 a,b=q;c,d=r
 return red(a*c-b*S.conjugate(d)),red(a*d+b*S.conjugate(c))
def qc(q):return S.conjugate(q[0]),-q[1]
def qeq(q,r):return all(red(a-b)==0 for a,b in zip(q,r))
for a,c in [(aa,cc),(cc,aa)]:
 H0=(Fs*a*F).applyfunc(S.simplify);H1=(Fs*c*Fs).applyfunc(S.simplify)
 q=[[ (red(R*s*H0[i,j]),red(R*t*H1[i,j])) for j in range(3)] for i in range(3)]
 axes=[]
 for j in range(3):
  xi=qmul(qmul(qc(q[1][j]),(I,0)),q[1][j])
  assert qeq(xi,qmul(qmul(qc(q[2][j]),(I,0)),q[2][j]))
  axes.append(qmul(qmul(q[0][j],xi),qc(q[0][j])))
 assert all(qeq(axes[0],a) for a in axes[1:])
 p=qmul(q[0][0],qc(q[1][0]))
 assert red(p[1]*S.conjugate(p[1])-3*s*s*t*t)==0
# Uniform scalar odd derivative at any actual singleton
a,A,B=S.symbols('a A B',real=True);psi=S.symbols('psi',real=True)
# Re A = -1/(2a) gives 2-2a Re A=3
assert S.simplify(2-2*a*(-1/(2*a)))==3
# Cross coefficients of first relative autocorrelation are independent of base imaginary part.
rho,x,y=S.symbols('rho x y',real=True);r=-S.Rational(1,2)+I*rho;f1=-x-I*y;f2=-x+I*y
cor=r*S.conjugate(f1)+f1+S.conjugate(f2)+S.conjugate(r)*f2
assert S.expand(cor+x+3*I*y)==0
# Second relative Taylor coefficient with arbitrary fixed normalized parameters.
h=S.symbols('h',real=True);Z,T,K,L,Zb,Tb,Kb,Lb=S.symbols('Z T K L Zb Tb Kb Lb')
bar=lambda q:S.expand(q.subs({Z:Zb,Zb:Z,T:Tb,Tb:T,K:Kb,Kb:K,L:Lb,Lb:L},simultaneous=True))
e=[-1+h*K,h*(T+Z)-h*h*L*Z,-h*(Tb+Zb)+h*h*(T*T+Z*Z+L*Zb)]
coef=S.expand(sum(e[i]*bar(e[(i+1)%3]) for i in range(3))).coeff(h,2)
assert S.expand(coef-((K-Kb)*(Tb+Zb)-(L-Lb)*Zb-2*(T*T+T*Z+Z*Z)))==0
# The actual finite/maximal tilt identities reduce to the same two real coefficients.
eps,rho,M,U,y=S.symbols('eps rho M U y',real=True,positive=True)
x=rho/eps*M
assert S.factor((x*x+M*M).subs(rho**2,S.Rational(3,4)-eps**2)-3*M*M/(4*eps*eps))==0
assert S.simplify((eps*M+rho*x).subs(rho**2,S.Rational(3,4)-eps**2)-3*M/(4*eps))==0
# At saturation odd derivative determinant.
a,b,X,Y=S.symbols('a b X Y',real=True)
kt=-a/2-b;kz=-a-b/2;Z=X+I*a;T=Y+I*b
C=2*I*(kt*S.conjugate(T)+kz*S.conjugate(Z))-2*(T*T+T*Z+Z*Z)
J=S.Matrix([S.im(T*S.conjugate(Z)),S.im(C)]).jacobian([X,Y]).subs({X:0,Y:0})
assert S.expand(J.det()+6*(a*a+a*b+b*b))==0
print('Exact common-tilt axes, all-column consistency, epsilon mass, uniform endpoint residuals and odd determinant PASS')
