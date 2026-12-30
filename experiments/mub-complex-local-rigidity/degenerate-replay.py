import sympy as s
I=s.I;W=-s.Rational(1,2)+I*s.sqrt(3)/2
F=s.Matrix(3,3,lambda i,j:W**(i*j)/s.sqrt(3)).applyfunc(s.simplify)
Fs=F.conjugate().T;aa=s.diag(1,W,W);cc=aa.conjugate();eta=s.symbols('eta0:3');xi=s.symbols('xi0:3')
for a,c,expect in [(aa,cc,s.sqrt(3)-3*I),(cc,aa,-s.sqrt(3)-3*I)]:
 H0=(Fs*a*F).applyfunc(s.simplify);H1=(Fs*c*Fs).applyfunc(s.simplify)
 eq=[s.simplify(2*I*H1[i,j]+eta[i]*s.conjugate(H0[i,j])-H0[i,j]*xi[j]) for i in range(3) for j in range(3)]
 sol=s.solve(eq,[*eta,*xi]);assert len(sol)==6 and all(s.simplify(sol[e]-v)==0 for e,v in zip(eta,[expect,0,0]))
w=s.symbols('w');h=s.symbols('h',real=True);Z,T,L,Zb,Tb,Lb=s.symbols('Z T L Zb Tb Lb')
red=lambda x:s.rem(s.expand(x),w*w+w+1,w)
bar=lambda x:red(x.subs({w:w*w,Z:Zb,Zb:Z,T:Tb,Tb:T,L:Lb,Lb:L},simultaneous=True))
b0=-w+h*L;z=h*Z;t=h*T;zw=-h*Zb+h*h*Z*Z;tw=-h*Tb+h*h*T*T
u=[b0,red(w*b0*z),red(w*b0*zw)];v=[1,red(w*w*t),red(w*w*tw)]
e=[red(v[i]-u[i]) for i in range(3)]
corr=red(sum(e[i]*bar(e[(i+1)%3]) for i in range(3)))
coef=red(s.expand(corr).coeff(h,2))
assert red(coef-(L*(Zb-w*Tb)-Lb*(Zb-w*w*Tb)-2*(T*T+T*Z+Z*Z)))==0
V=[red(u[i]+w*v[i]) for i in range(3)]
assert red(s.expand(V[0]).coeff(h,1)-L)==0
assert red(s.expand(V[1]).coeff(h,1)-(T-w*w*Z))==0
assert red(s.expand(V[2]).coeff(h,1)-(w*w*Zb-Tb))==0
a,b,x,y=s.symbols('a b x y',real=True);ell=-I*a+I*s.conjugate(W)*b
Z=x+I*a;T=y+I*b
C=ell*(s.conjugate(Z)-W*s.conjugate(T))-s.conjugate(ell)*(s.conjugate(Z)-s.conjugate(W)*s.conjugate(T))-2*(T*T+T*Z+Z*Z)
J=s.Matrix([s.im(T*s.conjugate(Z)),s.im(C)]).jacobian([x,y]).subs({x:0,y:0})
assert s.expand(J.det()+6*(a*a+a*b+b*b))==0
print('Exact anchor axis solution, secondary quadratic expansion and full odd determinant PASS')
