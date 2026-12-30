import sympy as S
r,t,s,l,w=S.symbols('r t s l w',nonzero=True,real=True);I=S.I;u=1/(l*w)
def build(R,T,Tau,sign,kind='solved',custom=None):
 D=1+R*R;H=1+Tau*Tau;A0=sign*s*T;B2=H/(Tau*Tau);den=A0*A0*(R*R-1)**2/D**2+B2/D
 if kind=='solved':
  C=S.factor(R/D*(A0*A0*(R*R-1)/D+B2)/den);ds=S.factor(R*A0*(R*R-2)/(Tau*D)/den)
 elif kind=='simple':
  C=(3*R*R-1)/(2*R**3);ds=sign*D*(2*R*R-1)/(2*R**3*Tau*s*T)
 else:C,ds=custom
 g=S.Matrix([R,1]);m=S.Matrix([-1,R])
 A=S.zeros(3);v=g*(1+I*Tau);A[:2,2]=v;A[2,:2]=S.conjugate(v.T)
 B=S.zeros(3);B[:2,:2]=(m*m.T+C*(g*m.T+m*g.T))/D;B[2,2]=-1;v=ds*g*(Tau-I)/D;B[:2,2]=v;B[2,:2]=S.conjugate(v.T)
 Z=S.zeros(3);Z[:2,:2]=ds*H*(g*m.T+m*g.T)/D;v=(-C*g+m)*(Tau-I);Z[:2,2]=v;Z[2,:2]=S.conjugate(v.T)
 return [A,B,Z],C,ds,den
O=S.Matrix([[1,0,0],[0,0,-1],[0,1,0]])
def Tmap(P):
 Q=P.copy()
 for i,j in [(0,1),(1,0),(0,2),(2,0)]:Q[i,j]=s*S.re(Q[i,j])
 for i,j in [(1,2),(2,1)]:Q[i,j]=S.re(Q[i,j])+I*l*S.im(Q[i,j])
 return Q
X,cx,dx,den=build(r,t,w,-1);Y,cy,dy,deny=build(t,r,u,1);Y=[O*P*O.T for P in Y]
for i,j in [(0,0),(0,1),(0,2),(1,0),(2,0)]:assert S.factor(S.trace(Tmap(X[i])*Y[j]))==0
for R0,T0,Tau,C0,Dx0,den0 in [(r,t,w,cx,dx,den),(t,r,u,cy,dy,deny)]:
 R=R0*R0;T=T0*T0;f=-R*R+4*R-1;g=(2*R-1)*(1+R)
 N=s*s*T*f+g*(1+1/Tau**2)
 assert S.factor(2*(C0*C0+Dx0*Dx0*(1+Tau*Tau)/(1+R))-1-N/((1+R)**2*den0))==0
# Check actual independent equations on arbitrary even parameters, before imposing their solved values.
C,Dd=S.symbols('C Dd',real=True)
X0,_,_,_=build(r,t,w,-1,'custom',(C,Dd))
# For generic C,Dd, the two cross equations are independent; solved pair above is unique.
L=[S.trace(Tmap(X0[i])*Y[0]) for i in [1,2]]
A,b=S.linear_eq_to_matrix(L,[C,Dd]);assert S.factor(A.det())!=0
assert all(S.factor(z.subs({C:cx,Dd:dx}))==0 for z in L)
# Literal odd-even equations in scaled variables, including all coefficient signs.
for side in ['X','Y']:
 if side=='X':
  Xc,_,_,_=build(r,t,w,-1,'custom',(C,Dd));opp=Y[0]
  traces=[S.trace(Tmap(Xc[i])*opp) for i in [1,2]]
  rr,tt,ww,sg=r,t,w,-1
 else:
  Yc,_,_,_=build(t,r,u,1,'custom',(C,Dd));Yc=[O*V*O.T for V in Yc]
  traces=[S.trace(Tmap(X[0])*Yc[i]) for i in [1,2]]
  rr,tt,ww,sg=t,r,u,1
 DD=1+rr*rr;HH=1+ww*ww;AA=sg*s*tt
 equations=[AA*(rr*rr-1)*C-HH*Dd/ww-AA*rr,
            DD*C/ww+AA*(rr*rr-1)*Dd-DD*rr/ww]
 for trace,eq in zip(traces,equations):
  ratio=S.factor(trace/eq)
  assert not ratio.has(C,Dd)
  # Exact proportionality; factors simplified below in mathematical proof by nonzero r,t,w,l,s.
  assert S.factor(trace-ratio*eq)==0
  print('odd-even proportional factor',side,ratio)

# Reduced actual even-even traces
X,_,_,_=build(r,t,w,-1,'simple');Y,_,_,_=build(t,r,u,1,'simple');Y=[O*P*O.T for P in Y]
R,T,z,h=S.symbols('R T z h',real=True)
F=-R*(-T*T+4*T-1)/((2*T-1)*(1+T));G=-T*(-R*R+4*R-1)/((2*R-1)*(1+R));zz=(F+G-1)/(F*G);hh=F/(G-1)
P=4*R**3*T**3+10*R**3*T**2-10*R**3*T+2*R**3+10*R**2*T**3+2*R**2*T**2-5*R**2*T+3*R**2-10*R*T**3-5*R*T**2+5*R*T+2*T**3+3*T**2-1
Q=4*R**3*T**3-18*R**3*T**2+12*R**3*T-2*R**3-10*R**2*T**3+R**2*T**2+8*R**2*T-3*R**2+19*R*T**3+14*R*T**2-5*R*T-3*T**3-5*T**2-T+1
Qswap=Q.xreplace({R:T,T:R});K=S.factor((R+1)*(2*R-1)*(T+1)*(2*T-1)*(F+G-1));L0=S.factor((R+1)*(2*R-1)*(G-1))
targets=[-P,-K*Q/(R*T*(T+1)*(R**2-4*R+1)*(T**2-4*T+1)),(2*R-1)*K*Qswap/(T*(T+1)*(2*T-1)*(R**2-4*R+1)*L0)]
for (i,j),target in zip([(1,1),(1,2),(2,1)],targets):
 E=S.factor(S.together(S.trace(Tmap(X[i])*Y[j])));n,den=E.as_numer_denom();n=S.rem(S.expand(n),l*l+s*s-1,l)
 P0=S.Poly(n,r,t,s,w);mn=[min(m[i] for m,c in P0.terms()) for i in range(4)];N=0
 for m,c in P0.terms():
  ex=[a-b for a,b in zip(m,mn)];assert all(e%2==0 for e in ex)
  N+=c*R**(ex[0]//2)*T**(ex[1]//2)*z**(ex[2]//2)*h**(ex[3]//2)
 assert S.factor(S.together(N.subs({z:zz,h:hh})-target))==0
p1=S.resultant(P,Q,T);p2=S.resultant(Q,Qswap,T)
assert S.expand(p1+1296*R**5*(R+1)**6*(2*R-1)**2*(R**2+3*R-1)**2)==0
assert S.expand(p2-1296*R**5*(R+1)**5*(11*R**2-13*R+3)*(4*R**6-28*R**5+32*R**4+17*R**3-13*R**2-R+1))==0
assert S.monic(S.gcd(p1,p2))==S.expand(R**5*(R+1)**5)
print('PASS: actual odd cross equations, true circle norm reductions, actual even cross polynomial reductions, two resultant identities and exact gcd')
