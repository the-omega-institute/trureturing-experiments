import sympy as S
from itertools import combinations,permutations,product
# Weighted midpoint equations, exact literal six rows. Positive scale symbols abstract.
a,b,c,w,h,L1,L2,L3=S.symbols('a b c w h L1 L2 L3',nonzero=True,real=True)
n=S.Matrix([a,b,c]);I=S.eye(3);one=S.ones(3,1);L=S.diag(L1,L2,L3);Ls=[L1,L2,L3]
u,v,z=L1*L2,L1*L3,L2*L3
Kcross=S.Matrix([[0,-c,b],[c,0,-a],[-b,a,0]])
S0=w*I+(1-w)*n*n.T
F=[S0-h*Kcross,S0+h*Kcross,S.Matrix(3,3,S.symbols('r:9'))];R=F[2]
def e(p,q,r):return u*F[q][:,0].dot(F[r][:,1])+v*F[p][:,0].dot(F[r][:,2])+z*F[p][:,1].dot(F[q][:,2])
def red(f):
 f=S.cancel(f)
 num,den=S.fraction(f);num=S.rem(S.expand(num),h*h-(1-w*w),h)
 return S.factor(S.rem(S.expand(num),c*c-(1-a*a-b*b),c))/den
pairs=[((0,1,2),(1,0,2),1),((0,2,1),(1,2,0),-1),((2,0,1),(2,1,0),1)]
E=[];Fs=[]
for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
 ei,ej,ek=I[:,i],I[:,j],I[:,k]
 E.append((S0*ei).dot(R*L*(ej+ek)))
 Fs.append(n.cross(ei).dot(R*L*(ej-ek)))
 rho=Ls[j]*Ls[k]/Ls[i]
 p,q,sg=pairs[i]
 assert red(e(*p)+e(*q)-2*Ls[i]*(E[i]+2*(1-w*w)*rho*n[j]*n[k]))==0
 assert red(sg*(e(*p)-e(*q))-2*h*Ls[i]*(Fs[i]-2*w*rho*n[i]))==0
# Weighted exact symmetric part linear combinations
P=a*b*c;P2=a*a*b*b+a*a*c*c+b*b*c*c;P3=P*P
s0=w*w;t=1-s0;T=s0+t*P2;A=s0*P2+t*P3
Smat=2*w*S.diag(1/a,1/b,1/c)-one*(w*S.Matrix([1/a,1/b,1/c])+(1-w)*n).T
Sp=(P*Smat).applyfunc(S.cancel)
D=L1*L2*L3
# D here = product L, p1=(L2 L3)^2 etc.
pp=[z*z,v*v,u*u];Qp=sum(p*q for p,q in combinations(pp,2));Pp=S.prod(pp)
Bs=[s0*n[i]**2+t*n[(i+1)%3]**2*n[(i+2)%3]**2 for i in range(3)]
Js=[t*n[(i+1)%3]**2*n[(i+2)%3]**2-s0*n[i]**2 for i in range(3)]
K0=sum(p*b for p,b in zip(pp,Bs))
rhs=[-2*t*(pp[i]/D)*n[(i+1)%3]*n[(i+2)%3]for i in range(3)]
frhs=[2*w*(pp[i]/D)*n[i]for i in range(3)]
for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
 combo=E[i]/n[i]-E[j]/n[j]-E[k]/n[k]-w*Fs[i]/(n[j]*n[k])+w*Fs[j]/(n[i]*n[k])+w*Fs[k]/(n[i]*n[j])
 assert S.cancel(combo-2*(Smat*R*L)[i,i])==0
 value=P*D*(rhs[i]/n[i]-rhs[j]/n[j]-rhs[k]/n[k]-w*frhs[i]/(n[j]*n[k])+w*frhs[j]/(n[i]*n[k])+w*frhs[k]/(n[i]*n[j]))/2
 assert red(value-(K0-2*pp[i]*Bs[i]))==0
 combo2=-E[k]/n[k]-w*Fs[k]/(n[i]*n[j])
 assert S.cancel(combo2-(Smat*R*L)[i,j]-(Smat*R*L)[j,i])==0
 assert S.cancel(P*D*(-rhs[k]/n[k]-w*frhs[k]/(n[i]*n[j]))/2-pp[k]*Js[k])==0
assert red(sum(Bs)-T)==0
for i in range(3):
 assert red(sum(v*v for v in Sp.row(i))-A)==0
 assert red(sum(v*v for v in Sp.adjugate()[:,i])-4*s0*P*P*(T-Bs[i]))==0
M=D*L*Sp
assert red(sum(v*v for v in M)-A*Qp)==0
assert red(M.det(method='domain-ge')+4*s0*P*P*Pp)==0
assert red(sum(v*v for v in M.adjugate())-4*s0*P*P*Pp*(T*sum(pp)-K0))==0
# Check polynomial identity and simple eigenvalue derivative with independent p_i and B_i,T.
p1,p2,p3,B1,B2,B3,AA,TT,mu,lam=S.symbols('p1 p2 p3 B1 B2 B3 A T mu lam')
p=[p1,p2,p3];b0=[B1,B2,B3];kk=sum(x*y for x,y in zip(p,b0));qq=sum(x*y for x,y in combinations(p,2));prod=S.prod(p)
F0=(lam*lam-AA*qq)**2+mu*prod*(2*lam-TT*sum(p)+kk)
# at equality lam^2=A Q and 2lam-T sum p+K=0, partial derivative reduces
U,V=S.symbols('U V')
for i in range(3):
 assert S.expand(S.diff(F0,p[i])-(-2*AA*S.diff(qq,p[i])*(lam*lam-AA*qq)+mu*S.diff(prod,p[i])*(2*lam-TT*sum(p)+kk)+mu*prod*(-TT+b0[i])))==0
assert S.expand(S.diff(F0,lam)-(4*lam*(lam*lam-AA*qq)+2*mu*prod))==0
# Envelope contribution derivative -> B_i by diagonal trace contributions N.
for i in range(3):
 assert S.expand(sum(kk-2*p[j]*b0[j]for j in range(3)if j!=i)/(2*p[i])-b0[i])==0
# Uniform B matching residual cubic, both distinct-root and two-root cases.
ss,x,Q,bb=S.symbols('ss x Q b');B=(1+2*ss)/9;J=(1-4*ss)/9
Fc=(4*J-S.Rational(1,3))*(1-x)*(Q+x*x)+4*B*x*(Q+x*x)-4*J*x*(1-x)
co=S.Poly(Fc,x).all_coeffs()
assert S.cancel(-co[1]/co[0]-(32*ss-5)/(3*(8*ss+1)))==0
assert S.expand(-co[1]-co[0]-8*(ss-1)/9)==0
assert S.factor(Fc.subs({Q:2*bb-3*bb*bb,x:bb}))==-2*bb*(8*ss+1)*(bb-1)*(3*bb-1)/9
assert S.factor((1+2*ss)**2-(1+8*ss))==4*ss*(ss-1)
# The zero-weight boundary: orientation/overlap cyclic difference symbolic.
h0,X,Y=S.symbols('h0 X Y',nonzero=True,real=True)
assert S.expand((1-X*X-h0*h0*Y*Y)-(1-Y*Y-h0*h0*X*X)-(1-h0*h0)*(Y*Y-X*X))==0
# Projection sum/difference axes using Gram matrix of d_i with signed common overlap r.
r0=S.symbols('r',real=True);G=(1-r0)*I+r0*one*one.T
kk=1+2*r0;LL2=2*(1-r0)*kk;MM2=2*(1-r0)
Ui=one-kk*I[:,0];Uj=one-kk*I[:,1];Vi=I[:,1]-I[:,2];Vj=I[:,2]-I[:,0]
assert S.factor((Ui.T*G*Uj)[0]/LL2-(1-2*r0)/2)==0
assert S.factor((Vi.T*G*Vj)[0]/MM2+S.Rational(1,2))==0
assert S.factor((Ui.T*G*Vj)[0]**2/(LL2*MM2)-kk/4)==0
assert S.expand((Ui.T*G*Vj)[0]+(Vi.T*G*Uj)[0])==0
# relative rotation in actual color a,b cross entries
eps=S.symbols('eps');a01=(r0-1+eps)/2;a10=(r0-1-eps)/2
assert S.expand(S.expand(a01*a01+a10*a10).subs(eps**2,kk)-(1+r0*r0/2))==0
# quaternion offdiagonal formula pairs.
sQ,xQ,yQ,zQ=S.symbols('w x y z')
Rot=S.Matrix([[sQ*sQ+xQ*xQ-yQ*yQ-zQ*zQ,2*(xQ*yQ-sQ*zQ),2*(xQ*zQ+sQ*yQ)],[2*(xQ*yQ+sQ*zQ),sQ*sQ-xQ*xQ+yQ*yQ-zQ*zQ,2*(yQ*zQ-sQ*xQ)],[2*(xQ*zQ-sQ*yQ),2*(yQ*zQ+sQ*xQ),sQ*sQ-xQ*xQ-yQ*yQ+zQ*zQ]])
assert S.expand(Rot[1,2]**2+Rot[2,1]**2-8*(yQ*yQ*zQ*zQ+sQ*sQ*xQ*xQ))==0
assert S.expand((1+r0*r0/2)-(1-r0*r0))==3*r0*r0/2
# scalar-zero aggregate inequality algebraic SOS.
x,y,z=S.symbols('x y z')
assert S.expand((x*y+x*z+y*z)**2-3*x*y*z*(x+y+z)-sum((i-j)**2 for i,j in combinations([x*y,x*z,y*z],2))/2)==0
assert S.expand((x+y+z)**2-3*(x*y+x*z+y*z)-sum((i-j)**2 for i,j in combinations([x,y,z],2))/2)==0
# Check proper diagonal gauge sign normalization at the third frame for all 8 kernel sign patterns.
for eu,ev,ez in product((-1,1),repeat=3):
 sa,sb,sd=eu*ev,eu*ez,ev*ez
 assert sa*sb*sd==1
 assert [sb,sd,1]==[ez*eu,ez*ev,ez*ez]
 assert [sa,1,sd]==[ev*eu,ev*ev,ev*ez]
 assert [1,sa,sb]==[eu*eu,eu*ev,eu*ez]
print('PASS weighted literal midpoint, scaled symmetric parts, row/adjugate invariants, trace polynomial and derivative, uniform matching cubic, zero-weight plane overlaps, aggregate SOS, all eight sign gauges')
# Zero-coordinate aggregate equations use signed u,v,z without dividing by any.
U,V,Z=S.symbols('U V Z',real=True)
Fz=[(n*n.T-Kcross),(n*n.T+Kcross),R]
def e0(p,q,r):return U*Fz[q][:,0].dot(Fz[r][:,1])+V*Fz[p][:,0].dot(Fz[r][:,2])+Z*Fz[p][:,1].dot(Fz[q][:,2])
l=R.T*n
for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
 coef=[[0,U,V],[U,0,Z],[V,Z,0]]
 opp=[Z,V,U][i]
 p,q,_=pairs[i]
 want=n[i]*(coef[i][j]*l[j]+coef[i][k]*l[k])+2*opp*n[j]*n[k]
 assert red(e0(*p)+e0(*q)-2*want)==0
# Literal binary Clifford example, positive rank two and exact 4UM.
ii=S.I;sx=S.Matrix([[0,1],[1,0]]);sy=S.Matrix([[0,-ii],[ii,0]]);sz=S.diag(1,-1);I2=S.eye(2);I4=S.eye(4)
G=[S.kronecker_product(sx,I2),S.kronecker_product(sz,I2),S.kronecker_product(sy,sx),S.kronecker_product(sy,sz)]
for g in G:
 assert g.H==g and g*g==I4 and S.trace(g)==0
for g,h0 in combinations(G,2):assert g*h0+h0*g==S.zeros(4)
for root in range(4):
 for signs in product((-1,1),repeat=4):
  PP=[(I4+sg*g)/2 for sg,g in zip(signs,G)]
  assert all(P*P==P and S.trace(P)==2 for P in PP)
  inds=[i for i in range(4)if i!=root];M=S.zeros(4)
  for i,j,k in permutations(inds):M+=PP[i]*PP[j]*PP[k]
  assert (PP[root]*M*PP[root]-S.Rational(3,4)*PP[root]).applyfunc(S.simplify)==S.zeros(4)
print('PASS signed zero-coordinate midpoint equations and 64 literal binary rank-two 4UM anchor panels')
