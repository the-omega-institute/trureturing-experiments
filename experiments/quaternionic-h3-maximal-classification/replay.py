import sympy as S
from fractions import Fraction as F
from itertools import combinations
from random import Random
rng=Random(20270102)
sq3=S.sqrt(3);ii=S.I;omega=(-1+ii*sq3)/2;wp=[S.Integer(1),omega,S.conjugate(omega)]
def simp(x):return S.expand(x).simplify()
def n(z):return simp(z*S.conjugate(z))
def unit(t):return (1-t*t+2*S.I*t)/(1+t*t)
def dft(a,sg):return simp(sum(a[i]*wp[(-sg*i)%3] for i in range(3))/3)
# Exact Q(sqrt3) and its complex extension for literal Fourier-flat rows.
class R3:
 def __init__(self,a=0,b=0):
  if isinstance(a,R3):self.a,self.b=a.a,a.b
  else:self.a,self.b=F(a),F(b)
 def __add__(x,y):
  y=R3(y);return R3(x.a+y.a,x.b+y.b)
 __radd__=__add__
 def __neg__(x):return R3(-x.a,-x.b)
 def __sub__(x,y):return x+-R3(y)
 def __rsub__(x,y):return R3(y)+-x
 def __mul__(x,y):
  y=R3(y);return R3(x.a*y.a+3*x.b*y.b,x.a*y.b+x.b*y.a)
 __rmul__=__mul__
 def __truediv__(x,y):
  y=R3(y);return x*R3(y.a,-y.b)*F(1,y.a*y.a-3*y.b*y.b)
 def __rtruediv__(x,y):return R3(y)/x
 def __pow__(x,n):
  if n<0:return (1/x)**(-n)
  if n==0:return R3(1)
  return x*x**(n-1)
 def __eq__(x,y):
  y=R3(y);return (x.a,x.b)==(y.a,y.b)
 def __hash__(x):return hash((x.a,x.b))
class RC:
 def __init__(self,r=0,i=0):
  if isinstance(r,RC):self.r,self.i=r.r,r.i
  else:self.r,self.i=R3(r),R3(i)
 def __add__(x,y):
  y=RC(y);return RC(x.r+y.r,x.i+y.i)
 __radd__=__add__
 def __neg__(x):return RC(-x.r,-x.i)
 def __sub__(x,y):return x+-RC(y)
 def __mul__(x,y):
  y=RC(y);return RC(x.r*y.r-x.i*y.i,x.r*y.i+x.i*y.r)
 __rmul__=__mul__
 def __truediv__(x,y):
  y=RC(y);return x*y.bar()*RC(1/y.n())
 def bar(x):return RC(x.r,-x.i)
 def n(x):return x.r*x.r+x.i*x.i
 def __eq__(x,y):
  y=RC(y);return x.r==y.r and x.i==y.i
R=sq=R3(0,1);W=RC(F(-1,2),sq/2);wp0=[RC(1),W,W.bar()]
def uni(t):return RC((1-t*t)/(1+t*t),2*t/(1+t*t))
def DFT(a,sg):return sum((a[i]*wp0[(-sg*i)%3] for i in range(3)),RC())/3
cnt=0
for _ in range(120):
 f=[uni(F(rng.randrange(-9,10),11)) for i in range(3)]
 alpha=[sum((f[k]*wp0[(i*k)%3] for k in range(3)),RC())/3 for i in range(3)]
 x=[a.n() for a in alpha]
 if any(v==0 for v in x) or len(set(x))!=3:continue
 L=[alpha[(m+1)%3].bar()*alpha[(m+2)%3] for m in range(3)]
 assert sum(L,RC())==0
 da=DFT(L,1).n()-DFT(L,-1).n()
 if da==0:continue
 G=[[(L[i]*L[j].bar()).r for j in range(3)] for i in range(3)]
 X=[1/v for v in x];GX=[sum(a*b for a,b in zip(r,X)) for r in G]
 phase=[-sq*v/(9*da) for v in GX]
 vel=[alpha[i]*RC(1/(2*x[i]),phase[i]) for i in range(3)]
 assert sum((vel[i].bar()*alpha[(i+1)%3]+alpha[i].bar()*vel[(i+1)%3] for i in range(3)),RC())==0
 P=x[0]*x[1]*x[2];U=sum(x[i]*x[j] for i,j in combinations(range(3),2));Sum=sum(x)
 for i in range(3):assert x[i]*GX[i]==3*x[i]**2-(Sum+U**2/(2*P))*x[i]+3*U/2
 cnt+=1
print('PASS',cnt,'actual nondegenerate cyclic-flat component phase derivatives, signs and G identity')
# Symbolic oriented F determinant, cyclic difference operation.
a,b,c,d=S.symbols('a b c d',real=True)
assert S.expand(S.Matrix([[a+c,-b+d],[b+d,a-c]]).det()-(a*a+b*b-c*c-d*d))==0
D=S.Matrix([[0,-1,1],[1,0,-1],[-1,1,0]]) # t=m+2 minus s=m+1
cos=S.Matrix([1,-S.Rational(1,2),-S.Rational(1,2)])*S.sqrt(S.Rational(2,3))
sin=S.Matrix([0,sq3/2,-sq3/2])*S.sqrt(S.Rational(2,3))
assert (D*cos-sq3*sin).applyfunc(simp)==S.zeros(3,1)
assert (D*sin+sq3*cos).applyfunc(simp)==S.zeros(3,1)
# Heron derivatives and exact kernel vector relation for mass tangent.
m,v,mu,b0,a0=S.symbols('m v mu b a',real=True)
Ha=m**4-m*m*v+4*m*mu-v*v/12
Hb=(1-m)**4-(1-m)**2*v-4*(1-m)*mu-v*v/12
Pa=m**3-m*v/2+mu;Pb=(1-m)**3-(1-m)*v/2-mu
k=2*m-1
assert S.expand(S.diff(Ha,m)-4*Pa)==0
assert S.expand(S.diff(Hb,m)+4*Pb)==0
vec={m:a0+b0*m,v:2*b0*v,mu:3*b0*mu}
assert S.expand(sum(S.diff(Ha,i)*z for i,z in vec.items())-4*b0*Ha-4*a0*Pa)==0
assert S.expand(sum(S.diff(Hb,i)*z for i,z in vec.items())-4*b0*Hb+4*(a0+b0)*Pb)==0
assert S.expand(Hb-Ha+2*(Pa-Pb)-k)==0
x0,x1,x2=S.symbols('x0 x1 x2',real=True);Sum=x0+x1+x2;U=x0*x1+x1*x2+x2*x0;P=x0*x1*x2
m0=Sum/3;v0=sum((x-m0)**2 for x in (x0,x1,x2));mu0=S.prod(x-m0 for x in (x0,x1,x2))
assert S.expand(Ha.subs({m:m0,v:v0,mu:mu0})-(4*P*Sum-U**2)/3)==0
assert S.expand(U**2-3*P*Sum-S.Rational(1,2)*((x0*x1-x1*x2)**2+(x1*x2-x2*x0)**2+(x2*x0-x0*x1)**2))==0
print('PASS symbolic strict Heron inequality and affine shape tangent kernel identity')
# Literal quaternion left multiplication sign for ζ=-z conj(αβ).
ar,ai,br,bi,zr,zi,t=S.symbols('ar ai br bi zr zi t',real=True)
alpha=ar+ii*ai;beta=br+ii*bi;z=zr+ii*zi
dalpha=ii*t*alpha-z*S.conjugate(beta)
dbeta=ii*t*beta+z*S.conjugate(alpha)
zeta=-z*S.conjugate(alpha*beta)
assert S.expand(S.conjugate(alpha)*dalpha-(ii*t*alpha*S.conjugate(alpha)+zeta))==0
assert S.expand(S.conjugate(beta)*dbeta-(ii*t*beta*S.conjugate(beta)-zeta))==0
# Exact polynomial reduction of |z|^2 on profile roots, including constants.
x,Sx,U,P,kB,T,Kappa=S.symbols('x S U P kB T k',real=True)
Sy=3-Sx;Uy=3-2*Sx+U;Py=1-Sx+U-P
Ha=(4*P*Sx-U*U)/3;Hb=(4*Py*Sy-Uy*Uy)/3
Xinv=(x*x-Sx*x+U)/P;Yinv=((1-x)**2-Sy*(1-x)+Uy)/Py
J=-2*x*x+(2*Sx-1)*x-U
Jpoly=-4*Sx**2+12*Sx-4*U-4*x*x+(8*Sx-8)*x-9
assert S.expand(J*J-U*U*(1-x)-Uy*Uy*x-Jpoly*x*(1-x))==0
K=S.expand((Ha*Xinv+Hb*Yinv-kB*kB)/4+(U*U*Xinv+Uy*Uy*Yinv+Jpoly)/12)
assert S.cancel(K-(S.Rational(2,3)*x*x+(1-2*Sx)*x/3-Sx/3+2*U/3-kB*kB/4+S.Rational(1,4)))==0
Dz=T*Kappa/sq3-Kappa*Kappa/3
poly=T*T*x*(1-x)+T*Kappa*J/sq3+Kappa*Kappa*K
assert S.cancel(S.Poly(poly,x).coeff_monomial(x*x)+T*T+2*Dz)==0
assert S.cancel(S.Poly(poly,x).coeff_monomial(x)-T*T-(2*Sx-1)*Dz)==0
# Coefficient comparison after q profile y=b0+n x and common t slope T/n.
n0,c0,DD=S.symbols('n c D',real=True);A=-T*T-2*DD
B=T*T+(2*Sx-1)*DD
Bq=(T*T+(2*(n0*Sx+3*c0)-1)*DD)/n0**2
assert S.expand(n0*(B-n0*Bq-2*c0*A/n0)-(n0-1+2*c0)*(T*T-DD))==0
assert S.expand(T*T-Dz-((T-Kappa/(2*sq3))**2+Kappa*Kappa/4))==0
print('PASS full symbolic literal quaternion generator, |z|² polynomial coefficients, affine transfer and positive square completion')
# Actual quaternionic MU triple with BOTH component triangles strict:
# Fourier-flat alpha from three unit phases; beta conjugate-swaps last two
# rows so the squared masses complement. Not asserted extensible.
w0=(-1+S.I*S.sqrt(3))/2; WW=[S.Integer(1),w0,S.conjugate(w0)]
f=[S.Integer(1),S.I,(1-S.I)/S.sqrt(2)]
alpha=[simp(sum(f[j]*WW[(i*j)%3] for j in range(3))/S.sqrt(6)) for i in range(3)]
beta=[S.conjugate(alpha[k]) for k in (0,2,1)]
x=[n(a) for a in alpha];ybar=[n(a) for a in beta]
assert len(set(x))==3 and all(simp(a+b)==1 for a,b in zip(x,ybar))
def phase_grad(Z):
 L=[simp(S.conjugate(Z[(i+1)%3])*Z[(i+2)%3]) for i in range(3)]
 assert simp(sum(L))==0
 de=simp(-2*S.im(S.expand(L[0]*S.conjugate(L[1])))/S.sqrt(3));assert de!=0
 G=S.Matrix([[simp(S.re(L[i]*S.conjugate(L[j]))) for j in range(3)] for i in range(3)])
 X=S.Matrix([1/n(z) for z in Z])
 out=(G*X).applyfunc(simp)
 return de,out
da0,GX=phase_grad(alpha);db0,GY=phase_grad(beta)
kb=db0-da0;ka=simp(2*sum(x)/3-1);sumx=sum(x);Ux=sum(x[i]*x[j] for i,j in combinations(range(3),2))
kap=S.Rational(2,7);ellA=S.Rational(1,5);ellB=S.Rational(-2,9)
ad=[simp(ellA-kap*S.sqrt(3)*v/9) for v in GX]
bd=[simp(ellB+kap*S.sqrt(3)*v/9) for v in GY]
xd=[simp(kap*(da0+kb*v)) for v in x]
alpha_dot=[simp(alpha[i]*(xd[i]/(2*x[i])+S.I*ad[i])) for i in range(3)]
beta_dot=[simp(beta[i]*(-xd[i]/(2*ybar[i])+S.I*bd[i])) for i in range(3)]
for Z,Zd in ((alpha,alpha_dot),(beta,beta_dot)):
 assert simp(sum(S.conjugate(Zd[i])*Z[(i+1)%3]+S.conjugate(Z[i])*Zd[(i+1)%3] for i in range(3)))==0
tvals=[];zvals=[]
# u=dot p * conj(p): first component dotα conjα + dotβ conjβ,
# transverse -dotα β+dotβ α.
for a,b,aa,bb in zip(alpha,beta,alpha_dot,beta_dot):
 ui=simp(aa*S.conjugate(a)+bb*S.conjugate(b));assert S.re(ui)==0
 ti=simp(S.im(ui));zi=simp(-aa*b+bb*a)
 assert simp(S.I*ti*a-zi*S.conjugate(b)-aa)==0
 assert simp(S.I*ti*b+zi*S.conjugate(a)-bb)==0
 tvals.append(ti);zvals.append(zi)
T0=simp((tvals[1]-tvals[0])/(x[1]-x[0]));assert simp(tvals[2]-tvals[0]-T0*(x[2]-x[0]))==0
Dz0=simp(T0*kap/S.sqrt(3)-kap**2/3);A20=-T0*T0-2*Dz0;A10=T0*T0+(2*sumx-1)*Dz0
cst=simp(n(zvals[0])-A20*x[0]**2-A10*x[0])
for i in range(3):
 X0=x[i]*(1-x[i]);J0=-2*x[i]**2+(2*sumx-1)*x[i]-Ux
 assert simp(-zvals[i]*S.conjugate(alpha[i]*beta[i])-(xd[i]/2+S.I*(T0*X0+kap*S.sqrt(3)*J0/6)))==0
 assert simp(n(zvals[i])-A20*x[i]**2-A10*x[i]-cst)==0
print('PASS literal actual quaternionic MU triple with both nondegenerate component triangles, affine mass derivative, both flat derivatives and common left-generator norm polynomial')
