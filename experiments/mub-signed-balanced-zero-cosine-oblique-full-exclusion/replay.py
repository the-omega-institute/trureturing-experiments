import sympy as S
r,s,l,d=S.symbols('r s l d',real=True);t=1/S.sqrt(2)
c=(3*r-r**3)/2;a=r/S.sqrt(r*r+2);b=S.sqrt(2)/S.sqrt(r*r+2);h=-S.sqrt(2)*l*d*b*b/(r*r-1)
g=S.Matrix([a,b]);m=S.Matrix([-b,a]);R1=m*m.T+c*t*(g*m.T+m*g.T);R2=d*t*(g*m.T+m*g.T)
def mat(block,nval,k):
 M=S.zeros(3);M[:2,:2]=block;M[2,2]=nval;M[0,1]*=s;M[1,0]*=s;M[1,2]=M[2,1]=k;return M
B=mat(R1,-1,l*d*t*b);Z=mat(R2,0,l*(-c*t*b+a));v=S.Matrix([s*a,b,h]);V=S.factor(v.dot(v))
def red(f):
 f=S.factor(f);n,den=S.together(f).as_numer_denom()
 f=S.factor(S.rem(n,d*d-(1-r*r)**2*(4-r*r)/4,d)/den)
 n,den=S.together(f).as_numer_denom()
 return S.factor(S.rem(n,l*l+s*s-1,l)/den)
# Check literal original support rotation, phase and signed T followed by K' realification.
aa,bb,cc,dd,hh=S.symbols('aa bb cc dd hh',real=True)
gg=S.Matrix([aa,bb]);mm=S.Matrix([-bb,aa])
R1g=mm*mm.T+cc*t*(gg*mm.T+mm*gg.T)
R2g=dd*t*(gg*mm.T+mm*gg.T)
def raw(block,nval,cross):
 M=S.zeros(3);M[:2,:2]=block;M[2,2]=nval
 M[:2,2]=cross;M[2,:2]=cross.T
 return M
Di=S.diag(1,1,S.I)
def phys_then_real(R):
 Q=Di*R*Di.conjugate().T
 for i,j in [(0,1),(1,0),(0,2),(2,0)]:Q[i,j]=s*S.re(Q[i,j])
 for i,j in [(1,2),(2,1)]:Q[i,j]=S.re(Q[i,j])+S.I*l*S.im(Q[i,j])
 return (Di.conjugate().T*Q*Di).applyfunc(S.simplify)
BG=mat(R1g,-1,l*dd*t*bb);ZG=mat(R2g,0,l*(-cc*t*bb+aa))
assert (phys_then_real(raw(R1g,-1,dd*t*gg))-BG).applyfunc(S.simplify)==S.zeros(3)
assert (phys_then_real(raw(R2g,0,-cc*t*gg+mm))-ZG).applyfunc(S.simplify)==S.zeros(3)
vv=S.Matrix([s*aa,bb,hh])
def rg(f):
 f=S.rem(S.expand(f),bb*bb+aa*aa-1,bb)
 return S.rem(f,l*l+s*s-1,l)
assert rg((vv.T*BG*vv)[0]-(l*l*bb*bb*(aa*aa+S.sqrt(2)*aa*bb*cc)+S.sqrt(2)*l*dd*bb*bb*hh-hh*hh))==0
assert rg((vv.T*ZG*vv)[0]-(S.sqrt(2)*l*l*dd*aa*bb**3+2*l*bb*hh*(aa-cc*bb/S.sqrt(2))))==0
rr,TT=S.symbols('rr TT')
assert S.expand((rr-TT)**2*(rr+2*TT)-(1-TT*TT)*(3*rr-2*TT)-(rr**3-3*rr+2*TT))==0

assert S.factor(1-c*c-(1-r*r)**2*(4-r*r)/4)==0
assert red((v.T*B*v)[0])==0 and red((v.T*Z*v)[0])==0
x,y=S.symbols('x y')
BP=x**7*y*y-4*x**6*y*y+6*x**6*y-3*x**5*y*y-12*x**5*y-2*x**4*y*y+30*x**4*y-72*x**4+272*x**3*y*y-552*x**3*y+288*x**3-816*x*x*y*y+1272*x*x*y-360*x*x+640*x*y*y-1632*x*y+1008*x+128*y*y-192*y
CP=x**5*y*y-x**4*y*y+6*x**4*y-6*x**3*y*y+6*x**3*y-40*x*x*y*y+72*x*x*y-72*x*x+160*x*y*y-312*x*y+72*x-96*y*y+192*y-144
ZP=x**5*y*y-2*x**4*y*y+6*x**4*y-8*x**3*y*y-64*x*x*y*y+72*x*x*y-72*x*x+128*x*y*y-384*x*y+144*x-64*y*y
for X,Y,target in [(B,B,BP.subs({x:r*r,y:s*s})/(2*(r*r+2)**4)),(B,Z,-d*r*CP.subs({x:r*r,y:s*s})/(r*r+2)**4),(Z,Z,-(r*r-1)**2*ZP.subs({x:r*r,y:s*s})/(2*(r*r+2)**4))]:
 F=6*(X*v).dot(Y*v)-V*S.trace(X*Y)
 assert red(F-target)==0
P6=x**6-12*x**5+57*x**4-122*x**3+96*x*x+16
Q=(x-2)*(x*x-6*x+4)
assert S.expand(S.resultant(BP,CP,y)+41472*(x-1)*(x+2)**8*P6)==0
assert S.expand(S.resultant(CP,ZP,y)+41472*(x+2)**8*Q)==0
assert S.gcd(P6,Q)==1
print('PASS: exact Chebyshev factor, null branch, all three actual graph norm polynomials, two resultant identities, exact coprime residual')
