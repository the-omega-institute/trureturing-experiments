import sympy as s
from fractions import Fraction as Q
h,R,c,a,b,W,U,V,X=s.symbols('h R c a b W U V X',real=True)
D=128+27*R**3;N=72*W*R-96*U
P=(81*U**2-324*V*W+648*W)*R**4+(432*U*V-864*U-1728*W**2)*R**3+5184*U*W*R**2+(-3072*U**2-1536*V*W+3072*W)*R+2048*U*V-4096*U+1024*W**2
E=lambda x:4*h*h*x*x/3-R*h*h*x+W*h-3*R*R*h*h/8
p=lambda x:1+h*(2*x/3-R)
M=lambda x:h**3*(x**3/2-1)/27
F=E(X)**2-144*p(X)*M(X)
assert s.degree(s.expand(F),X)==3
T=s.Poly(s.expand(F+8*h**3*(X**3-W*X**2+U*X-V)/3),X)
assert T.degree()==1
assert s.factor(T.coeff_monomial(X)-h**3*(h*D-N)/36)==0
G=W*W/h-3*W*R*R/4-16*R*h/3+s.Rational(16,3)+9*R**4*h/64-8*V/3
assert s.expand(T.coeff_monomial(1)-h**3*G)==0
assert s.factor(G.subs(h,N/D)*3*D*(3*R*W-4*U)-2*P)==0
subs={W:c+a+b,U:c*a+c*b+a*b,V:c*a*b};S=h*D-N
# Halpha+Hbeta expressed in v,p,k*mu
vv=h*c;pp=p(c);ee=E(c)
sumHeron=(3*pp**2-12*pp*vv+18*pp+8*ee-4*vv**2+12*vv*(-1)+3)/24
assert s.expand((sumHeron-(p(a)+p(b))/2).subs(subs))==0
diffSq=pp*(1+pp-2*vv)**2/4+ee*(1+pp-2*vv)/3+16*M(c)
assert s.expand((diffSq-p(a)*p(b)+h*h*S/216).subs(subs))==0
x,y,z=s.symbols('x y z')
m=(x+y+z)/3;v=(x-m)**2+(y-m)**2+(z-m)**2;u=(x-m)*(y-m)*(z-m)
heron=lambda i,j,k:2*(i*j+i*k+j*k)-i*i-j*j-k*k
assert s.expand(heron(y*z,z*x,x*y)-3*(m**4-m*m*v+4*m*u-v*v/12))==0
assert s.expand(heron(x,y,z)-(-(x-y)**2+2*z*(x+y)-z*z))==0
assert s.factor(s.diff(N/D,R)+144*W*(27*R**2*(R-2*U/W)-64)/D**2)==0
cs=[Q(13,10),Q(3,2),Q(17,5)]
assert all(x**3>2 for x in cs)
ws=sum(cs);us=sum(cs[i]*cs[j] for i in range(3) for j in range(i+1,3));vs=cs[0]*cs[1]*cs[2]
assert (ws,us,vs)==(Q(31,5),Q(1147,100),Q(663,100)) and 12>8*max(cs)/3
for rr,expected in [(12,Q(518313552,625)),(14,Q(-691724607,625)),(16,Q(-1191245184,625)),(18,Q(155517297,625))]:
 assert P.subs({R:rr,W:ws,U:us,V:vs})==expected
print('Exact reversible cubic, Heron sum/difference and support identity, derivative and two actual-root brackets PASS')
