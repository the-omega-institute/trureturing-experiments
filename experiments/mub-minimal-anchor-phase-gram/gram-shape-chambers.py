import sympy as s
from fractions import Fraction as Q
c,a,b,v,k,r,t,p,d,z=s.symbols('c a b v k r t p d z',real=True)
# Minimal product identity and algebraic normalization.
assert s.factor((s.Rational(2,3)*v*(a/c-1))*(s.Rational(2,3)*v*(b/c-1)))==4*v**2*(a-c)*(b-c)/(9*c*c)
A=3+2*s.sqrt(3)*(r+t)+3*r*t
F=v*(2*(a+b)/c-1+3*k*k)+v*v-s.Rational(3,4)*(1-k*k)**2
assert s.expand(F.subs({a:c*(1+s.sqrt(3)*r),b:c*(1+s.sqrt(3)*t),k*k:r*t})-(v*v+A*v-s.Rational(3,4)*(1-r*t)**2))==0
assert s.expand(4*(v*v+A*v-s.Rational(3,4)*(1-r*t)**2).subs({v:d*d/2,r*t:p*p})-(d**4+2*A.subs(r*t,p*p)*d*d-3*(1-p*p)**2))==0
x,y,w=s.symbols('x y w',real=True)
G=s.Matrix([[1,-x*y,-x*w],[-x*y,1,-y*w],[-x*w,-y*w,1]])
assert s.expand(G.det()-(1-x*x*y*y-x*x*w*w-y*y*w*w-2*x*x*y*y*w*w))==0
assert s.expand((1-x*x*y*y-x*x*w*w-y*y*w*w-2*x*x*y*y*w*w)-
 (1+x*x)*(1+y*y)*(1+w*w)*(1-x*x/(1+x*x)-y*y/(1+y*y)-w*w/(1+w*w))).cancel()==0
r0=Q(5,28);d0=(Q(3,2)+r0)/3;v0=d0*d0/2
assert Q(26,15)**2>3 and Q(26,15)>0
A0=3+4*Q(26,15)*r0+3*r0*r0
assert v0*v0+A0*v0-Q(3,4)*(1-r0*r0)**2==Q(-2495,49787136)
assert 3*d0-r0==Q(3,2)
assert Q(7,4)**2>3 and Q(7,2)*Q(101,10)<36
f=(s.Rational(1,2)-p)**4+2*(3+36*p+3*p*p)*(s.Rational(1,2)-p)**2-3*(1-p*p)**2
assert s.factor(-16*(1+z)**4*f.subs(p,z/(2*(1+z)))-(27*z**4+144*z**3+90*z*z+23))==0
print('Exact minimal-shape Gram, strict global determinant, rational 5/28 chamber and ratio100 skew chamber PASS')
