from fractions import Fraction as F
import sympy as s
v=s.symbols('v',positive=True)
Delta=F(1,16)-v/4-v**2/12
assert s.simplify(1+6*Delta/v-(3/(8*v)-s.Rational(1,2)-v/2))==0
assert s.diff(3/(8*v)-s.Rational(1,2)-v/2,v)==-3/(8*v**2)-s.Rational(1,2)
assert F(1,16)-F(1,40)-F(1,1200)>0
for n in range(11,101):
 q=F(1,n);d=F(1,16)-q/4-q*q/12
 assert 0<q<F(1,10) and d>0
 assert 1+6*d/q>1
t=s.symbols('t',real=True)
x=(s.Rational(1,2)-t,s.Rational(1,2),s.Rational(1,2)+t)
assert s.expand((x[0]-x[1])**2*(x[1]-x[2])**2*(x[2]-x[0])**2-(2*t*t)**3/2)==0
print('PASS exact maximal-triple family discriminant, strict Heron, and shape monotonicity')
