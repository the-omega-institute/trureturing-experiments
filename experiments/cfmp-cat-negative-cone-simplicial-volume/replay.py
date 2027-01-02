from fractions import Fraction as Q
from itertools import permutations
import sympy as s
R,t=s.symbols('R t',positive=True)
assert s.simplify(s.integrate(s.sinh(t)**2,(t,0,R))-(s.sinh(2*R)/4-R/2))==0
assert s.simplify(s.diff(s.exp(-2*R)-1+2*R,R)-2*(1-s.exp(-2*R)))==0
assert s.simplify(s.integrate(s.cosh(t)**2,(t,0,R))-(R/2+s.sinh(2*R)/4))==0
assert s.simplify(s.sinh(2*s.log(2))/4-Q(15,32))==0
# Comparison angle: numerator expansion after distance and radial increment.
h,v,w=s.symbols('h v w',real=True)
exp=s.series(s.cosh(h*v)-s.cosh(h*w),h,0,4).removeO()
assert s.expand(exp-h*h*(v*v-w*w)/2)==0
# Curvature comparison via model midpoint: cosh radial midpoint rule
a,b,u=s.symbols('a b u', positive=True)
assert s.simplify((s.sinh(u)*a+s.sinh(u)*b)/s.sinh(2*u)-(a+b)/(2*s.cosh(u)))==0
# Cone area integral on geodesic base
assert s.simplify((s.integrate(s.sinh(t),(t,0,R))/s.sinh(R)-s.tanh(R/2)).rewrite(s.exp))==0
print("PASS: 7 exact symbolic cone/smearing scalar identities")
